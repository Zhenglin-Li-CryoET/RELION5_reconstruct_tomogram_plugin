"""RELION 5 External job that reconstructs aligned tilt series with IMOD tilt."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
import fcntl
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import tempfile

import mrcfile
import numpy as np
import pandas as pd
from scipy import ndimage
import starfile


NAME = "rlnTomoName"
SERIES = "rlnTomoTiltSeriesStarFile"
STACK = "rlnTomoTiltSeriesName"
PIXEL = "rlnTomoTiltSeriesPixelSize"
Y_TILT = "rlnTomoYTilt"
PRE_EXPOSURE = "rlnMicrographPreExposure"
FRACTIONAL_DOSE = "rlnTomoImportFractionalDose"
DEFAULT_DOSE_PER_TILT = 3.0
TOMOGRAM = "rlnTomoReconstructedTomogram"
PROJECTIONS = ("rlnTomogramProjection", "rlnTomogramProjectionHalf1",
               "rlnTomogramHProjectionalf2")  # Spelling in RELION 5.0.
NODE_TYPE = "TomogramGroupMetadata.star.relion.tomo.reconstruct"
MARKERS = ("RELION_JOB_EXIT_SUCCESS", "RELION_JOB_EXIT_FAILURE",
           "RELION_JOB_EXIT_ABORTED")
PATH_COLUMNS = [NAME, SERIES, STACK, "rlnMicrographName", "rlnMicrographNameEven",
                "rlnMicrographNameOdd", "rlnTomoTomogramsFile"]


class Aborted(RuntimeError):
    pass


def abort_if_requested(output):
    if (output / "RELION_JOB_ABORT_NOW").exists():
        raise Aborted("RELION requested abort")


def read_star(path):
    return starfile.read(path, always_dict=True, parse_as_string=PATH_COLUMNS)


def loop_with(blocks, column):
    matches = [(name, block) for name, block in blocks.items()
               if isinstance(block, pd.DataFrame) and column in block]
    if len(matches) != 1:
        raise ValueError(f"Expected exactly one STAR loop containing {column}")
    return matches[0]


def resolve(path, base):
    """Paths in RELION STARs normally refer to the project working directory."""
    path = Path(path)
    return path if path.is_absolute() or path.is_file() else base / path


def atomic_star(blocks, target):
    target.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=target.parent) as scratch:
        staged = Path(scratch) / target.name
        starfile.write(blocks, staged, float_format="%.12g", na_rep="?")
        staged.replace(target)


def rotation(x_tilt, y_tilt, z_rotation):
    x, y, z = np.deg2rad([x_tilt, y_tilt, z_rotation])
    cx, cy, cz = np.cos([x, y, z])
    sx, sy, sz = np.sin([x, y, z])
    return np.array([[cz*cy, cz*sy*sx - sz*cx, cz*sy*cx + sz*sx],
                     [sz*cy, sz*sy*sx + cz*cx, sz*sy*cx - cz*sx],
                     [-sy, cy*sx, cy*cx]])


def volume_center(shape):
    # IMOD uses an integer half-width and reverses Z with RotateBy90.
    width, height, depth = shape
    return np.array([width // 2 - 0.5, (height - 1) / 2, depth - 0.5 - depth // 2])


def aligned_geometry(tilts, image_shape, output_shape, unbinned, binning, pixel, origin,
                     minimum_canvas=4):
    """Map coordinates in a centered IMOD stack into each RELION image."""
    ny, nx = image_shape
    width, height, _ = output_shape
    specimen_offset = volume_center(output_shape) * binning + origin - np.array(
        [size // 2 for size in unbinned])
    views = []
    max_x = max_y = 0.0
    corners = np.array([[0, 0], [nx - 1, 0], [0, ny - 1], [nx - 1, ny - 1]])
    for _, row in tilts.iterrows():
        x_tilt, y_tilt, z_rot = (float(row.get("rlnTomoXTilt", 0)), float(row[Y_TILT]),
                                  float(row["rlnTomoZRot"]))
        shift = np.array([float(row["rlnTomoXShiftAngst"]),
                          float(row["rlnTomoYShiftAngst"])]) / pixel
        source_center = (rotation(x_tilt, y_tilt, z_rot)[:2] @ specimen_offset
                         + shift + [nx // 2, ny // 2])
        if not np.isfinite([x_tilt, y_tilt, z_rot, *source_center]).all():
            raise ValueError("Tilt angles and shifts must be finite")
        if abs(y_tilt) >= 90 or abs(x_tilt) >= 90:
            raise ValueError("IMOD mode requires X and Y tilts strictly inside ±90 degrees")
        cos_z, sin_z = np.cos(np.deg2rad(z_rot)), np.sin(np.deg2rad(z_rot))
        rotate_xy = np.array([[cos_z, -sin_z], [sin_z, cos_z]])
        half_x, half_y = np.max(np.abs((corners - source_center) @ rotate_xy / binning), axis=0)
        max_x = max(max_x, half_x)
        max_y = max(max_y, half_y)
        # scipy indexes rows and columns as Y,X.
        views.append((x_tilt, y_tilt, binning * rotate_xy[::-1, ::-1], source_center[::-1]))

    canvas_x = max(minimum_canvas, width, 2 * math.ceil(max_x + 1))
    canvas_y = max(minimum_canvas, height, 2 * math.ceil(max_y + 1))
    # Make the requested Y slice range exactly symmetric around the stack center.
    canvas_y += (canvas_y - height) % 2
    return views, (canvas_y, canvas_x)


def relocate_image_path(value, base):
    if pd.isna(value) or value in ("", "?", "."):
        return value
    index, delim, filename = str(value).partition("@")
    path = resolve(filename if delim else index, base)
    return f"{index}@{path}" if delim else str(path)


def source_images(row, tilts, half, series_path, split_by_tilt):
    if STACK in row and pd.notna(row[STACK]) and str(row[STACK]) not in ("", "?", "."):
        if half and not split_by_tilt:
            raise ValueError("Stack input has no movie halves; use --split_by_tilt explicitly")
        stack_path = resolve(row[STACK], series_path.parent)
        with mrcfile.mmap(stack_path, mode="r") as handle:
            if handle.data.ndim != 3 or len(handle.data) != len(tilts):
                raise ValueError(f"{stack_path}: stack and tilt STAR have different view counts")
        return [(stack_path, i) for i in range(len(tilts))]
    key = "rlnMicrographName"
    if half and not split_by_tilt:
        key += "Even" if half == 1 else "Odd"
    if key not in tilts:
        raise ValueError(f"{series_path}: missing {key}; movie halves require Motion correction output")
    result = []
    for value in tilts[key]:
        if pd.isna(value) or value in ("", "?", "."):
            raise ValueError(f"{series_path}: missing image reference in {key}")
        index, delim, filename = str(value).partition("@")
        result.append((resolve(filename if delim else index, series_path.parent),
                       int(index) - 1 if delim else None))
    return result


def read_image(reference):
    path, index = reference
    with mrcfile.mmap(path, mode="r") as image:
        data = image.data
        if index is not None:
            if data.ndim == 2 and index == 0:
                pass
            elif data.ndim == 3 and 0 <= index < len(data):
                data = data[index]
            else:
                raise ValueError(f"{path}: image index {index + 1} is out of range")
        if data.ndim != 2:
            raise ValueError(f"{path}: expected a two-dimensional MRC view")
        return np.array(data, dtype=np.float32, copy=True)


def write_stack(path, images, views, canvas, image_shape, binning, sampling, args):
    center = (np.array(canvas) - 1) / 2
    with mrcfile.new_mmap(path, shape=(len(images), *canvas), mrc_mode=2) as aligned:
        aligned.set_image_stack()
        aligned.voxel_size = sampling
        def write_view(i):
            image = images[i]
            _, _, matrix, source_center = views[i]
            abort_if_requested(args.o)
            frame = read_image(image)
            if frame.shape != image_shape or not np.isfinite(frame).all():
                raise ValueError(f"{image[0]}: inconsistent dimensions or nonfinite pixels")
            mean = float(frame.mean(dtype=np.float64))
            if not args.keep_mean:
                frame -= mean
                mean = 0
            if binning > 1:
                ndimage.gaussian_filter(frame, sigma=0.5 * math.sqrt(binning**2 - 1),
                                        output=frame, mode="nearest")
            ndimage.affine_transform(frame, matrix, source_center - matrix @ center,
                                     output=aligned.data[i], order=1,
                                     mode="constant", cval=mean, prefilter=False)
        workers = min(args.j, len(images))
        print(f"Preparing {len(images)} aligned projections with {workers} worker(s)", flush=True)
        if workers == 1:
            for i in range(len(images)):
                write_view(i)
        else:
            with ThreadPoolExecutor(max_workers=workers) as pool:
                for _ in pool.map(write_view, range(len(images))):
                    pass
        aligned.update_header_stats()


def run_imod(executable, program, scratch, parameters, args):
    print(f"IMOD {program} parameters:\n{parameters}", flush=True)
    with (scratch / f"{program}.in").open("w+") as commands:
        commands.write(parameters)
        commands.seek(0)
        with subprocess.Popen([executable, "-StandardInput"], cwd=scratch, stdin=commands,
                              env={**os.environ, "OMP_NUM_THREADS": str(args.j),
                                   "IMOD_PROCESSORS": str(args.j)}, start_new_session=True) as proc:
            try:
                while True:
                    abort_if_requested(args.o)
                    try:
                        result = proc.wait(timeout=1)
                        break
                    except subprocess.TimeoutExpired:
                        continue
            finally:
                if proc.poll() is None:
                    os.killpg(proc.pid, signal.SIGTERM)
                    try:
                        proc.wait(timeout=5)
                    except subprocess.TimeoutExpired:
                        os.killpg(proc.pid, signal.SIGKILL)
                        proc.wait()
    if result:
        raise RuntimeError(f"IMOD {program} exited with status {result}")


def phase_flip(executable, scratch, tilt_rows, optics, sampling, canvas, center_offset, args):
    """Apply the IMOD strip-based phase flip to one aligned stack."""
    required = ("rlnDefocusU", "rlnDefocusV")
    if any(label not in tilt_rows for label in required):
        raise ValueError("CTF phase flipping requires rlnDefocusU and rlnDefocusV in the tilt STAR; "
                         "use --no_ctf to run uncorrected WBP")
    defocus = tilt_rows[list(required)].to_numpy(dtype=float)
    if not np.isfinite(defocus).all() or (defocus <= 0).any():
        raise ValueError("CTF phase flipping requires finite, positive underfocus values in Å")
    if "rlnPhaseShift" in tilt_rows:
        phase = tilt_rows["rlnPhaseShift"].to_numpy(dtype=float)
        if not np.isfinite(phase).all() or np.any(phase != 0):
            raise ValueError("This CTF mode requires zero phase-plate shift; use --no_ctf for these inputs")

    voltage, cs, contrast, hand = (float(optics[label]) for label in
        ("rlnVoltage", "rlnSphericalAberration", "rlnAmplitudeContrast", "rlnTomoHand"))
    slope = float(optics.get("rlnTomoDefocusSlope", 1))
    if (not np.isfinite([voltage, cs, contrast, hand, slope]).all() or voltage <= 0
            or not voltage.is_integer() or cs < 0 or not 0 <= contrast < 1
            or hand not in {-1, 1} or slope <= 0):
        raise ValueError("Invalid voltage, Cs, amplitude contrast, handedness or defocus slope for CTF")
    angles = tilt_rows[Y_TILT].to_numpy(dtype=float)
    # For the RELION beam-depth convention, d(defocus)/dx is
    # -hand * slope * tan(Y tilt) on the plane through the specimen center.
    gradient = -hand * slope * np.tan(np.radians(angles))
    ctf_angles = np.degrees(np.arctan(gradient))
    nominal_focus = defocus.mean(axis=1)
    for i, (_, row) in enumerate(tilt_rows.iterrows()):
        beam_depth = rotation(float(row.get("rlnTomoXTilt", 0)), angles[i], 0)[2]
        nominal_focus[i] += float(optics[PIXEL]) * hand * slope * (beam_depth @ center_offset)
    # IMOD measures strip positions relative to integer half-width.
    nominal_focus += gradient * sampling * (canvas[1] // 2 - (canvas[1] - 1) / 2)
    if not np.isfinite(nominal_focus).all() or (nominal_focus <= 0).any():
        raise ValueError("CTF crop center maps outside the supported positive underfocus range")
    np.savetxt(scratch / "ctf_angles.tlt", ctf_angles, fmt="%.12g")
    with (scratch / "defocus.txt").open("w") as table:
        for index, (angle, focus) in enumerate(zip(ctf_angles, nominal_focus), start=1):
            version = " 2" if index == 1 else ""
            table.write(f"{index} {index} {angle:.12g} {angle:.12g} {focus / 10:.12g}{version}\n")
    parameters = (
        "InputStack aligned.mrcs\nOutputFileName phase_flipped.mrcs\n"
        "AngleFile ctf_angles.tlt\nDefocusFile defocus.txt\n"
        f"PixelSize {sampling / 10:.12g}\nVoltage {int(voltage)}\n"
        f"SphericalAberration {cs:.12g}\nAmplitudeContrast {contrast:.12g}\n"
        "DefocusTol 200\nInterpolationWidth 15\n"
    )
    run_imod(executable, "ctfphaseflip", scratch, parameters, args)
    with mrcfile.mmap(scratch / "phase_flipped.mrcs", mode="r") as corrected:
        if corrected.data.shape != (len(tilt_rows), *canvas):
            raise ValueError("IMOD ctfphaseflip returned an unexpected projection stack shape")
    (scratch / "aligned.mrcs").unlink()
    return "phase_flipped.mrcs"


def dose_table(tilts, optics, override):
    prior = tilts[PRE_EXPOSURE].to_numpy(dtype=float)
    name = optics.get(NAME, "Tilt series")
    if not np.isfinite(prior).all() or (prior < 0).any() or len(np.unique(prior)) < 2:
        raise ValueError(f"{name}: dose weighting requires finite, nonnegative and varying per-view "
                         "rlnMicrographPreExposure; use --no_dose_weighting to skip")
    rate_label = "rlnMicrographDoseRate"
    count_label = "rlnTomoTiltMovieFrameCount"
    rate = tilts[rate_label] if rate_label in tilts else optics.get(rate_label)
    if override is not None:
        exposure = override
    elif count_label in tilts and rate is not None:
        frame_counts = tilts[count_label].to_numpy(dtype=float)
        if (not np.isfinite(frame_counts).all() or (frame_counts < 1).any()
                or (frame_counts != np.floor(frame_counts)).any()):
            raise ValueError(f"{name}: {count_label} must contain positive integer frame counts")
        exposure = np.asarray(rate, dtype=float) * frame_counts
    elif pd.notna(optics.get(FRACTIONAL_DOSE)):
        exposure = float(optics[FRACTIONAL_DOSE])
    else:
        exposure = DEFAULT_DOSE_PER_TILT
        print(f"{name}: no per-tilt exposure metadata, using default {exposure:g} e-/Å²",
              flush=True)
    exposure = np.broadcast_to(exposure, prior.shape)
    if not np.isfinite(exposure).all() or (exposure <= 0).any():
        raise ValueError(f"{name}: dose per tilt must be finite and positive")
    return np.column_stack((prior, exposure))


def dose_weight(executable, scratch, stack_name, doses, voltage, sampling, canvas, args):
    np.savetxt(scratch / "dose.txt", doses, fmt="%.12g")
    parameters = (
        f"InputFile {stack_name}\nOutputFile dose_weighted.mrcs\nModeToOutput 2\n"
        f"DoseWeightingFile dose.txt\nTypeOfDoseFile 2\nVoltage {int(voltage)}\n"
        f"PixelSize {sampling / 10:.12g}\n"
    )
    run_imod(executable, "mtffilter", scratch, parameters, args)
    with mrcfile.mmap(scratch / "dose_weighted.mrcs", mode="r") as weighted:
        if weighted.data.shape != (len(doses), *canvas):
            raise ValueError("IMOD mtffilter returned an unexpected projection stack shape")
    (scratch / stack_name).unlink()
    return "dose_weighted.mrcs"


def run_tilt(executable, scratch, views, shape, canvas, stack_name, args):
    w, h, d = shape
    low = (canvas[0] - h) // 2
    np.savetxt(scratch / "angles.tlt", [view[1] for view in views], fmt="%.12g")
    np.savetxt(scratch / "angles.xtilt", [view[0] for view in views], fmt="%.12g")
    parameters = (
        f"InputProjections {stack_name}\nOutputFile volume.mrc\n"
        f"TiltFile angles.tlt\nXTiltFile angles.xtilt\nXTiltInterp 0\n"
        f"Width {w}\nThickness {d}\nSlice {low},{low + h - 1}\n"
        f"Radial {args.cutoff:g} {args.falloff:g}\nMode 2\nRotateBy90\n"
    )
    run_imod(executable, "tilt", scratch, parameters, args)
    return scratch / "volume.mrc"


def reconstruct(executable, ctf_executable, dose_executable, images, tilts, optics, doses,
                shape, unbinned, binning, pixel, output, proj, args):
    image_shape = read_image(images[0]).shape
    origin = np.array([args.x0, args.y0, args.z0])
    # IMOD's CTF strips have a minimum width of 128 pixels.
    views, canvas = aligned_geometry(tilts, image_shape, shape, unbinned, binning, pixel, origin,
                                     minimum_canvas=128 if ctf_executable else 4)
    with tempfile.TemporaryDirectory(prefix=".imod-wbp-", dir=output.parent) as directory:
        scratch = Path(directory)
        write_stack(scratch / "aligned.mrcs", images, views, canvas, image_shape,
                    binning, pixel * binning, args)
        stack_name = "aligned.mrcs"
        if ctf_executable:
            center_offset = volume_center(shape) * binning + origin - np.asarray(unbinned) / 2
            stack_name = phase_flip(ctf_executable, scratch, tilts, optics, pixel * binning,
                                    canvas, center_offset, args)
        if dose_executable:
            stack_name = dose_weight(dose_executable, scratch, stack_name, doses,
                                     float(optics["rlnVoltage"]), pixel * binning, canvas, args)
        volume_path = run_tilt(executable, scratch, views, shape, canvas, stack_name, args)
        with mrcfile.mmap(volume_path, mode="r+") as volume:
            if volume.data.shape != shape[::-1]:
                raise ValueError(f"IMOD returned {volume.data.shape}; expected {shape[::-1]} (Z,Y,X)")
            volume.header.mapc, volume.header.mapr, volume.header.maps = 1, 2, 3
            volume.header.mx, volume.header.my, volume.header.mz = shape
            volume.header.origin.x = volume.header.origin.y = volume.header.origin.z = 0
            volume.header.nxstart = volume.header.nystart = volume.header.nzstart = 0
            volume.voxel_size = pixel * binning
            volume.set_volume()
            if proj:
                mid = shape[2] // 2 + args.centre_proj
                lo = max(0, mid - args.thickness_proj // 2)
                hi = min(shape[2], mid + args.thickness_proj // 2 + 1)
                if hi <= lo:
                    raise ValueError("Requested central Z projection does not intersect the volume")
                with mrcfile.new(scratch / "project.mrc") as image:
                    image.set_data(volume.data[lo:hi].sum(axis=0, dtype=np.float32))
                    image.voxel_size = pixel * binning
        abort_if_requested(args.o)
        if proj:
            (scratch / "project.mrc").replace(proj)
        volume_path.replace(output)


def fingerprint(args, executables, series_path, inputs, settings):
    arguments = {key: str(value) for key, value in vars(args).items()
                 if key not in {"only_do_unfinished", "j", "o"}}
    files = []
    for path in dict.fromkeys([Path(__file__), *map(Path, executables), series_path, *(x[0] for x in inputs)]):
        stat = path.stat()
        files.append((str(path.resolve()), stat.st_size, stat.st_mtime_ns))
    return hashlib.sha256(json.dumps([arguments, files, settings], sort_keys=True).encode()).hexdigest()


def run(args):
    executable = shutil.which("tilt")
    if not executable:
        raise ValueError("IMOD tilt is unavailable on PATH; load the IMOD module in the job environment")
    executable = os.path.abspath(executable)
    ctf_executable = None
    if not args.no_ctf:
        ctf_executable = shutil.which("ctfphaseflip")
        if not ctf_executable:
            raise ValueError("IMOD ctfphaseflip is unavailable on PATH; load IMOD or use --no_ctf")
        ctf_executable = os.path.abspath(ctf_executable)
    dose_executable = None
    if not args.no_dose_weighting:
        dose_executable = shutil.which("mtffilter")
        if not dose_executable:
            raise ValueError("IMOD mtffilter is unavailable on PATH; load IMOD or use --no_dose_weighting")
        dose_executable = os.path.abspath(dose_executable)
    executables = [tool for tool in (executable, ctf_executable, dose_executable) if tool]
    source = args.t
    if args.i:
        blocks = read_star(args.i)
        values = [block["rlnTomoTomogramsFile"] for block in blocks.values()
                  if isinstance(block, dict) and "rlnTomoTomogramsFile" in block]
        if len(values) != 1:
            raise ValueError("Optimisation set must contain one rlnTomoTomogramsFile")
        source = resolve(values[0], args.i.parent)
    blocks = read_star(source)
    block_name, table = loop_with(blocks, NAME)
    if block_name != "global":
        raise ValueError("RELION tomogram group STAR must have a data_global block")
    if table.empty or table[NAME].duplicated().any():
        raise ValueError("Input STAR must contain unique tomogram names")
    if args.tn:
        table = table.loc[table[NAME] == args.tn].copy()
        if table.empty:
            raise ValueError(f"Tomogram {args.tn!r} not found")
    required = [SERIES, PIXEL]
    ctf_labels = ("rlnVoltage", "rlnSphericalAberration", "rlnAmplitudeContrast", "rlnTomoHand")
    if ctf_executable:
        required.extend(ctf_labels)
    if dose_executable and "rlnVoltage" not in required:
        required.append("rlnVoltage")
    for column in required:
        if column not in table:
            raise ValueError(f"Input STAR is missing {column}")
    active = (1, 2) if args.generate_split_tomograms else (0,)
    for column in (TOMOGRAM, TOMOGRAM + "Half1", TOMOGRAM + "Half2", *PROJECTIONS):
        if column in table:
            table = table.drop(columns=column)
    table[SERIES] = table[SERIES].astype(object)
    completed_markers = []
    for index, row in table.iterrows():
        abort_if_requested(args.o)
        name = str(row[NAME])
        if not name or name in {".", ".."} or "/" in name or "\\" in name or any(c.isspace() for c in name):
            raise ValueError(f"Invalid tomogram name {name!r}")
        print(f"Reconstructing {name}", flush=True)
        series = resolve(row[SERIES], source.parent)
        tilt_blocks = read_star(series)
        tilt_name, tilts = loop_with(tilt_blocks, Y_TILT)
        tilts = tilts.copy()
        if tilts.empty or PRE_EXPOSURE not in tilts:
            raise ValueError(f"{series}: expected views and rlnMicrographPreExposure")
        pixel = float(row[PIXEL])
        if not math.isfinite(pixel) or pixel <= 0:
            raise ValueError(f"{name}: tilt-series pixel size must be positive")
        binning = args.bin if args.binned_angpix is None else args.binned_angpix / pixel
        if binning < 1:
            raise ValueError("Output pixel size must be at least the input pixel size")
        unbinned = args.w, args.h, args.d
        shape = (int(args.w / binning + 0.5), int(args.h / binning + 0.5), int(args.d / binning))
        if min(shape) < 2:
            raise ValueError(f"Output volume dimensions are too small: {shape}")
        tilts[Y_TILT] = tilts[Y_TILT].astype(float) + args.tiltangle_offset
        doses = None
        if dose_executable:
            if float(row["rlnVoltage"]) not in (200, 300):
                raise ValueError("IMOD dose weighting requires 200 or 300 kV")
            doses = dose_table(tilts, row, args.dose_per_tilt)
        for half in active:
            suffix = f"_half{half}" if half else ""
            output = args.o / "tomograms" / f"rec_{name}{suffix}.mrc"
            output.parent.mkdir(parents=True, exist_ok=True)
            proj = args.o / "projections" / output.name if args.do_proj else None
            if proj:
                proj.parent.mkdir(parents=True, exist_ok=True)
            inputs = source_images(row, tilts, half, series, args.split_by_tilt)
            selection = slice(half - 1, None, 2) if half and args.split_by_tilt else slice(None)
            selected = tilts.iloc[selection].copy()
            inputs = inputs[selection]
            if len(inputs) < 2:
                raise ValueError(f"{name}: weighted backprojection requires at least two selected views")
            marker = output.with_suffix(".complete")
            ctf_settings = [str(row.get(label)) for label in (*ctf_labels, "rlnTomoDefocusSlope")]
            stamp = fingerprint(args, executables, series, inputs,
                                [half, shape, binning, pixel, ctf_settings,
                                 doses[selection].tolist() if doses is not None else None])
            if (args.only_do_unfinished and output.is_file() and marker.is_file()
                    and marker.read_text() == stamp and (proj is None or proj.is_file())):
                print(f"Continuing: already completed {output}", flush=True)
            else:
                marker.unlink(missing_ok=True)
                selected_doses = doses[selection] if doses is not None else None
                reconstruct(executable, ctf_executable, dose_executable, inputs, selected, row,
                            selected_doses, shape, unbinned, binning, pixel, output, proj, args)
                marker.write_text(stamp)
            completed_markers.append(marker)
            table.loc[index, TOMOGRAM + (f"Half{half}" if half else "")] = str(output)
            if proj:
                table.loc[index, PROJECTIONS[half]] = str(proj)
        for axis, size in zip("XYZ", unbinned):
            table.loc[index, f"rlnTomoSize{axis}"] = size
        table.loc[index, "rlnTomoTomogramBinning"] = binning
        # Copy the per-series STAR into the job, as RELION does. RELION
        # locates the tilt loop by matching its block name to rlnTomoName.
        tilt_blocks.pop(tilt_name)
        for key in ("rlnMicrographName", "rlnMicrographNameEven", "rlnMicrographNameOdd"):
            if key in tilts:
                tilts[key] = tilts[key].map(lambda value: relocate_image_path(value, series.parent))
        tilt_blocks[name] = tilts
        updated = args.o / "tilt_series" / f"{name}.star"
        atomic_star(tilt_blocks, updated)
        table.loc[index, SERIES] = str(updated)
        if STACK in row and isinstance(row[STACK], str) and row[STACK] not in ("", "?", "."):
            table.loc[index, STACK] = str(resolve(row[STACK], series.parent))
    for axis in "XYZ":
        key = f"rlnTomoSize{axis}"
        table[key] = table[key].astype(int)
    blocks[block_name] = table
    target = args.o / "tomograms.star"
    atomic_star(blocks, target)
    atomic_star({"output_nodes": pd.DataFrame({
        "rlnPipeLineNodeName": [str(target)],
        "rlnPipeLineNodeTypeLabel": [NODE_TYPE],
    })}, args.o / "RELION_OUTPUT_NODES.star")
    abort_if_requested(args.o)
    for marker in completed_markers:
        marker.unlink(missing_ok=True)


def arguments(argv):
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--t", type=Path, help="aligned RELION tomograms/tilt-series STAR")
    source.add_argument("--i", type=Path, help="RELION optimisation-set STAR")
    parser.add_argument("--o", required=True, type=Path, help="RELION job output directory")
    parser.add_argument("--pipeline_control", "--pipeline-control", type=Path,
                        help=argparse.SUPPRESS)
    parser.add_argument("--tn", help="reconstruct one tomogram by name")
    for axis, default in (("w", 4096), ("h", 4096), ("d", 2048)):
        parser.add_argument(f"--{axis}", type=int, default=default, help=f"unbinned dimension (default {default})")
    sampling = parser.add_mutually_exclusive_group()
    sampling.add_argument("--binned_angpix", type=float, help="output voxel size in angstroms; default 10")
    sampling.add_argument("--bin", type=float, help="binning relative to the input tilt series")
    parser.add_argument("--generate_split_tomograms", action="store_true", help="write independent halves")
    parser.add_argument("--split_by_tilt", action="store_true", help="split alternating tilt rows instead of movie frames")
    projection = parser.add_mutually_exclusive_group()
    projection.add_argument("--do_proj", action="store_true", help="write central Z-slice sum")
    projection.add_argument("--no_proj", dest="do_proj", action="store_false",
                            help="omit central Z-slice sum (default)")
    parser.set_defaults(do_proj=False)
    parser.add_argument("--centre_proj", type=int, default=0)
    parser.add_argument("--thickness_proj", type=int, default=10)
    parser.add_argument("--tiltangle_offset", type=float, default=0)
    for axis in "xyz":
        parser.add_argument(f"--{axis}0", type=float, default=0, help="unbinned RELION origin coordinate")
    parser.add_argument("--cutoff", type=float, default=0.5, help="IMOD radial cutoff in cycles/pixel")
    parser.add_argument("--falloff", type=float, default=0, help="IMOD Gaussian falloff sigma in cycles/pixel")
    parser.add_argument("--no_dose_weighting", action="store_true",
                        help="skip IMOD mtffilter dose weighting (enabled by default)")
    parser.add_argument("--dose_per_tilt", type=float,
                        help=f"override the exposure per tilt image in e-/Å² "
                             f"(fallback without metadata: {DEFAULT_DOSE_PER_TILT:g})")
    parser.add_argument("--no_ctf", action="store_true",
                        help="skip IMOD phase flipping (enabled by default)")
    parser.add_argument("--keep_mean", action="store_true")
    parser.add_argument("--only_do_unfinished", action="store_true")
    parser.add_argument("--j", type=int, default=1, help="threads for alignment and IMOD tilt (default 1)")
    args = parser.parse_args(argv)
    if args.pipeline_control is not None and args.pipeline_control.resolve() != args.o.resolve():
        parser.error("--pipeline_control and --o must designate the same job directory")
    if args.bin is None and args.binned_angpix is None:
        args.binned_angpix = 10
    floats = (args.cutoff, args.falloff, args.tiltangle_offset, args.x0, args.y0, args.z0)
    if (not all(map(math.isfinite, floats)) or not 0 < args.cutoff <= 0.5 or args.falloff < 0
            or min(args.w, args.h, args.d, args.j, args.thickness_proj) < 1):
        parser.error("Invalid dimensions, threads, projection thickness, angles or radial filter")
    sampling = args.bin if args.binned_angpix is None else args.binned_angpix
    if not math.isfinite(sampling) or sampling <= 0:
        parser.error("Sampling must be finite and positive")
    if args.dose_per_tilt is not None and (
            args.no_dose_weighting or not math.isfinite(args.dose_per_tilt) or args.dose_per_tilt <= 0):
        parser.error("--dose_per_tilt must be positive and requires dose weighting")
    if args.split_by_tilt and not args.generate_split_tomograms:
        parser.error("--split_by_tilt requires --generate_split_tomograms")
    return args


@contextmanager
def job(output):
    output.mkdir(parents=True, exist_ok=True)
    with (output / ".relion-imod.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        for marker in MARKERS:
            (output / marker).unlink(missing_ok=True)
        marker = MARKERS[0]
        try:
            yield
        except (Aborted, KeyboardInterrupt):
            marker = MARKERS[2]
            raise
        except BaseException:
            marker = MARKERS[1]
            raise
        finally:
            (output / marker).touch()


def terminate(_signal, _frame):
    raise Aborted("Termination requested")


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if "-h" in argv or "--help" in argv:
        arguments(argv)
    output_parser = argparse.ArgumentParser(add_help=False, allow_abbrev=False)
    output_parser.add_argument("--o", type=Path, required=True)
    output, _ = output_parser.parse_known_args(argv)
    signal.signal(signal.SIGTERM, terminate)
    try:
        with job(output.o):
            args = arguments(argv)
            run(args)
    except (Aborted, KeyboardInterrupt) as error:
        print(f"Aborted: {error}", file=sys.stderr)
        return 2
    except (OSError, ValueError, RuntimeError, KeyError) as error:
        print(f"Error: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
