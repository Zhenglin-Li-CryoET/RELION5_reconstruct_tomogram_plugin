"""External-job tests with synthetic STAR and MRC inputs."""
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

import mrcfile
import numpy as np
import pandas as pd
import starfile


PLUGIN = Path(__file__).resolve().parents[1]
FAKE_TILT = """import json
import os
import sys
import mrcfile
import numpy as np

assert sys.argv[1:] == ["-StandardInput"]
params = dict(line.split(maxsplit=1) for line in sys.stdin.read().splitlines() if " " in line)
assert params["Radial"] == "0.5 0"
assert params["Mode"] == "2"
if "EXPECTED_THREADS" in os.environ:
    assert os.environ["OMP_NUM_THREADS"] == os.environ["EXPECTED_THREADS"]
    assert os.environ["IMOD_PROCESSORS"] == os.environ["EXPECTED_THREADS"]
start, end = map(int, params["Slice"].split(","))
angles = np.loadtxt(params["TiltFile"])
if "EXPECTED_ANGLES" in os.environ:
    np.testing.assert_allclose(angles, json.loads(os.environ["EXPECTED_ANGLES"]), atol=1e-10)
    np.testing.assert_allclose(np.loadtxt(params["XTiltFile"]),
                               json.loads(os.environ["EXPECTED_XTILTS"]), atol=1e-10)
with mrcfile.open(params["InputProjections"]) as stack:
    assert len(stack.data) == len(angles)
    assert 0 <= start <= end < stack.data.shape[1]
    z = int(params["Thickness"])
    y = end - start + 1
    x = int(params["Width"])
    output = np.full((z, y, x), stack.data.max(), dtype=np.float32)
with mrcfile.new(params["OutputFile"]) as volume:
    volume.set_data(output)
"""


FAKE_CTF = """import shutil
import sys
import numpy as np

assert sys.argv[1:] == ["-StandardInput"]
params = dict(line.split(maxsplit=1) for line in sys.stdin.read().splitlines())
assert params["InputStack"] == "aligned.mrcs"
assert params["OutputFileName"] == "phase_flipped.mrcs"
assert float(params["PixelSize"]) == 0.4
assert int(params["Voltage"]) == 300
assert float(params["SphericalAberration"]) == 2.7
assert float(params["AmplitudeContrast"]) == 0.1
angles = np.loadtxt(params["AngleFile"])
rows = [line.split() for line in open(params["DefocusFile"])]
assert rows[0][-1] == "2"
assert [int(r[0]) for r in rows] == [1, 2, 3, 4]
np.testing.assert_allclose([float(r[2]) for r in rows], angles, atol=1e-10)
np.testing.assert_allclose(angles, [-34, -9, 21, 48], atol=1e-10)
np.testing.assert_allclose([float(r[4]) for r in rows], [2100, 2200, 2300, 2400], atol=1)
shutil.copyfile(params["InputStack"], params["OutputFileName"])
"""


FAKE_DOSE = """import shutil
import sys
import numpy as np

assert sys.argv[1:] == ["-StandardInput"]
params = dict(line.split(maxsplit=1) for line in sys.stdin.read().splitlines())
assert params["InputFile"] == "phase_flipped.mrcs"
assert params["ModeToOutput"] == "2"
assert params["TypeOfDoseFile"] == "2"
assert params["Voltage"] == "300"
assert float(params["PixelSize"]) == 0.4
np.testing.assert_array_equal(np.loadtxt(params["DoseWeightingFile"]),
                              [[0, 3], [3, 3], [6, 3], [9, 3]])
shutil.copyfile(params["InputFile"], params["OutputFile"])
"""


class ExternalJob(unittest.TestCase):
    def setUp(self):
        self.scratch = tempfile.TemporaryDirectory()
        self.addCleanup(self.scratch.cleanup)
        self.root = Path(self.scratch.name)
        self.env = {**os.environ, "PATH": str(self.root) + os.pathsep + os.environ["PATH"],
                    "RELION_IMOD_PYTHON": sys.executable}
        (self.root / "tilt").write_text(f"#!{sys.executable}\n{FAKE_TILT}")
        (self.root / "tilt").chmod(0o755)
        (self.root / "ctfphaseflip").write_text(f"#!{sys.executable}\n{FAKE_CTF}")
        (self.root / "ctfphaseflip").chmod(0o755)
        (self.root / "mtffilter").write_text(f"#!{sys.executable}\n{FAKE_DOSE}")
        (self.root / "mtffilter").chmod(0o755)
        tilts = []
        for index, angle in enumerate((-37, -12, 18, 45)):
            row = dict(rlnTomoYTilt=angle, rlnTomoXTilt=2.5, rlnTomoZRot=7,
                       rlnTomoXShiftAngst=0.8, rlnTomoYShiftAngst=-1.2,
                       rlnMicrographPreExposure=index * 3,
                       rlnDefocusU=20000 + 1000 * index, rlnDefocusV=22000 + 1000 * index)
            for column, amplitude in (("rlnMicrographName", 1), ("rlnMicrographNameEven", 2),
                                      ("rlnMicrographNameOdd", 4)):
                path = f"{index}-{column}.mrc"
                with mrcfile.new(self.root / path) as image:
                    data = np.zeros((12, 14), dtype=np.float32)
                    data[5, 8] = amplitude
                    image.set_data(data)
                row[column] = path
            tilts.append(row)
        starfile.write({"ts": pd.DataFrame(tilts)}, self.root / "tilts.star")
        starfile.write({"global": pd.DataFrame({
            "rlnTomoName": ["001"], "rlnTomoTiltSeriesStarFile": ["tilts.star"],
            "rlnTomoTiltSeriesPixelSize": [2.0], "rlnTomoHand": [-1],
            "rlnVoltage": [300], "rlnSphericalAberration": [2.7], "rlnAmplitudeContrast": [0.1],
        })}, self.root / "aligned.star")
        starfile.write({"optimisation_set": {"rlnTomoTomogramsFile": "aligned.star"}},
                       self.root / "input.star")

    def run_job(self, *options):
        return subprocess.run([str(PLUGIN / "relion_imod_reconstruct"), "--i", "input.star",
                               "--o", "External/job001", "--pipeline_control", "External/job001/",
                               "--w", "14", "--h", "10",
                               "--d", "8", "--binned_angpix", "4", *options],
                              cwd=self.root, env=self.env, capture_output=True, text=True)

    def test_default_dimensions_and_projection(self):
        from reconstruct import arguments

        args = arguments(["--t", "aligned.star", "--o", "External/job001"])
        self.assertEqual((args.w, args.h, args.d), (4096, 4096, 2048))
        self.assertFalse(args.do_proj)
        self.assertFalse(args.no_ctf)
        self.assertFalse(args.no_dose_weighting)

    def test_dose_table_preserves_acquisition_doses_in_stack_order(self):
        from reconstruct import dose_table

        views = pd.DataFrame({"rlnMicrographPreExposure": [4, 0, 6, 2]})
        views.loc[2, "rlnMicrographPreExposure"] = 8
        np.testing.assert_array_equal(dose_table(views, {}, None), [[4, 3], [0, 3], [8, 3], [2, 3]])
        np.testing.assert_array_equal(dose_table(views, {"rlnTomoImportFractionalDose": 1}, None),
                                      [[4, 1], [0, 1], [8, 1], [2, 1]])
        np.testing.assert_array_equal(dose_table(views, {"rlnTomoImportFractionalDose": 1}, 2),
                                      [[4, 2], [0, 2], [8, 2], [2, 2]])
        views["rlnMicrographDoseRate"] = [0.5, 0.25, 0.5, 0.25]
        views["rlnTomoTiltMovieFrameCount"] = [4, 8, 6, 4]
        np.testing.assert_array_equal(dose_table(views, {}, None), [[4, 2], [0, 2], [8, 3], [2, 1]])
        np.testing.assert_array_equal(dose_table(views, {}, 2), [[4, 2], [0, 2], [8, 2], [2, 2]])

    @unittest.skipUnless(shutil.which("mtffilter"), "requires actual IMOD mtffilter")
    def test_imod_filters_late_dose_more_strongly(self):
        from reconstruct import arguments, dose_weight

        size = 128
        tone = np.cos(2 * np.pi * 24 * np.arange(size) / size)
        image = np.tile(tone, (size, 1)).astype(np.float32)
        with mrcfile.new(self.root / "aligned.mrcs") as aligned:
            aligned.set_data(np.stack([image, image]))
            aligned.set_image_stack()
            aligned.voxel_size = 2
        args = arguments(["--t", "unused.star", "--o", str(self.root)])
        output = dose_weight(shutil.which("mtffilter"), self.root, "aligned.mrcs",
                             np.array([[0, 2], [70, 2]]), 300, 2, (size, size), args)
        with mrcfile.open(self.root / output) as weighted:
            amplitudes = weighted.data.mean(axis=1) @ tone
        self.assertGreater(amplitudes[0], 0)
        self.assertLess(abs(amplitudes[1]), amplitudes[0] / 2)

    def test_halves_and_resume(self):
        self.env["EXPECTED_ANGLES"] = "[-34, -9, 21, 48]"
        self.env["EXPECTED_XTILTS"] = "[2.5, 2.5, 2.5, 2.5]"
        self.env["EXPECTED_THREADS"] = "2"
        self.check_halves_and_resume()

    @unittest.skipUnless(all(shutil.which(tool) for tool in ("tilt", "ctfphaseflip", "mtffilter")),
                         "requires IMOD tilt, ctfphaseflip and mtffilter on PATH")
    def test_imod_halves_and_resume(self):
        self.env["PATH"] = os.environ["PATH"]
        self.check_halves_and_resume(ratio_tolerance=0.2)

    def check_halves_and_resume(self, ratio_tolerance=1e-6):
        options = ("--generate_split_tomograms", "--tiltangle_offset", "3", "--do_proj", "--j", "2")
        job = self.root / "External/job001"
        nodes_path = job / "RELION_OUTPUT_NODES.star"
        # Force a failure after both volumes have been written.
        nodes_path.mkdir(parents=True)
        failed = self.run_job(*options)
        self.assertEqual(failed.returncode, 1, failed.stdout + failed.stderr)
        self.assertTrue((job / "RELION_JOB_EXIT_FAILURE").is_file())
        self.assertEqual(failed.stdout.count("Preparing 4 aligned projections with 2 worker(s)"), 2)
        self.assertEqual(failed.stdout.count("IMOD ctfphaseflip parameters:"), 2)
        self.assertEqual(failed.stdout.count("IMOD mtffilter parameters:"), 2)
        self.assertEqual(failed.stdout.count("InputProjections dose_weighted.mrcs"), 2)
        self.assertEqual(len(list((job / "tomograms").glob("*.complete"))), 2)

        nodes_path.rmdir()
        result = self.run_job(*options, "--only_do_unfinished")
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual(result.stdout.count("already completed"), 2)
        self.assertTrue((job / "RELION_JOB_EXIT_SUCCESS").is_file())
        self.assertEqual(list((job / "tomograms").glob("*.complete")), [])
        table = starfile.read(job / "tomograms.star", parse_as_string=["rlnTomoName"])
        self.assertEqual(table.loc[0, "rlnTomoName"], "001")
        self.assertEqual(table.loc[0, "rlnTomoTomogramBinning"], 2)
        paths = [self.root / table.loc[0, f"rlnTomoReconstructedTomogramHalf{i}"] for i in (1, 2)]
        maxima = []
        for path in paths:
            with mrcfile.open(path) as volume:
                self.assertEqual(volume.data.shape, (4, 5, 7))
                self.assertEqual(float(volume.voxel_size.z), 4)
                self.assertTrue(np.isfinite(volume.data).all())
                maxima.append(float(volume.data.max()))
        self.assertAlmostEqual(maxima[1] / maxima[0], 2, delta=ratio_tolerance)
        updated = starfile.read(self.root / table.loc[0, "rlnTomoTiltSeriesStarFile"])
        self.assertEqual(list(updated["rlnTomoYTilt"]), [-34, -9, 21, 48])
        self.assertEqual(list(updated["rlnMicrographPreExposure"]), [0, 3, 6, 9])
        nodes = starfile.read(job / "RELION_OUTPUT_NODES.star")
        self.assertEqual(nodes.loc[0, "rlnPipeLineNodeName"], "External/job001/tomograms.star")
        self.assertTrue((job / "projections/rec_001_half2.mrc").is_file())

    @unittest.skipUnless(shutil.which("ctfphaseflip"), "requires actual IMOD ctfphaseflip")
    def test_imod_flips_the_expected_frequency(self):
        from reconstruct import arguments, phase_flip

        size = 128
        x = np.arange(size)
        unchanged = np.cos(2 * np.pi * 8 * x / size)
        flipped = np.cos(2 * np.pi * 16 * x / size)
        image = np.tile(unchanged + flipped, (size, 1)).astype(np.float32)
        with mrcfile.new(self.root / "aligned.mrcs") as aligned:
            aligned.set_data(np.stack([image, image]))
            aligned.set_image_stack()
        rows = pd.DataFrame({
            "rlnTomoYTilt": [0, 0], "rlnDefocusU": [20000, 20000], "rlnDefocusV": [20000, 20000],
        })
        optics = {
            "rlnTomoTiltSeriesPixelSize": 2.0, "rlnTomoHand": -1, "rlnVoltage": 300,
            "rlnSphericalAberration": 2.7, "rlnAmplitudeContrast": 0.1,
        }
        args = arguments(["--t", "unused.star", "--o", str(self.root)])
        output = phase_flip(shutil.which("ctfphaseflip"), self.root, rows, optics, 2,
                            (size, size), np.zeros(3), args)
        with mrcfile.open(self.root / output) as corrected:
            center = corrected.data[:, 32:-32, 32:-32].mean(axis=(0, 1))
        self.assertGreater(np.dot(center, unchanged[32:-32]), 16)
        self.assertLess(np.dot(center, flipped[32:-32]), -16)

    @unittest.skipUnless(shutil.which("tilt"), "requires an actual IMOD tilt on PATH")
    def test_imod_off_center_bead(self):
        # Forward-project an asymmetric point using known RELION geometry.
        point = np.array([11, -7, 5])
        yy, xx = np.indices((64, 64))
        rows = []
        for index, angle in enumerate(range(-60, 61, 5)):
            radians = np.radians(angle)
            u = np.cos(radians) * point[0] + np.sin(radians) * point[2]
            v = point[1]
            frame = np.exp(-((xx - (32 + u))**2 + (yy - (32 + v))**2) / 4)
            filename = f"bead-{index}.mrc"
            with mrcfile.new(self.root / filename) as image:
                image.set_data(frame.astype(np.float32))
            rows.append(dict(rlnTomoYTilt=angle, rlnTomoZRot=0,
                             rlnTomoXShiftAngst=0, rlnTomoYShiftAngst=0,
                             rlnMicrographName=filename, rlnMicrographPreExposure=index))
        starfile.write({"001": pd.DataFrame(rows)}, self.root / "tilts.star")
        self.env["PATH"] = os.environ["PATH"]
        result = self.run_job("--no_ctf", "--no_dose_weighting", "--w", "64", "--h", "64", "--d", "48", "--binned_angpix", "2")
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        job = self.root / "External/job001"
        self.assertFalse((job / "projections").exists())
        path = job / "tomograms/rec_001.mrc"
        with mrcfile.open(path) as reconstructed:
            peak = np.unravel_index(np.argmax(reconstructed.data), reconstructed.data.shape)
        np.testing.assert_allclose(peak, (29, 25, 43), atol=2)

    @unittest.skipUnless(shutil.which("tilt") and shutil.which("relion_tomo_reconstruct_tomogram"),
                         "requires both IMOD tilt and RELION reconstruction executable")
    def test_native_relion_coordinate_comparison(self):
        from test_geometry import relion_project

        table = starfile.read(self.root / "aligned.star", parse_as_string=["rlnTomoName"])
        table["rlnVoltage"] = 300
        table["rlnSphericalAberration"] = 2.7
        table["rlnAmplitudeContrast"] = 0.1
        starfile.write({"global": table}, self.root / "aligned.star")
        image_shape = (77, 82)
        yy, xx = np.indices(image_shape)
        for shape, binning, offset, origin in [
            ((66, 64, 48), 1, 0, (0, 0, 0)),
            ((67, 65, 49), 1.6, 8.25, (2.0, -4.0, 3.0)),
            ((70, 63, 47), 2.35, -7.5, (-3.0, 2.0, -1.0)),
        ]:
            with self.subTest(shape=shape, binning=binning, offset=offset):
                expected = np.array([28, 15, 12]) if binning == 1 else np.array([17, 13, 9])
                rows = []
                for index, angle in enumerate(range(-60, 61, 5)):
                    x = 7 * np.sin(0.33 * index) - 2
                    z = 14 * np.cos(0.25 * index)
                    shifts = (-2 + 0.4 * index, 4 * np.cos(0.52 * index))
                    u, v = relion_project(expected, image_shape, shape, binning, origin, 2,
                                          (x, angle + offset, z), shifts)
                    image_path = self.root / f"geom-{index}.mrc"
                    with mrcfile.new(image_path, overwrite=True) as image:
                        image.set_data(np.exp(-((xx - u)**2 + (yy - v)**2) / 8).astype(np.float32))
                        image.voxel_size = 2
                    rows.append(dict(rlnMicrographName=image_path.name, rlnMicrographPreExposure=index,
                                     rlnTomoXTilt=x, rlnTomoYTilt=angle, rlnTomoZRot=z,
                                     rlnTomoXShiftAngst=shifts[0], rlnTomoYShiftAngst=shifts[1],
                                     rlnDefocusU=20000, rlnDefocusV=20000, rlnDefocusAngle=0))
                starfile.write({"001": pd.DataFrame(rows)}, self.root / "tilts.star")
                common = ["--t", "aligned.star", "--w", str(shape[0]), "--h", str(shape[1]),
                          "--d", str(shape[2]), "--binned_angpix", str(2 * binning),
                          "--tiltangle_offset", str(offset), "--x0", str(origin[0]),
                          "--y0", str(origin[1]), "--z0", str(origin[2]), "--j", "1"]
                env = {**self.env, "PATH": os.environ["PATH"]}
                native_output = f"native-{binning}/"
                plugin_output = f"plugin-{binning}/"
                commands = [
                    (["relion_tomo_reconstruct_tomogram", "--no_weight"], native_output),
                    ([str(PLUGIN / "relion_imod_reconstruct"), "--no_proj", "--no_ctf", "--no_dose_weighting"], plugin_output),
                ]
                results = []
                for command, output in commands:
                    result = subprocess.run(command + common + ["--o", output], env=env,
                                            cwd=self.root, capture_output=True, text=True, timeout=120)
                    self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                    metadata = starfile.read(self.root / output / "tomograms.star")
                    sizes = tuple(metadata.loc[0, f"rlnTomoSize{axis}"] for axis in "XYZ")
                    self.assertEqual(sizes, shape)
                    if binning > 1:
                        self.assertAlmostEqual(metadata.loc[0, "rlnTomoTomogramBinning"], binning)
                    tilts = starfile.read(self.root / metadata.loc[0, "rlnTomoTiltSeriesStarFile"])
                    np.testing.assert_allclose(tilts["rlnTomoYTilt"],
                                               np.arange(-60, 61, 5) + offset, atol=5e-6, rtol=0)
                    path = self.root / metadata.loc[0, "rlnTomoReconstructedTomogram"]
                    with mrcfile.open(path) as volume:
                        self.assertEqual(tuple(int(volume.header[key]) for key in ("mapc", "mapr", "maps")),
                                         (1, 2, 3))
                        peak = np.array(np.unravel_index(np.nanargmax(volume.data), volume.data.shape))
                        sampling = [float(volume.voxel_size[axis]) for axis in ("x", "y", "z")]
                        results.append((peak[::-1], volume.data.shape, sampling, tilts))
                native, plugin = results
                print(f"\nBin {binning}, Y tilt offset {offset:+g} deg: "
                      f"RELION XYZ peak {native[0].tolist()}, IMOD XYZ peak {plugin[0].tolist()}")
                self.assertEqual(native[1], plugin[1])
                np.testing.assert_allclose(native[2], plugin[2], atol=1e-5, rtol=0)
                for column in ("rlnTomoXTilt", "rlnTomoYTilt", "rlnTomoZRot",
                               "rlnTomoXShiftAngst", "rlnTomoYShiftAngst"):
                    np.testing.assert_allclose(native[3][column], plugin[3][column], atol=5e-6, rtol=0)
                np.testing.assert_allclose(native[0], expected, atol=1, rtol=0)
                np.testing.assert_allclose(plugin[0], expected, atol=1, rtol=0)
                np.testing.assert_allclose(native[0], plugin[0], atol=1, rtol=0)

    def test_failed_options_mark_job(self):
        result = self.run_job("--fourier")
        self.assertNotEqual(result.returncode, 0)
        self.assertTrue((self.root / "External/job001/RELION_JOB_EXIT_FAILURE").is_file())

    def test_abort_marks_job(self):
        job = self.root / "External/job001"
        job.mkdir(parents=True)
        (job / "RELION_JOB_ABORT_NOW").touch()
        result = self.run_job()
        self.assertEqual(result.returncode, 2)
        self.assertTrue((job / "RELION_JOB_EXIT_ABORTED").is_file())


if __name__ == "__main__":
    unittest.main()
