"""Check the projection conventions against the RELION and IMOD source equations."""

import unittest

import numpy as np
import pandas as pd

from reconstruct import aligned_geometry


def relion_project(voxel, image_shape, dimensions, binning, origin, pixel, angles, shifts):
    """RELION 5.0.1 Tomogram::setProjectionMatrix and backproject."""
    x, y, z = np.radians(angles)
    point = np.asarray(voxel) * binning + origin - np.asarray(dimensions) // 2
    a, b, c = point
    b, c = np.cos(x) * b - np.sin(x) * c, np.sin(x) * b + np.cos(x) * c
    a = np.cos(y) * a + np.sin(y) * c
    return np.array([np.cos(z) * a - np.sin(z) * b,
                     np.sin(z) * a + np.cos(z) * b]) + np.asarray(shifts) / pixel + (
                         np.asarray(image_shape[::-1]) // 2)


def imod_project(voxel, canvas, shape, view):
    """IMOD tilt.f90 backprojection and dumpSlice, followed by scipy's warp."""
    width, height, depth = shape
    ny, nx = canvas
    x, y, z = voxel
    x_tilt, y_tilt, matrix, source = view
    alpha, beta = -np.radians([x_tilt, y_tilt])
    xx = x + 1 - (width // 2 + 0.5)
    yy = y + 1 + (ny - height) // 2 - (ny / 2 + 0.5)
    zz = depth - z - (depth // 2 + 0.5)
    u = xx * np.cos(beta) + yy * np.sin(alpha) * np.sin(beta) + zz * np.cos(alpha) * np.sin(beta)
    v = yy * np.cos(alpha) - zz * np.sin(alpha)
    return (matrix @ [v, u] + source)[::-1]


class ProjectionGeometry(unittest.TestCase):
    def test_imod_and_relion_project_to_same_source_coordinates(self):
        maximum_error = 0.0
        comparisons = 0
        for dimensions in ((64, 60, 48), (65, 61, 49), (79, 62, 55)):
            for image in ((66, 62), (65, 63), (40, 40)):
                for binning in (1, 1.002, 1.7, 2, 2.35):
                    width, height, depth = dimensions
                    shape = (int(width / binning + 0.5), int(height / binning + 0.5),
                             int(depth / binning))
                    for offset in (0, -12.75, 16.125):
                        for origin in (np.zeros(3), np.array([1.25, -5.5, 3.75])):
                            for x, y, z in ((0, 0, 0), (4, 43, -12), (-11, -61, 28),
                                            (13, 16, -179)):
                                tilts = pd.DataFrame([{
                                    "rlnTomoXTilt": x, "rlnTomoYTilt": y + offset,
                                    "rlnTomoZRot": z, "rlnTomoXShiftAngst": -3.4,
                                    "rlnTomoYShiftAngst": 7.2,
                                }])
                                views, canvas = aligned_geometry(
                                    tilts, image, shape, dimensions, binning, 1.37, origin)
                                self.assertEqual(views[0][:2], (x, y + offset))
                                for voxel in ((0, 0, 0), tuple(np.asarray(shape) - 1), (11, 8, 3)):
                                    expected = relion_project(
                                        voxel, image, dimensions, binning, origin, 1.37,
                                        (x, y + offset, z), (-3.4, 7.2))
                                    actual = imod_project(voxel, canvas, shape, views[0])
                                    maximum_error = max(maximum_error, np.max(np.abs(expected - actual)))
                                    comparisons += 1
        print(f"\n{comparisons} coordinate comparisons; maximum error {maximum_error:.3g} input pixels")
        self.assertLess(maximum_error, 1e-10)
