"""Sample the water halfway between periodic copies in existing DTU field exports."""

import argparse
import json
from pathlib import Path

import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy

from rise_surface import read_image


def measure(folder, record, n, slices=None):
    """Use the nearest lattice plane at half the box length ahead of the centroid."""
    side = 3 * n
    step = record["step"]
    files = sorted((folder / "tmp/vtkData/data").glob(f"phaseFieldBubble3d_iT{step:07d}iC*.vti"))
    image, digest = read_image(files, side)
    if digest != record["joint_vti_sha256"]:
        raise ValueError(f"Field checksum differs from the measured surface at {step}")
    data = image.GetPointData()
    phi = vtk_to_numpy(data.GetArray("phi")).reshape((side,) * 3)
    uz = vtk_to_numpy(data.GetArray("velocity_m_s"))[:, 2].reshape(phi.shape)
    x, y, z = record["centroid_xyz_cells"]
    plane = round(z + side / 2) % side
    offsets = np.arange(side)
    rx = (offsets - x + side / 2) % side - side / 2
    ry = (offsets - y + side / 2) % side - side / 2
    radius = np.hypot(rx[None, :], ry[:, None]) / n
    if phi[plane].min() < 0.99:
        raise ValueError(f"Measurement plane intersects the interface at {step}")
    speed = uz[plane]
    if slices is not None:
        # Output is exclusively for visualizing the saved OpenLB velocity.
        mid = round(y) % side
        shift = (side // 2 - round(z), side // 2 - round(x))
        np.savez_compressed(
            slices / f"n{n}_{step}.npz",
            uz=np.roll(uz[:, mid, :], shift, axis=(0, 1)),
            phi=np.roll(phi[:, mid, :], shift, axis=(0, 1)),
        )
    return dict(
        step=step, plane=plane, min_phi=float(phi[plane].min()),
        disk_radius_D_4_m_s=speed[radius <= 0.25].mean(dtype=float),
        disk_radius_D_2_m_s=speed[radius <= 0.5].mean(dtype=float),
        outer_m_s=speed[radius >= 1.0].mean(dtype=float),
        plane_m_s=speed.mean(dtype=float),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--slices", type=Path, help="Optional directory for axial sections at 10, 50 and 100 ms")
    args = parser.parse_args()
    values = (args.folder / "args.txt").read_text().splitlines()
    opts = dict(zip(values[::2], values[1::2], strict=True))
    resolution = int(opts["--RESOLUTION"])
    if args.slices:
        args.slices.mkdir(exist_ok=True)
    for i, line in enumerate((args.folder / "shape.jsonl").read_text().splitlines(), 1):
        where = args.slices if i in (5, 25, 50) else None
        print(json.dumps(measure(args.folder, json.loads(line), resolution, where), allow_nan=False), flush=True)
