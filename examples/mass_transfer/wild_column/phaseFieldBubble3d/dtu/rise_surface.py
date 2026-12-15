"""Measure one periodic bubble from saved OpenLB VTI blocks. No solver is run."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from vtkmodules.util.numpy_support import numpy_to_vtk, vtk_to_numpy
from vtkmodules.vtkCommonDataModel import vtkImageData
from vtkmodules.vtkFiltersCore import (
    vtkImageAppend, vtkMarchingCubes, vtkMassProperties, vtkMultiObjectMassProperties, vtkProbeFilter,
)
from vtkmodules.vtkIOXML import vtkXMLImageDataReader


def read_image(files, side):
    """Use each owned cell exactly once, regardless of the MPI partition."""
    assembled = vtkImageAppend()
    assembled.PreserveExtentsOn()
    coverage = np.zeros((side,) * 3, np.uint8)
    digest = hashlib.sha256()
    for file in files:
        digest.update(file.read_bytes())
        reader = vtkXMLImageDataReader()
        reader.SetFileName(str(file))
        reader.Update()
        grid = reader.GetOutput()
        origin = np.array(grid.GetOrigin()) / np.array(grid.GetSpacing())
        a = np.rint(origin).astype(int)
        b = a + np.array(grid.GetDimensions())
        if np.max(abs(a - origin)) > 1e-3 or np.any(a < 0) or np.any(b > side):
            raise ValueError(f"Invalid block location in {file}")
        coverage[tuple(slice(i, j) for i, j in zip(a[::-1], b[::-1]))] += 1
        grid.SetSpacing(1.0, 1.0, 1.0)
        grid.SetOrigin(0.0, 0.0, 0.0)
        grid.SetExtent(int(a[0]), int(b[0] - 1), int(a[1]), int(b[1] - 1), int(a[2]), int(b[2] - 1))
        grid.GetPointData().SetActiveScalars("phi")
        assembled.AddInputData(grid)
    if not np.all(coverage == 1):
        raise ValueError("Missing or repeated cells in the VTI export")
    assembled.Update()
    return assembled.GetOutput(), digest.hexdigest()


def measure(folder, n, step):
    """Recenter by whole cells, then find the closed half-height isosurface."""
    side = 3 * n
    files = sorted((folder / "tmp/vtkData/data").glob(f"phaseFieldBubble3d_iT{step:07d}iC*.vti"))
    image, digest = read_image(files, side)
    data = image.GetPointData()
    phi = vtk_to_numpy(data.GetArray("phi")).reshape((side,) * 3)
    velocity = vtk_to_numpy(data.GetArray("velocity_m_s")).reshape(phi.shape + (3,))
    if not (np.isfinite(phi).all() and np.isfinite(velocity).all()):
        raise ValueError("Nonfinite OpenLB fields")

    # The circular moment only places the cut outside the bubble. VTK
    # integrates the enclosed volume, centroid and area on the triangulation.
    inside = phi < 0.5
    wave = np.exp(2j * np.pi * np.arange(side) / side)
    shifts = []
    for axis in range(3):
        counts = inside.sum(axis=tuple(i for i in range(3) if i != axis))
        location = np.angle(counts @ wave) * side / (2 * np.pi)
        shifts.append(round(side / 2 - location))

    moved = np.roll(phi, shifts, axis=(0, 1, 2))
    centered = vtkImageData()
    centered.CopyStructure(image)
    centered.GetPointData().SetScalars(numpy_to_vtk(moved.ravel(), deep=True))
    # MarchingCubes merges coincident vertices at exact threshold hits.
    surface = vtkMarchingCubes()
    surface.SetInputData(centered)
    surface.SetValue(0, 0.5)
    surface.ComputeNormalsOff()
    stats = vtkMultiObjectMassProperties()
    stats.SetInputConnection(surface.GetOutputPort())
    stats.Update()
    if stats.GetNumberOfObjects() != 1 or not stats.GetAllValid():
        raise ValueError(f"Step {step} lacks a single closed bubble")
    contour = stats.GetOutput()
    mass = vtkMassProperties()
    mass.SetInputData(contour)
    mass.Update()
    if not np.isclose(mass.GetVolume(), stats.GetTotalVolume(), rtol=1e-6):
        raise ValueError(f"Step {step} has inconsistent closed volumes")

    # Read the local OpenLB velocity at each extremity of the actual surface.
    axial = np.roll(velocity[..., 2], shifts, axis=(0, 1, 2))
    field = numpy_to_vtk(axial.ravel(), deep=True)
    field.SetName("uz")
    centered.GetPointData().AddArray(field)
    probe = vtkProbeFilter()
    probe.SetSourceData(centered)
    probe.SetInputData(contour)
    probe.Update()
    z = vtk_to_numpy(contour.GetPoints().GetData())[:, 2]
    uz = vtk_to_numpy(probe.GetOutput().GetPointData().GetArray("uz"))
    if probe.GetValidPoints().GetNumberOfTuples() != len(uz):
        raise ValueError(f"Step {step} has an invalid surface probe")
    centroid = contour.GetFieldData().GetArray("ObjectCentroids").GetTuple3(0)
    center = (np.asarray(centroid) - shifts[::-1]) % side
    bounds = np.asarray(contour.GetBounds()).reshape((3, 2))
    spans = bounds[:, 1] - bounds[:, 0]
    return dict(
        step=step, blocks=len(files), joint_vti_sha256=digest,
        cells=phi.size, gas_cells=phi.size - phi.sum(dtype=float),
        gas_voxels=int(inside.sum()), min_phi=float(phi.min()), max_phi=float(phi.max()),
        negative_phi_cells=int(np.count_nonzero(phi < 0)),
        above_one_excess_cells=(phi[phi > 1] - 1).sum(dtype=float),
        max_speed_m_s=float(np.linalg.norm(velocity, axis=-1).max()),
        inside_z_m_s=velocity[..., 2][inside].mean(dtype=float),
        components=stats.GetNumberOfObjects(), closed=bool(stats.GetAllValid()),
        centroid_xyz_cells=center.tolist(), spans_xyz_cells=spans.tolist(),
        aspect=spans[:2].mean() / spans[2], volume_cells=stats.GetTotalVolume(),
        area_cells2=mass.GetSurfaceArea(),
        top_z_cells=float((z.max().item() - shifts[0]) % side),
        bottom_z_cells=float((z.min().item() - shifts[0]) % side),
        top_uz_m_s=uz[z == z.max()].mean(dtype=float),
        bottom_uz_m_s=uz[z == z.min()].mean(dtype=float),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("steps", type=int, nargs="*")
    args = parser.parse_args()
    values = (args.folder / "args.txt").read_text().splitlines()
    opts = dict(zip(values[::2], values[1::2], strict=True))
    resolution = int(opts["--RESOLUTION"])
    grid_files = (args.folder / "tmp/vtkData/data").glob("phaseFieldBubble3d_iT*.vtm")
    steps = args.steps or sorted(int(path.stem.split("_iT")[1]) for path in grid_files)
    if not steps:
        parser.error("No exported bubble snapshots")
    for index in steps:
        print(json.dumps(measure(args.folder, resolution, index), allow_nan=False), flush=True)
