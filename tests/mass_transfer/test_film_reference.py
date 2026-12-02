"""The high-Péclet footprint alone is insensitive to incorrect axial end conditions."""
import numpy as np
import pytest

from examples.mass_transfer.taylor_oxygen.film_reference import mean_flux


def test_full_film_reference_against_independent_finite_volume_flux():
    # At these dimensionless properties the parabolic solution is materially different.
    diffusivity, velocity, height, length = .7, 1., .5, 1.
    nx, ny = 24, 12
    dx, dy = length / nx, height / ny
    cells = np.arange(nx * ny).reshape(nx, ny)
    matrix = np.zeros((cells.size, cells.size))
    source = np.zeros(cells.size)

    # Internal flux is centred advection plus two-point diffusion. Both cells
    # share each face. The inlet supplies zero oxygen, the outlet carries U*c.
    def add_shared_faces(left, right, from_left, from_right):
        matrix[left, left] += from_left
        matrix[left, right] += from_right
        matrix[right, left] -= from_left
        matrix[right, right] -= from_right

    axial_diffusion = diffusivity * dy / dx
    half_flow = velocity * dy / 2
    add_shared_faces(cells[:-1], cells[1:], half_flow + axial_diffusion, half_flow - axial_diffusion)
    transverse_diffusion = diffusivity * dx / dy
    add_shared_faces(cells[:, :-1], cells[:, 1:], transverse_diffusion, -transverse_diffusion)
    matrix[cells[-1], cells[-1]] += velocity * dy
    gas_cells = cells[:, 0]
    matrix[gas_cells, gas_cells] += 2 * transverse_diffusion
    source[gas_cells] += 2 * transverse_diffusion

    concentration = np.linalg.solve(matrix, source)
    observed = gas_cells[nx // 4:3 * nx // 4]
    numerical_flux = 2 * diffusivity / dy * np.mean(1 - concentration[observed])
    exact = mean_flux(diffusivity, velocity, height, length, .25, .75)
    assert numerical_flux == pytest.approx(exact["full_advection_diffusion_m_s"], rel=.004)
