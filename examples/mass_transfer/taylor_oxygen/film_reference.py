"""Independent steady plug-film flux with axial diffusion and a flux-defined inlet."""
from math import pi, sqrt

import numpy as np


def mean_flux(diffusivity, velocity, depth, length, start, stop, modes=128):
    """Return mean gas flux divided by the inlet driving concentration, in m/s.

    The liquid fills 0 < y < depth. The gas maintains c=1 at y=0 and the
    wall at y=depth is impermeable. At the inlet U*c-D*c_x=0; at the
    outlet c_x=0. The observed part of the surface lies between start and stop.
    """
    if min(diffusivity, velocity, depth) <= 0 or not 0 < start < stop <= length or modes < 1:
        raise ValueError("Require positive material properties and a downstream sampling interval")
    k = (np.arange(modes) + 0.5) * pi / depth
    width = stop - start

    def decaying_mean(rate, distance):
        return np.exp(-rate * distance) * -np.expm1(-rate * width) / (rate * width)

    # The deficit eigenfunction sin(ky) has amplitude 2/(h*k) at the inlet
    # in the parabolic case. Its normal derivative gives every mode weight 2D/h.
    weight = 2 * diffusivity / depth
    parabolic = weight * decaying_mean(diffusivity * k**2 / velocity, start).sum()

    # D f'' - U f' - D k² f = 0 has roots -alpha, beta. Write the
    # growing mode relative to the outlet so its exponential never overflows.
    alpha = 2 * diffusivity * k**2 / (velocity + np.hypot(velocity, 2 * diffusivity * k))
    beta = velocity / diffusivity + alpha
    reflected = alpha / beta * np.exp(-alpha * length)
    inlet_factor = 1 + diffusivity * alpha / velocity * (1 - reflected * np.exp(-beta * length))
    finite = weight * ((decaying_mean(alpha, start) + reflected * decaying_mean(beta, length - stop))
                       / inlet_factor).sum()
    half_space = 2 * sqrt(diffusivity * velocity / pi) / (sqrt(stop) + sqrt(start))
    return {"full_advection_diffusion_m_s": float(finite),
            "parabolic_finite_film_m_s": float(parabolic),
            "parabolic_half_space_m_s": half_space}
