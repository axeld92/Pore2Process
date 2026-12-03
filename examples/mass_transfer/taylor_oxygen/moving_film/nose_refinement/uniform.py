"""Exercise the native interior with an exactly uniform, accelerating liquid."""
import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from pore2process_demo.io import write_json
from .run import execute


def check():
    n = 40
    lateral_speed = .002
    parent_acceleration = 28.454 * .045 * (.36/n) / n**2
    # In the stock Liang/TRT scheme the half-force velocity enters the
    # odd TRT collision, and the explicit force uses the even relaxation.
    parent_factor = 1 + .5*(1/1.6-1/.635)
    expected = parent_factor*parent_acceleration
    results = []
    with TemporaryDirectory() as tmp:
        parent = Path(tmp)
        kinetic = np.zeros((28, 28, 28, 43), dtype="<f8")
        kinetic[..., 0] = 1.
        kinetic[..., 3] = lateral_speed
        for step in range(3):
            kinetic.tofile(parent/f"parent_{step}.bin")
        for ratio in (1, 2, 3, 4):
            run = parent/f"r{ratio}"
            run.mkdir()
            substeps = ratio**2
            (run/"patch.in").write_text(
                f"{n} {ratio} 4 0\n4 31 7 34 7 34\n6 29 9 32 9 32\n"
                f"3 0 1 2\n2 {substeps} {2*substeps}\n")
            execute("patch", [parent], run, 2)
            centre = []
            for step in (substeps, 2*substeps):
                raw = np.fromfile(run/f"slice_{step}.bin", dtype="<f8").reshape(24*ratio, 24*ratio, 4, 4)
                # Measure the interior momentum response in the central
                # nodes, away from the imposed reservoir.
                local = raw[11*ratio:13*ratio, 11*ratio:13*ratio].copy()
                local[..., 1:] *= ratio  # common parent velocity units
                centre.append(local)
            first, last = centre
            increment = last[..., 1]-first[..., 1]
            phase_error = float(np.max(np.abs(np.asarray(centre)[..., 0]-1.)))
            lateral_error = float(np.max(np.abs(np.asarray(centre)[..., 2:]-[lateral_speed, 0.])))
            acceleration_error = float(np.max(np.abs(increment/expected-1.)))
            if phase_error > 1e-12 or lateral_error > 1e-12 or acceleration_error > 1e-9:
                raise ValueError(f"Uniform-liquid scaling failed at refinement {ratio}: "
                                 f"phase {phase_error}, lateral {lateral_error}, "
                                 f"acceleration {acceleration_error}, observed {increment.mean()}")
            results.append(dict(ratio=ratio, forcing_response=parent_factor, prescribed_parent_lu=parent_acceleration,
                                expected_parent_increment_lu=expected,
                                observed_increment_lu=float(increment.mean()), phase_error=phase_error,
                                lateral_velocity_error_lu=lateral_error,
                                relative_acceleration_error=acceleration_error))
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    results = check()
    if args.output:
        write_json(args.output, results)
    print(results)
