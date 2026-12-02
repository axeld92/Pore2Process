"""Run an additional isolated baseline carrier grid using the existing OpenLB executable."""
import argparse
from datetime import datetime, timezone
from pathlib import Path
from uuid import uuid4

from pore2process_demo.io import read_json, sha, write_json
from ..run import BINARY, BUILD_RECORD, HERE, OUT, P, execute


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resolution", type=int, default=40)
    parser.add_argument("--output", type=Path, help="A fresh run directory. Defaults to a unique study run.")
    args = parser.parse_args()
    n = args.resolution
    if not 8 <= n <= 128 or n % 2:
        parser.error("use an even resolution between 8 and 128 for midplane extraction")
    stamp = read_json(BUILD_RECORD)
    sources = {path.name: sha(path) for path in (HERE / "openlb").iterdir() if path.is_file()}
    if stamp["source_sha256"] != sources or sha(BINARY) != stamp["binary_sha256"]:
        raise ValueError("Rebuild the case before running the carrier refinement")
    tag = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + f"-carrier-n{n}-{uuid4().hex[:8]}"
    output = (args.output or OUT / "runs" / tag).resolve()
    output.mkdir(parents=True, exist_ok=False)
    bubble = P["bubble"]
    u0 = bubble["reference_reynolds"] * bubble["lattice_kinematic_viscosity"] / n
    steps = round(bubble["carrier_end_reference_advection_times"] * n / u0)
    native = ["hydro", n, 1, steps, max(1, steps//80), bubble["base_interface_width_cells"]]
    write_json(output / "command.json", dict(native_args=native, binary_sha256=stamp["binary_sha256"],
                                             model_sources=stamp["source_sha256"]))
    print(output, flush=True)
    execute(output, native)


if __name__ == "__main__":
    main()
