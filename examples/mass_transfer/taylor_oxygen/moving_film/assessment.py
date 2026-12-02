"""Compare moving and frozen oxygen fluxes on the same native flow and species grids."""
import argparse
from pathlib import Path
import tomllib

import numpy as np

from pore2process_demo.io import read_json, sha, write_json
from . import wall


HERE = Path(__file__).resolve().parent
REFERENCE = HERE/"reference"
CLOSURES = ("continuity", "normal")


def regional_flux(case):
    rates = case["regions"]
    nose = 1000*rates["nose"]["mean_flux_m_s"]
    film = 1000*rates["wall_film"]["mean_flux_m_s"]
    if min(nose, film) <= 0:
        raise ValueError("Regional absorption fluxes must be positive")
    return dict(nose_mm_s=nose, film_mm_s=film, film_excess_percent=100*(film/nose-1))


def paired(oxygen, phase):
    result = {}
    for closure in CLOSURES:
        case = oxygen["cases"][f"{phase}_{closure}_0.1"]
        if (case["closure"] != closure or case["dx_um"] != .1 or case["all_phase_donors"]
                or case["native_series_stride"] != 1
                or not np.isclose(case["taper_length_um"], oxygen["nominal_taper_um"], rtol=1e-12)):
            raise ValueError("Carrier, donors, reconstruction or oxygen spacing differ in a paired case")
        expected_frozen_time = oxygen["oxygen_interval_s"][0] if phase == "frozen" else None
        if case["frozen_at_age_s"] != expected_frozen_time:
            raise ValueError("The frozen oxygen control must use the middle of the exposure")
        result[closure] = regional_flux(case)
    result["spread_percentage_points"] = abs(result["continuity"]["film_excess_percent"]-
                                             result["normal"]["film_excess_percent"])
    return result


def assessment():
    protocol = tomllib.loads((HERE/"protocol.toml").read_text())
    wall_record = read_json(REFERENCE/"wall.json")
    if (wall_record["source_sha256"] != sha(Path(wall.__file__))
            or wall_record["age_range"] != protocol["absorption_carrier_age_range"]):
        raise ValueError("Wall diagnostics or averaging interval differ from the published study")
    comparison = []
    for gap in wall_record["cases"]:
        n = gap["n"]
        native = read_json(HERE/f"native/reference/series_n{n}.json")
        kin = read_json(REFERENCE/f"kinematics_n{n}.json")
        oxygen = read_json(REFERENCE/f"oxygen_n{n}.json")
        scales = oxygen["physical_scaling"]
        if (scales["H_m"] != protocol["channel_width_m"] or scales["U0_m_s"] != protocol["reference_velocity_m_s"]
                or scales["D_m2_s"] != protocol["diffusivity_m2_s"] or kin["level"] != protocol["tracked_liquid_fraction"]
                or oxygen["oxygen_interval_s"] != protocol["flux_oxygen_age_s"]):
            raise ValueError("Oxygen scenario or interface level differs between cases")
        if not (kin["extraction_sha256"] == sha(HERE/"kinematics.py")
                and native["manifest_sha256"] == gap["series_sha256"] == kin["series_sha256"]
                and gap["compact_sha256"] == sha(REFERENCE/gap["compact_file"]) == kin["compact_source_sha256"]
                and oxygen["carrier_sha256"] == kin["sha256"] and oxygen["carrier_cells"] == n):
            raise ValueError(f"Native samples, tracked interface and oxygen must share the same flow at N={n}")
        recomputed_gap = wall.summarize(REFERENCE/gap["compact_file"])
        for section in ("mid_body_at_age_2", "wall_region_space_time_mean"):
            for key, expected in gap[section].items():
                actual = recomputed_gap[section][key]
                if actual is None and expected is None:
                    continue
                if expected is None or actual is None or not np.allclose(actual, expected, rtol=1e-12, atol=1e-12):
                    raise ValueError(f"Wall diagnostic {key} differs from the native profiles at N={n}")
        moving, frozen = paired(oxygen, "moving"), paired(oxygen, "frozen")
        change = {}
        for method in CLOSURES:
            change[method] = {region: 100*(moving[method][field]/frozen[method][field]-1)
                              for region, field in (("nose", "nose_mm_s"), ("wall_film", "film_mm_s"))}
        tapers = {factor: regional_flux(oxygen["cases"][f"moving_taper_{factor}"])["film_excess_percent"]
                  for factor in ("0.5", "2.0")}
        markers = {}
        for label in (45, 55):
            level_kin = read_json(REFERENCE/f"kinematics_n{n}_phi{label}.json")
            level_oxygen = read_json(REFERENCE/f"oxygen_n{n}_phi{label}.json")
            if (level_oxygen["iso_level"] != label/100 or level_kin["extraction_sha256"] != kin["extraction_sha256"]
                    or level_oxygen["native_series_sha256"] != native["manifest_sha256"]
                    or level_oxygen["carrier_sha256"] != level_kin["sha256"]):
                raise ValueError("The phase-level control must use the same time-resolved flow")
            levels = paired(level_oxygen, "moving")
            markers[f"{label/100:.2f}"] = {key: levels[key]["film_excess_percent"] for key in CLOSURES}
        fine = {method: regional_flux(oxygen["cases"][f"moving_{method}_0.05"]) for method in CLOSURES}
        spacing_change = {method: fine[method]["film_excess_percent"]-moving[method]["film_excess_percent"]
                          for method in CLOSURES}
        strain = {}
        for method in CLOSURES:
            regional = oxygen["cases"][f"moving_{method}_0.1"]["regions"]
            strain[method] = {region: regional[region]["near_surface_compressive_strain_mean_s_inverse"]
                              for region in ("nose", "wall_film")}
        comparison.append(dict(n=n, moving=moving, frozen=frozen, motion_flux_change_percent=change,
                               alternative_taper_film_excess_percent=tapers, phase_level_film_excess_percent=markers,
                               moving_at_005_um=fine, finer_oxygen_mesh_change_percentage_points=spacing_change,
                               near_surface_compressive_strain_s_inverse=strain))
    if [case["n"] for case in comparison] != protocol["flow_cells_across_channel"]:
        raise ValueError("The results must include each of the specified native flow grids")
    return dict(normalization=protocol["flux_normalization"],
                species_spacing_um=protocol["comparison_oxygen_spacing_um"], averaging_oxygen_age_ms=[.1, .2],
                native_window_t_star=list(wall.AGE_RANGE), comparisons=comparison)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, help="Write the paired comparisons to JSON")
    args = p.parse_args()
    data = assessment()
    if args.output:
        write_json(args.output, data)
    for row in data["comparisons"]:
        for field in ("frozen", "moving"):
            table = row[field]
            print(f'N={row["n"]} {field}: wall-film excess '
                  f'{table["continuity"]["film_excess_percent"]:.2f}% and '
                  f'{table["normal"]["film_excess_percent"]:.2f}%')
