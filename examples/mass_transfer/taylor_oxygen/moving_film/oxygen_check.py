"""Independently audit moving-grid oxygen ledgers, source identities and flux curves."""
import argparse
from pathlib import Path

import numpy as np

from pore2process_demo.io import read_json, sha
from .oxygen_study import BASE, HERE, T1, T2

REFERENCE = HERE / "reference"
SURFACE_CASES = ("moving_continuity_0.1", "moving_normal_0.1", "frozen_continuity_0.1",
                 "frozen_normal_0.1", "half_cadence_continuity", "half_cadence_normal")


def check_budget(case):
    """Recover independent layer inventories from the external and shared fluxes."""
    flux = np.asarray(case["budgets_m2"])
    scale = case["budget_scale_m2"]
    if flux.shape != (11,) or not np.all(np.isfinite(flux)) or not scale > 0:
        raise ValueError("Invalid moving-volume oxygen ledger")
    gas, join, gross_join = flux[:3]
    fine = case["final_fine_mass_m2"] - case["initial_fine_mass_m2"]
    bulk = case["final_bulk_mass_m2"] - case["initial_bulk_mass_m2"]
    fine_error = fine - gas + join + sum(flux[3:6])
    bulk_error = bulk - join + sum(flux[6:10])
    if max(abs(fine_error), abs(bulk_error), abs(fine_error+bulk_error)) > 1e-11*scale:
        raise ValueError("The independent fine and bulk oxygen inventories do not close")
    if gross_join < abs(join)-1e-12*scale or max(case["peak_inventory_error_scaled"]) > 1e-11:
        raise ValueError("The shared oxygen flux or an intermediate inventory is inconsistent")
    lo, hi = case["concentration_bounds"]
    if not -1e-9 <= lo <= hi <= 1+1e-9:
        raise ValueError("Concentration left its physical interval")
    if case["peak_gcl_error_fraction_of_cell_volume"] > 1e-10:
        raise ValueError("A mesh sweep does not reproduce its independently computed cell volume")
    if not 0 < case["peak_total_step_weight"] <= .75*(1+1e-8):
        raise ValueError("The explicit transport step exceeded its boundedness limit")
    for values in case["regions"].values():
        measured = values["mean_flux_m_s"]*values["mean_arclength_m"]*(T2-T1)
        if not np.isclose(measured, values["integrated_uptake_m2"], rtol=1e-12, atol=1e-25):
            raise ValueError("The mean gas flux disagrees with the time-integrated uptake")
    if case.get("frozen_at_age_s") is not None:
        if max(case[k] for k in ("peak_gcl_residual_m2_s", "peak_relative_cell_volume_change",
                                  "gas_mesh_tangent_rms_m_s", "gas_mesh_normal_rms_m_s")) != 0:
            raise ValueError("Frozen carrier produced a moving mesh")


def check_control_record(record):
    cases = record["cases"]
    errors = []
    for dx in (.2, .1, .05):
        row = cases[f"stretch_{dx}"]
        exact, measured = row["exact_mean_flux_m_s"], row["regions"]["sheet"]["mean_flux_m_s"]
        errors.append(abs(measured/exact-1))
        if not np.isclose(row["peak_relative_cell_volume_change"], .24, rtol=1e-10):
            raise ValueError("The analytical sheet failed to stretch by 24%")
        if row["budgets_m2"][2] < .01*row["budgets_m2"][0]:
            raise ValueError("The analytical control did not exercise the fine-to-bulk exchange")
    if not errors[0] > errors[1] > errors[2] or errors[2] > .002:
        raise ValueError("Translating/stretching sheet flux did not converge to the analytical result")
    for key, initial in (("uniform_zero_flux", .37), ("saturated", 1.)):
        row = cases[key]
        if max(abs(np.asarray(row["concentration_bounds"])-initial)) > 1e-9:
            raise ValueError("Moving mesh changed a uniform concentration")
        if abs(row["budgets_m2"][0]) > 1e-12*row["budget_scale_m2"]:
            raise ValueError("Uniform sheet acquired a spurious oxygen supply")
    reference = cases["stretch_0.1"]["regions"]["sheet"]["mean_flux_m_s"]
    for k, tol in (("tangential_mesh_stationary_translation", 1e-10), ("alternative_sheet", 1e-4)):
        if not np.isclose(cases[k]["regions"]["sheet"]["mean_flux_m_s"], reference, rtol=tol, atol=0):
            raise ValueError(f"Analytical sheet flux changed in {k}")


def check_record(path, derived=None, check_retained_curve=True):
    record = read_json(path)
    if [T1,T2] != record["oxygen_interval_s"]:
        raise ValueError("The oxygen flux averaging interval changed")
    for name, digest in record["sources"].items():
        if digest != sha(HERE.parent / name):
            raise ValueError(f"Oxygen source identity differs for {name}")
    for case in record["cases"].values():
        check_budget(case)
    if record["stage"] == "controls":
        check_control_record(record)
        return
    if record["stage"] == "spherical_control":
        diffusivity = record["diffusivity_m2_s"]
        exact = 2*np.sqrt(diffusivity/np.pi)/(np.sqrt(T1)+np.sqrt(T2)) + diffusivity/record["radius_m"]
        if not np.isclose(record["exact_flux_m_s"],exact,rtol=1e-13,atol=0.):
            raise ValueError("The analytical spherical diffusion flux is inconsistent")
        for closure in ("continuity","normal"):
            errors = []
            for dx in (.2,.1,.05):
                row = record["cases"][f"{closure}_{dx}"]
                errors.append(abs(row["regions"]["sheet"]["mean_flux_m_s"]/exact-1))
                if row["peak_relative_cell_volume_change"] < .2:
                    raise ValueError("The spherical control failed to redistribute curved cell volumes")
            if not errors[0] > errors[1] > errors[2] or errors[-1] > .001:
                raise ValueError("Moving-sphere uptake did not converge to the radial diffusion result")
        return
    if record["stage"] == "inclination_check":
        baseline = read_json(REFERENCE/record["baseline_file"])
        n = baseline["carrier_cells"]
        reflected = read_json(HERE/f"native/reference/reflection_n{n}.json")
        if not (record["native_series_sha256"] == baseline["native_series_sha256"] == reflected["native_series_sha256"]
                and record["carrier_sha256"] == baseline["carrier_sha256"]):
            raise ValueError("Inclination and oxygen sensitivity used different carrier data")
        if derived is not None and sha(derived/f"reflection_n{n}.npz") != record["reflection_profile_sha256"]:
            raise ValueError("Regenerated transverse observations differ from the inclined-uptake calculation")
        pre,post = (record["cases"][key]["regions"] for key in ("in_plane","in_plane_plus_beta_uz"))
        for region in pre:
            reference_flux = baseline["cases"]["moving_normal_0.1"]["regions"][region]["mean_flux_m_s"]
            before,after = pre[region]["mean_flux_m_s"],post[region]["mean_flux_m_s"]
            change = record["changes"][region]
            if not (np.isclose(before,reference_flux,rtol=1e-12,atol=0)
                    and np.isclose(after/before-1,change["relative_flux_change"],rtol=1e-10,atol=1e-15)
                    and np.isclose(after-before,change["flux_change_m_s"],rtol=1e-10,atol=1e-17)):
                raise ValueError("The matched transverse-velocity sensitivity is inconsistent")
        return
    n = record["carrier_cells"]
    measured = REFERENCE / Path(record["carrier_source"]).with_suffix(".json")
    kin = read_json(measured)
    compact = REFERENCE / f"kinematic_input_n{n}.npz"
    if not (record["iso_level"] == kin["level"]
            and record["native_series_sha256"] == kin["series_sha256"]
            and record["native_compact_input_sha256"] == sha(compact) == kin["compact_source_sha256"]
            and record["carrier_sha256"] == kin["sha256"]):
        raise ValueError(f"Native flow and oxygen carrier identity differ at N={n}")
    if record["minimum_wall_clearance_um"] <= record["sampled_liquid_depth_um"]:
        raise ValueError("The moving oxygen mesh extends into the solid wall")
    if derived is not None and sha(derived/record["carrier_source"]) != record["carrier_sha256"]:
        raise ValueError("The regenerated kinematic input differs from the oxygen input")
    for closure in ("continuity", "normal"):
        moving, frozen = (record["cases"][f"{mode}_{closure}_0.1"] for mode in ("moving","frozen"))
        if not (moving["frozen_at_age_s"] is None and frozen["frozen_at_age_s"] == T1
                and moving["taper_length_um"] == frozen["taper_length_um"]
                and moving["dx_um"] == frozen["dx_um"] == .1
                and moving["native_series_stride"] == frozen["native_series_stride"] == 1):
            raise ValueError("Moving and frozen controls use different inputs")
        if min(moving["gas_mesh_tangent_rms_m_s"],moving["gas_mesh_normal_rms_m_s"]) <= 0:
            raise ValueError("Bubble oxygen did not follow the changing native surface")
    retained_curve = REFERENCE / f"oxygen_surface_n{n}.csv"
    if check_retained_curve and record["iso_level"] == .5 and retained_curve.exists() and "surface_curve_comparisons" in record:
        check_surface_csv(record,retained_curve)


def check_surface_csv(record, path):
    curve = np.genfromtxt(path,delimiter=",",names=True)
    station,s = curve["station_fraction"],curve["mean_s_over_H"]
    expected_station = (np.arange(len(curve))+.5)/len(curve)
    if not np.allclose(station,expected_station,rtol=1e-12) or np.any(np.diff(s) <= 0):
        raise ValueError("Flux curve lost the order of the moving surface stations")
    for comparison,results in record["surface_curve_comparisons"].items():
        a,b = comparison.split("_to_")
        baseline = curve[a.replace("_0.1","")+"_m_s"]
        change = curve[b.replace("_0.1","")+"_m_s"] - baseline
        for region,output in results.items():
            selected = np.ones(len(curve),dtype=bool) if region == "full" else (s >= .20) & (s <= .65)
            delta = change[selected]
            peak = np.argmax(np.abs(delta))
            expected = [np.mean(abs(delta)), abs(delta[peak]), s[selected][peak],
                        np.sqrt(np.mean(delta**2))/baseline[selected].mean()]
            saved = [output[k] for k in ("mean_abs_m_s","peak_abs_m_s","peak_location_s_H",
                                         "rms_relative_to_reference_flux")]
            if not np.allclose(expected,saved,rtol=1e-9,atol=1e-14):
                raise ValueError("Published surface curve disagrees with the native-cadence and closure records")


def write_surface(record_path, destination):
    """Export time-and-area averaged fluxes for matching fractional arc stations."""
    rec = read_json(record_path)
    rows = []
    names = ["station_fraction", "mean_s_over_H", "mean_centroid_x_over_H"]
    run = BASE/"runs"/rec["run_id"]
    for key in SURFACE_CASES:
        with np.load(run/(key+"_surface.npz")) as curve:
            if not rows:
                rows.extend([curve["station_fraction"],curve["mean_arclength_coordinate_over_H"],
                             curve["mean_centroid_axial_coordinate_over_H"]])
            if not np.array_equal(rows[0],curve["station_fraction"]):
                raise ValueError("Flux profiles use different fractional arc stations")
            rows.append(curve["flux_m_s"])
            names.append(key.replace("_0.1","")+"_m_s")
    np.savetxt(destination,np.column_stack(rows),fmt="%.14g",delimiter=",",
               header=",".join(names),comments="")
    check_surface_csv(rec,destination)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("records",type=Path,nargs="*",help="Compact oxygen records to audit")
    parser.add_argument("--derived",type=Path,help="Also hash the regenerated flow coefficient arrays")
    parser.add_argument("--surface",type=Path,help="Export six flux curves for one record")
    args = parser.parse_args()
    records = args.records or sorted(REFERENCE.glob("oxygen_*.json"))
    if not records:
        parser.error("No oxygen records found")
    for path in records:
        check_record(path,args.derived,check_retained_curve=args.surface is None)
        print(f"Verified {path.name}")
    if args.surface:
        if len(records) != 1:
            parser.error("--surface needs exactly one full carrier record")
        write_surface(records[0],args.surface)


if __name__ == "__main__":
    main()
