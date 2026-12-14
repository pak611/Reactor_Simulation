"""Reproduce the Mini Project 1 transient, scenario envelope and numerical checks."""
import csv
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "build/mp1"
CASE = ROOT / "cases/mp1/pump_trip.nml"
SOLVER = ROOT / "build/pump_trip_1d"
SCENARIOS = {
    "nominal": {}, "stuck_shut": {"stuck": True}, "no_buoyancy": {"beta": 0},
    "fast_stop": {"rundown": 10}, "slow_stop": {"rundown": 30},
    "low_core_loss": {"shared_loss_fraction": .15}, "high_core_loss": {"shared_loss_fraction": .65},
    "long_pump_return": {"pump_length": 28}, "resistive_flap": {"flap_loss": .48},
    "stiff_flap": {"cracking_pa": 75}, "high_decay": {"decay_fraction": .09},
    "hotter_channel": {"hot_power_factor": 1.6, "hot_flow_factor": .65},
    "low_film": {"film_factor": .65}, "low_fuel_conductance": {"fuel_wall_ua": 1.2e6},
    "low_inertia_solids": {"fuel_capacity": 150000, "wall_capacity": 60000},
    "small_pool": {"pool_volume": 95},
    "combined_stress": {"rundown": 10, "stuck": True, "shared_loss_fraction": .65, "decay_fraction": .09,
                        "hot_power_factor": 1.6, "hot_flow_factor": .65, "film_factor": .65,
                        "fuel_wall_ua": 1.2e6, "pool_volume": 95},
    "half_dt": {"dt": .125}, "double_axial": {"n": 16},
}


def run_case(path, overrides, *, case=CASE):
    with TemporaryDirectory(dir=path.parent) as tmp:
        stage = Path(tmp) / "history.csv"
        args = [SOLVER, case, stage]
        if overrides:
            nml = Path(tmp) / "overrides.nml"
            entries = []
            for name, value in overrides.items():
                literal = (".true." if value else ".false.") if isinstance(value, bool) else str(value)
                if isinstance(value, Path):
                    literal = "'" + str(value.resolve()).replace("'", "''") + "'"
                entries.append(f" {name}={literal}")
            nml.write_text("&screen\n" + ",\n".join(entries) + "\n/\n")
            args.append(nml)
        subprocess.run(args, cwd=ROOT, check=True)
        data = np.genfromtxt(stage, delimiter=",", names=True, ndmin=1)
        if not np.all(np.isfinite(data.view(float))) or not np.all(np.diff(data["time_s"]) > 0):
            raise ArithmeticError(f"Invalid native history: {path.name}")
        stage.replace(path)
    return data


def crossing(time, mask, sustain=0.):
    """First saved time satisfying the condition continuously for at least sustain seconds."""
    starts = np.flatnonzero(mask & ~np.r_[False, mask[:-1]])
    ends = np.flatnonzero(mask & ~np.r_[mask[1:], False])
    for i, j in zip(starts, ends, strict=True):
        if time[j]-time[i] >= sustain:
            return float(time[i])
    return None


def summarize(h):
    t = h["time_s"]
    result = {"open_s": crossing(t, h["flap_kg_s"] > 1e-8)}
    for pct in (10, 50):
        result[f"passive{pct}_s"] = crossing(t, (h["core_kg_s"] > 0) &
                                             (h["flap_kg_s"] >= pct/100*h["core_kg_s"]), 2.)
    result.update(final_core_kg_s=h["core_kg_s"][-1], final_flap_kg_s=h["flap_kg_s"][-1],
                  final_pool_C=h["pool_C"][-1], min_Re=h["min_Re"].min(),
                  first_transition_s=crossing(t, h["min_Re"] < 4000),
                  first_wall_screen_s=crossing(t, h["max_wall_C"] >= 100),
                  first_bulk_screen_s=crossing(t, h["max_water_C"] >= 100),
                  first_reversal_s=crossing(t, (h["pump_kg_s"] < 0) | (h["core_kg_s"] <= 0)),
                  max_mass_error_kg_s=h["mass_error_kg_s"].max(),
                  max_momentum_error_Pa=h["momentum_error_Pa"].max(),
                  max_energy_error_J=abs(h["net_input_J"]-h["stored_J"]).max())
    for solid in ("water", "wall", "fuel"):
        col = f"max_{solid}_C"
        i = h[col].argmax()
        result[col] = h[col][i]
        result[f"{solid}_peak_s"] = t[i]
    return result


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for label, inputs in SCENARIOS.items():
        h = run_case(OUT / f"{label}.csv", inputs)
        if h["time_s"][0] != 0 or h["time_s"][-1] != 360:
            raise ArithmeticError(f"{label}: missing full 0-360 s interval")
        rows.append({"case": label, **summarize(h)})
    with (OUT / "summary.csv").open("w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    print(f"{len(rows)} full-interval cases: {OUT / 'summary.csv'}")


if __name__ == "__main__":
    main()
