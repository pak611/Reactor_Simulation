"""Predict the one-pump benchmark, then separately test conditional thermal transport."""
import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from openpyxl import load_workbook

from python.runs.mp1 import ROOT, crossing, run_case


OUT = ROOT / "build/lofa"
CASE = ROOT / "cases/lofa/pump_trip.nml"
EXPERIMENT = ROOT / "cases/lofa/experiment.json"
SCENARIOS = {
    "nominal": {}, "low_decay": {"decay_fraction": .04}, "high_decay": {"decay_fraction": .09},
    "short_half_time": {"rundown": 8}, "long_half_time": {"rundown": 18},
    "longer_secondary": {"secondary_stop": 24}, "half_dt": {"dt": .125},
}
TEMPERATURES = {"inlet_C": "Inlet RTD", "T0_C": "Core top", "T1_C": "0.5 m above core",
                "T2_C": "1.5 m above core", "T3_C": "Chimney top"}


def _samples(rows, clock, column, trip):
    pairs = []
    for row in rows:
        time, value = row[clock], row[column]
        if time is None and value is None:
            continue
        if time == f"{trip} (scram)":
            time = trip
        if not isinstance(time, (int, float)) or not isinstance(value, (int, float)):
            raise ValueError(f"Incomplete or nonnumeric LOFA sample: {time!r}, {value!r}")
        pairs.append((time - trip, value))
    data = np.array(sorted(pairs))
    if not pairs or not np.isfinite(data).all() or not (np.diff(data[:, 0]) > 0).all():
        raise ValueError("Missing, nonfinite or duplicate LOFA samples")
    return data


def measurements(case):
    book = load_workbook(ROOT / case["workbook"], read_only=True, data_only=True)
    try:
        inputs = list(book["Inputs"].iter_rows(min_row=3, max_col=6, values_only=True))
        results = list(book["Results"].iter_rows(min_row=4, max_col=7, values_only=True))
    finally:
        book.close()
    trip = case["scram_workbook_s"]
    if [r[2] for r in inputs if r[3] == "SCRAM"] != [trip]:
        raise ValueError("Case and workbook SCRAM times disagree")
    data = {"primary_m3_h": _samples(inputs, 0, 1, trip), "secondary_m3_h": _samples(inputs, 4, 5, trip),
            "inlet_C": _samples(results, 0, 1, trip)}
    for i in range(4):
        data[f"T{i}_C"] = _samples(results, 2, 3+i, trip)
    return data


def sensor_history(h, pretrip):
    """Extend the steady initial condition to the record start; apply the inlet instrument response."""
    t = h["time_s"]
    series = {key: np.r_[h[key][0], h[key]] for key in ("primary_m3_h", *TEMPERATURES)}
    series["time_s"] = np.r_[-pretrip, t]
    rtd = series["inlet_C"]
    for i, dt in enumerate(np.diff(t), start=2):
        rtd[i] = (5*rtd[i-1] + dt*rtd[i])/(5+dt)
    return series


def score(pred, observed, *, channels=("primary_m3_h", *TEMPERATURES)):
    rows = []
    for key in channels:
        sample = observed[key]
        t, value = sample[sample[:, 0] >= 0].T
        if not len(t) or t[0] < pred["time_s"][0] or t[-1] > pred["time_s"][-1]:
            raise ValueError(f"Missing prediction or measurements for {key}")
        error = np.interp(t, pred["time_s"], pred[key])-value
        rows.append(dict(channel=key, units="m3/h" if key == "primary_m3_h" else "deg C", samples=len(t),
                         first_s=t[0], last_s=t[-1], bias=error.mean(), rmse=np.sqrt(np.mean(error**2))))
    return rows


def write_rows(path, rows):
    with path.open("w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def thermal_trials(case, observed, baseline, late_open):
    """Conditional replays: identical heat generation, no fitted thermocouple temperatures."""
    event = case["observed_flap_open_after_trip_s"]
    side = {"takeoff_z": 2.25, "interconnection_m3_h": case["initial_interconnection_flow_m3_h"]}
    early = {"imposed_open_s": event}
    trials = {"nominal": {}, "release_late": {"imposed_open_s": late_open}, "release_at_event": early,
              "side_takeoff": side, "side_release": side | early,
              "side_release_residual_HX": side | early | {"secondary_floor": .05},
              "side_release_half_dt": side | early | {"dt": .125}}
    rows = []
    for label, inputs in trials.items():
        h = baseline if label == "nominal" else run_case(OUT / f"{label}.csv", inputs, case=CASE)
        if h["time_s"][0] != 0 or h["time_s"][-1] != baseline["time_s"][-1]:
            raise ArithmeticError(f"Incomplete thermal trial: {label}")
        pred = sensor_history(h, case["scram_workbook_s"])
        for key in TEMPERATURES:
            t, obs = observed[key].T
            predictions = np.interp(t, pred["time_s"], pred[key])
            for phase, mask in (("pretrip", t < 0), ("before_open", (t >= 0) & (t < event)),
                                ("transition", (t >= event) & (t < 180)), ("late", t >= 180), ("posttrip", t >= 0)):
                error = (predictions-obs)[mask]
                if not error.size:
                    raise ValueError(f"No {key} measurements during {phase}")
                rows.append(dict(case=label, channel=key, phase=phase, samples=len(error),
                                 measured_mean_C=obs[mask].mean(), model_mean_C=predictions[mask].mean(),
                                 bias_C=error.mean(), rmse_C=np.sqrt(np.mean(error**2))))
    write_rows(OUT / "thermal_trials.csv", rows)


def chimney_scores(h, observed, start):
    """Score only the lower probes, on their own clocks; never score the mouth forcing."""
    t = h["time_s"]
    rows = []
    for stats in score(h, observed, channels=("T2_C", "T1_C", "T0_C")):
        key = stats["channel"]
        sample_t, measured = observed[key].T
        rows.append(dict(channel=key, samples=stats["samples"], rmse_C=stats["rmse"], bias_C=stats["bias"],
                         measured_cooling_s=crossing(sample_t, (sample_t >= start) & (measured <= 25), 5.),
                         predicted_cooling_s=crossing(t, (t >= start) & (h[key] <= 25), 5.),
                         measured_end_C=measured[-1], predicted_end_C=np.interp(sample_t[-1], t, h[key])))
    return rows


def coastdown_trials(case, observed, two_stream, primary_file):
    """Replace only the pump-branch flow constraint, ending both members at the last primary sample."""
    primary = observed["primary_m3_h"]
    # No reading at trip: anchor the shared steady point using the workbook's initial flow.
    forcing = np.vstack(([0., primary[0, 1]], primary[primary[:, 0] > 0]))
    np.savetxt(primary_file, forcing, fmt="%.15g")
    stop = forcing[-1, 0]
    rows = []
    for model, options in (("baseline", {}), ("two_stream", two_stream)):
        for mode, flow in (("solved", {}), ("recorded", {"primary_file": primary_file})):
            h = run_case(OUT/f"coastdown_{model}_{mode}.csv", options | flow | {"dt": .02, "duration": stop}, case=CASE)
            t = h["time_s"]
            if t[0] != 0 or t[-1] != stop:
                raise ArithmeticError(f"Incomplete coastdown trial: {model}, {mode}")
            if flow and not np.allclose(h["primary_m3_h"], np.interp(t, *forcing.T), rtol=0, atol=1e-8):
                raise ArithmeticError("Native primary flow disagrees with the imposed record")
            pred = sensor_history(h, case["scram_workbook_s"])
            channels = [k for k in TEMPERATURES if not (model == "two_stream" and k == "T3_C")]
            for phase, start in (("posttrip", 0), ("rebound", case["observed_flap_open_after_trip_s"])):
                samples = {k: observed[k][(observed[k][:, 0] >= start) & (observed[k][:, 0] <= stop)] for k in channels}
                for stats in score(pred, samples, channels=channels):
                    key = stats["channel"]
                    last, value = samples[key][-1]
                    rows.append(dict(model=model, primary=mode, window=phase, **stats,
                                     last_measured_C=value, last_model_C=np.interp(last, pred["time_s"], pred[key])))
    write_rows(OUT/"coastdown_scores.csv", rows)


def chimney_trials(case, observed):
    """Test local cold-stream transport; only T3 is passed to the conditional native runs."""
    side = {"takeoff_z": 2.25, "interconnection_m3_h": case["initial_interconnection_flow_m3_h"]}
    end = case["end_workbook_s"]-case["scram_workbook_s"]
    start = case["observed_flap_open_after_trip_s"]
    rows = []
    with TemporaryDirectory(dir=OUT) as tmp:
        mouth = Path(tmp)/"mouth.dat"
        samples = observed["T3_C"]
        np.savetxt(mouth, samples[samples[:, 0] >= 0], fmt="%.15g")
        for label, inputs in (
            ("chimney_pool", {}), ("chimney_T3", {"mouth_file": mouth}),
            ("chimney_T3_single", {"mouth_file": mouth, "exchange_loss": 0}),
            ("chimney_T3_high_loss", {"mouth_file": mouth, "exchange_loss": 4}),
            ("chimney_T3_half_dt", {"mouth_file": mouth, "dt": .125}),
            ("chimney_T3_fine_axial", {"mouth_file": mouth, "n": 16}),
        ):
            h = run_case(OUT/f"{label}.csv", side | {"exchange_loss": 2} | inputs, case=CASE)
            t = h["time_s"]
            if t[0] != 0 or t[-1] != end:
                raise ArithmeticError(f"Incomplete counterflow run: {label}")
            boundary = "measured T3" if "mouth_file" in inputs else "modeled pool"
            rows.extend(dict(case=label, mouth=boundary, **r) for r in chimney_scores(h, observed, start))
        coastdown_trials(case, observed, side | {"exchange_loss": 2, "mouth_file": mouth}, Path(tmp)/"primary.dat")
    write_rows(OUT/"chimney_scores.csv", rows)


def main():
    case = json.loads(EXPERIMENT.read_text())
    observed = measurements(case)
    event = case["observed_flap_open_after_trip_s"]
    t_obs, q_obs = observed["primary_m3_h"].T
    if not (t_obs[0] <= event <= t_obs[-1]):
        raise ValueError("Observed event falls outside the measured primary flow record")
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    baseline = None
    late_open = None
    for label, inputs in SCENARIOS.items():
        h = run_case(OUT / f"{label}.csv", inputs, case=CASE)
        t = h["time_s"]
        if t[0] != 0 or t[-1] != case["end_workbook_s"]-case["scram_workbook_s"]:
            raise ArithmeticError(f"Incomplete LOFA transient: {label}")
        opening = crossing(t, h["flap_kg_s"] > 1e-8)
        pred = sensor_history(h, case["scram_workbook_s"])
        scores = score(pred, observed)
        if label == "nominal":
            baseline, late_open = h, opening
            write_rows(OUT / "comparison_scores.csv", scores)
        rows.append(dict(case=label, observed_open_s=event, predicted_open_s=opening,
                         predicted_minus_observed_s=None if opening is None else opening-event,
                         measured_primary_at_event_m3_h=np.interp(event, t_obs, q_obs),
                         predicted_primary_at_event_m3_h=np.interp(event, t, h["primary_m3_h"]),
                         primary_rmse_m3_h=scores[0]["rmse"], power_at_event_MW=np.interp(event, t, h["power_W"])/1e6,
                         max_mass_error_kg_s=h["mass_error_kg_s"].max(), max_momentum_error_Pa=h["momentum_error_Pa"].max(),
                         max_energy_error_J=abs(h["net_input_J"]-h["stored_J"]).max()))
    write_rows(OUT / "summary.csv", rows)
    if baseline is None or late_open is None:
        raise ValueError("The matched late-release control needs a nominal predicted opening")
    thermal_trials(case, observed, baseline, late_open)
    chimney_trials(case, observed)
    print(f"{len(rows)} predictive cases plus thermal, chimney and measured-coastdown diagnostics: {OUT}")


if __name__ == "__main__":
    main()
