"""Annotated station playback of the nominal 25 MW MP1 calculation."""
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from matplotlib import pyplot as plt
from matplotlib.animation import FFMpegWriter, writers
from matplotlib.patches import Rectangle
from matplotlib.ticker import StrMethodFormatter
import numpy as np

from python.runs.mp1 import CASE, crossing, summarize
from python.visualization.stations import station_network


def trip_diagnostics(run):
    """Recover the two distinct pressure comparisons on the accepted solver clock."""
    # Only the literal scalars of the nominal exercise's flat &screen input are needed.
    source = re.sub(r"!.*", "", CASE.read_text())
    settings = dict(re.findall(r"(\w+)\s*=\s*([^,\s/]+)", source))
    t = run["time_s"]
    if (t[0] != 0 or t[-1] != float(settings["duration"]) or not np.all(np.diff(t) > 0)
            or run["power_W"][0] != float(settings["power0"]) or "outlet_dp_Pa" in run.dtype.names):
        raise ValueError("Use the complete nominal three-branch MP1 history from make mp1.")

    rho, beta, area = (float(settings[k]) for k in ("rho", "beta", "riser_area"))
    length = run["chimney_height_m"]
    plume = np.mean([run[k] for k in run.dtype.names if k.startswith("plume_cell_")], axis=0)
    buoyancy = rho*9.81*beta*length*(plume-run["mouth_in_C"])
    dynamic = run["core_kg_s"]**2/(2*rho*area**2)
    # Backward Euler uses the previous accepted flow, not a centered derivative.
    inertia = float(settings["core_length"])/float(settings["core_area"]) + length/area
    acceleration = np.r_[0., np.diff(run["core_kg_s"])/np.diff(t)]
    inertial = abs(inertia*acceleration)

    summary = summarize(run)
    times = {
        "trip": t[0], "rods": float(settings["rod_start"]), "decay": float(settings["rod_end"]),
        "wall": summary["wall_peak_s"], "fuel": summary["fuel_peak_s"], "water": summary["water_peak_s"],
        "stop": crossing(t, run["head_Pa"] == 0), "transition": summary["first_transition_s"],
        "exchange": crossing(t, buoyancy > dynamic),
        "bulk": crossing(t, (t > 0) & (run["buoyancy_Pa"] > inertial)),
        "upper": crossing(t, (run["upper_plume_kg_s"] > 0) & (run["upper_probe_kg_s"] < 0)),
        "open": summary["open_s"], "share": summary["passive10_s"],
        "reverse": crossing(t, run["lower_probe_kg_s"] < 0),
        "peak_exchange": t[run["exchange_kg_s"].argmax()], "end": t[-1],
    }
    missing = [name for name, time in times.items() if time is None or time not in t]
    if missing:
        raise ValueError(f"Nominal playback events not found on the time grid: {missing}")
    return times, buoyancy, dynamic, inertial


def _captions(run, times, buoyancy, dynamic, inertial):
    """Event titles and readouts use the same samples as the plot markers."""
    idx = {key: np.searchsorted(run["time_s"], time) for key, time in times.items()}
    start, stop = idx["rods"], idx["stop"]
    x, b, r, peak = idx["exchange"], idx["bulk"], idx["reverse"], idx["peak_exchange"]
    return {
        "trip": ("Primary pump trip", "Full power and forced flow at the trip. The secondary pump keeps running."),
        "rods": ("Rod insertion starts",
                 f"Core flow is down to {run['core_kg_s'][start]:.0f} kg/s. Wall and effective fuel peak at "
                 f"{run['max_wall_C'].max():.1f} and {run['max_fuel_C'].max():.1f} °C."),
        "water": ("Hottest core coolant",
                  f"Peak coolant temperature: {run['max_water_C'].max():.1f} °C. The flap is still closed."),
        "decay": ("Rod insertion complete", "Residual heat generation and heat stored in the solids continue to heat the water."),
        "stop": ("Pump head reaches zero",
                 f"Core flow is still {run['core_kg_s'][stop]:.1f} kg/s. The exchanger removes {run['hx_W'][stop]/1e6:.2f} MW."),
        "transition": ("Minimum channel Reynolds number falls below 4,000",
                       "The low-flow heat-transfer and resistance estimates are less certain."),
        "exchange": ("Chimney exchange begins",
                     f"Plume buoyancy {buoyancy[x]:.2f} Pa exceeds dynamic pressure {dynamic[x]:.2f} Pa. Both lower lanes still rise."),
        "bulk": ("Core and riser: a separate pressure crossover",
                 f"Bulk buoyancy {run['buoyancy_Pa'][b]:.2f} Pa exceeds the magnitude of the inertial term {inertial[b]:.2f} Pa."),
        "upper": ("Upper chimney counterflow",
                  "Above the side outlet, the plume rises while pool water descends on the probe side."),
        "open": ("First forward flap flow", "Pool water starts entering the core inlet through the passive return."),
        "share": ("Flap supplies 10% of core flow", "Start of the first interval sustaining at least 10% for two seconds."),
        "reverse": ("Lower probe lane reverses",
                    f"T0 now samples descending water: {run['T0_C'][r-1]:.2f} → {run['T0_C'][r]:.2f} °C. "
                    f"Bulk outlet stays near {run['outlet_C'][r]:.1f} °C."),
        "peak_exchange": ("Peak chimney exchange",
                          f"Exchange reaches {run['exchange_kg_s'][peak]:.2f} kg/s. T0 has cooled to "
                          f"{run['T0_C'][peak]:.2f} °C while the bulk outlet is {run['outlet_C'][peak]:.2f} °C."),
        "end": ("End of transient",
                f"The flap supplies {run['flap_kg_s'][-1]:.2f} of {run['core_kg_s'][-1]:.2f} kg/s "
                f"({100*run['flap_kg_s'][-1]/run['core_kg_s'][-1]:.0f}%). Core flow remains upward."),
    }


@plt.rc_context({"font.family": "DejaVu Sans", "text.color": "#193348", "axes.titlecolor": "#193348",
                 "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#b2c2ca",
                 "xtick.color": "#435c70", "ytick.color": "#435c70", "legend.frameon": False})
def _trip_figure(run):
    times, buoyancy, dynamic, inertial = trip_diagnostics(run)
    captions = _captions(run, times, buoyancy, dynamic, inertial)
    t = run["time_s"]
    navy, blue, hot, green, purple = "#14334a", "#006ba6", "#bf4a08", "#007d66", "#784ba2"
    fig = plt.figure(figsize=(19.2, 10.8))
    fig.add_artist(Rectangle((0, .91), 1, .09, transform=fig.transFigure, color=navy, zorder=-1))
    fig.text(.025, .957, "25 MW  /  Pump trip", color="white", size=18, weight="bold")
    fig.text(.025, .927, "MP1     •     Nominal simulation     /     0–360 s", color="#b5d9e7", size=11)
    title = fig.text(.265, .957, "", color="#ffcc80", size=14, weight="bold")
    detail = fig.text(.265, .927, "", color="white", size=11)
    clock = fig.text(.978, .955, "", color="white", size=19, ha="right", weight="bold")
    window = fig.text(.978, .927, "", color="#b5d9e7", size=10, ha="right")
    fig.add_artist(Rectangle((0, 0), 1, .183, transform=fig.transFigure, color="#f0f5f7", zorder=-1))
    ledger = fig.add_axes((.025, .005, .95, .177))
    diagram = fig.add_axes((.36, .373, .28, .498))
    _, _, _, network_update = station_network(diagram, ledger, run, experiment=False)
    fig.text(.5, .875, "PRIMARY CIRCUIT     /     TWO-LANE CHIMNEY", ha="center", weight="bold", size=11)
    fig.text(.5, .375, "Orange ↑ rising     •     Blue ↓ descending     •     Dashed = closed flap",
             ha="center", size=9)

    axes, traces, labels = [], [], []

    def panel(x, y, width, name, curves, ylim, *, ticks=None, linear=None):
        ax = fig.add_axes((x, y, width, .089))
        if linear is not None:
            # A linear band around zero keeps the signed low-flow regime visible after coastdown.
            ax.set_yscale("symlog", linthresh=linear)
            ax.yaxis.set_major_formatter(StrMethodFormatter("{x:g}"))
        ax.set_ylim(*ylim)
        if ticks is not None:
            ax.set_yticks(ticks)
        ax.set_title(name, loc="left", fontsize=10, weight="bold", pad=6)
        ax.tick_params(labelsize=8, length=2.5)
        ax.grid(axis="y", color="#dfe7eb", lw=.7)
        if ylim[0] < 0:
            ax.axhline(0, color="#8294a1", lw=.85)
        for label, values, color in curves:
            line, = ax.plot([], [], color=color, lw=1.9, label=label)
            dot, = ax.plot([], [], "o", color=color, ms=4.5, clip_on=False, zorder=4)
            traces.append((line, dot, values))
        if len(curves) > 1:
            ax.legend(loc="lower right", bbox_to_anchor=(1, 1.015), ncol=len(curves), fontsize=8.5,
                      columnspacing=1, handlelength=1.35, handletextpad=.38, borderaxespad=0, borderpad=.2)
        cursor = ax.axvline(0, color=navy, lw=.9, ls=":")
        axes.append((ax, cursor))
        return ax

    def mark(ax, key, label, height, color=purple):
        when = times[key]
        guide = ax.axvline(when, ls="--", lw=1, color=color, alpha=.8, zorder=1)
        text = ax.annotate(f"{when:g} s  {label}", (when, height), xycoords=("data", "axes fraction"),
                           xytext=(4, 0), textcoords="offset points", va="center", color=color, fontsize=8.5,
                           weight="bold", bbox=dict(fc="white", ec="none", pad=1, alpha=.9))
        labels.append((when, guide, text))

    rows = [.773, .634, .495, .356, .217]
    left, right, width = .036, .685, .293
    mouth = panel(left, rows[0], width, "M   /   T3 at open mouth  (°C)   ·   modeled pool inflow",
                  [("Mouth", run["T3_C"], blue)], (44.97, 45.17), ticks=[45, 45.05, 45.1, 45.15])
    mark(mouth, "upper", "upper counterflow", .79)
    for y, key, name in zip(rows[1:3], ("T2", "T1"), ("1.5 m above core", "0.5 m above core")):
        ax = panel(left, y, width, f"{key}   /   {name}  (°C)",
                   [("Probe", run[key+"_C"], blue), ("Plume", run[key+"_plume_C"], hot)], (43, 57))
        mark(ax, "reverse", "reversal", .84)
    local = panel(left, rows[3], width, "L   /   T0 at core top  (°C)",
                  [("Probe", run["T0_C"], blue), ("Bulk outlet", run["outlet_C"], hot)], (43, 57))
    mark(local, "reverse", "T0 switches donor", .92)
    inlet = panel(left, rows[4], width, "I   /   Core inlet  (°C)", [("Inlet", run["inlet_C"], blue)], (41, 46))
    mark(inlet, "transition", "Min. Re < 4,000", .83)

    coast = panel(right, rows[0], width, "Coastdown  (% initial)",
                  [(label, 100*run[key]/run[key][0], color) for label, key, color in
                   (("Power", "power_W", hot), ("HX", "hx_W", green),
                    ("Head", "head_Pa", purple), ("Core flow", "core_kg_s", blue))], (0, 112))
    coast.axvspan(times["rods"], times["decay"], color="#ffe5bb", zorder=0)
    mark(coast, "rods", f"rods to {times['decay']:g} s", .79, hot)
    mark(coast, "stop", "zero head", .4)
    peaks = panel(right, rows[1], width, "Core peaks  (°C)",
                  [("Fuel", run["max_fuel_C"], hot), ("Wall", run["max_wall_C"], purple),
                   ("Water", run["max_water_C"], blue)], (40, 119))
    mark(peaks, "wall", "wall / fuel", .88, hot)
    mark(peaks, "water", "water", .65, blue)
    chimney = panel(right, rows[2], width, "Chimney drive  (Pa)",
                    [("Buoyancy", buoyancy, hot), ("Dynamic", dynamic, blue)],
                    (-12, 10000), linear=10, ticks=[-10, 0, 10, 100, 1000, 10000])
    mark(chimney, "exchange", "exchange starts", .85)
    lanes = panel(right, rows[3], width, "Lane flow  (kg/s)",
                  [("Upper plume", run["upper_plume_kg_s"], hot),
                   ("Upper probe", run["upper_probe_kg_s"], purple),
                   ("Lower probe", run["lower_probe_kg_s"], blue)],
                  (-25, 500), linear=20, ticks=[-20, 0, 20, 200])
    mark(lanes, "upper", "upper turn", .90)
    mark(lanes, "reverse", "lower turn", .71, blue)
    flow = panel(right, rows[4], width, "Loop flow  (kg/s)",
                 [("Core", run["core_kg_s"], hot), ("Pump", run["pump_kg_s"], purple),
                  ("Flap", run["flap_kg_s"], green)], (0, 1000), linear=10, ticks=[0, 5, 10, 100, 1000])
    mark(flow, "open", "flap opens", .87, green)
    mark(flow, "share", "10% of core", .65, green)
    bulk = panel(.368, rows[4], .268, "Core + riser  (Pa)",
                 [("Bulk buoyancy", run["buoyancy_Pa"], hot), ("|Inertia|", inertial, blue)],
                 (-18, 1500), linear=15, ticks=[-15, 0, 15, 150, 1500])
    mark(bulk, "bulk", "bulk crossover", .86)
    for ax in (inlet, bulk, flow):
        ax.set_xlabel("Time after trip (s)", fontsize=8, labelpad=1)

    def update(i):
        sec = t[i]
        key = max((k for k in captions if times[k] <= sec), key=lambda k: times[k])
        headline, body = captions[key]
        title.set_text(f"{times[key]:g} s    /    {headline}")
        detail.set_text(body)
        clock.set_text(f"+{sec:.2f} s")
        end = 90 if sec <= 90 else t[-1]
        window.set_text(f"Plot window   0–{end:g} s")
        network_update(i)
        for ax, cursor in axes:
            if ax.get_xlim()[1] != end:
                ax.set_xlim(0, end)
                ax.set_xticks(np.linspace(0, end, 7))
            cursor.set_xdata([sec, sec])
        for line, dot, values in traces:
            line.set_data(t[:i+1], values[:i+1])
            dot.set_data([sec], [values[i]])
        for when, guide, text in labels:
            guide.set_visible(sec >= when)
            text.set_visible(sec >= when)

    update(0)
    return fig, update, times


def _frames(t, times):
    # Show every solver sample around the closely spaced crossovers, then accelerate.
    stops = np.searchsorted(t, list(times.values()))
    frames = np.unique(np.r_[np.flatnonzero(t <= 90), np.flatnonzero(t > 90)[::10], stops])
    return np.repeat(frames, 1 + 22*np.isin(frames, stops))


def write_pump_trip(run, destination: Path) -> None:
    """Produce a seekable H.264 movie, replacing the previous render only on success."""
    if not writers.is_available("ffmpeg"):
        raise RuntimeError("25 MW playback requires FFmpeg with the libx264 encoder.")
    fig, update, times = _trip_figure(run)
    try:
        with TemporaryDirectory(dir=destination.parent) as tmp:
            movie = Path(tmp)/destination.name
            writer = FFMpegWriter(fps=12, codec="libx264", extra_args=[
                "-pix_fmt", "yuv420p", "-crf", "16", "-threads", "4", "-movflags", "+faststart"])
            with writer.saving(fig, movie, dpi=100):
                for i in _frames(run["time_s"], times):
                    update(i)
                    writer.grab_frame()
            movie.replace(destination)
    finally:
        plt.close(fig)
