"""Synchronized station readouts and histories for the one-pump, two-stream calculation."""
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from matplotlib import pyplot as plt
from matplotlib.animation import FFMpegWriter, writers
from matplotlib.patches import ConnectionPatch, Rectangle
import numpy as np


def station_network(diagram, ledger, run, *, experiment):
    """Draw the two-lane circuit and station table shared by the two MP1 movies."""
    n = sum(key.startswith("plume_cell_") for key in run.dtype.names)
    if not n:
        raise ValueError("Station playback requires the native two-stream history.")
    j = round(n * run["takeoff_height_m"][0] / run["chimney_height_m"][0])
    withdrawal = .5*(run[f"plume_cell_{j}_C"] + run[f"probe_cell_{j}_C"])
    pumped, core, flap = (run[k] for k in ("pump_kg_s", "core_kg_s", "flap_kg_s"))
    bleed = pumped+flap-core
    head, junction = run["head_Pa"]/1000, run["return_dp_Pa"]/1000
    speed = 100*np.sqrt(head/head[0])
    lower = [run[f"lower_{lane}_kg_s"] for lane in ("plume", "probe")]
    upper = [run[f"upper_{lane}_kg_s"] for lane in ("plume", "probe")]
    stations = {
        # ID: name, position on network, color, water temperature, signed mass rate.
        "I": ("Core inlet", (3, .8), "#0072b2", run["inlet_C"], core),
        "O": ("Bulk core outlet", (3, 2.45), "#cc6500", run["outlet_C"], core),
        "L": ("Local T0", (4., 3.1), "#8f4794", run["T0_C"], lower[1]),
        "W": ("Side outlet to pump", (3., 5.2), "#137753", withdrawal, pumped),
        "H": ("Primary pump", (7.4, 5.2), "#45358f", None, pumped),
        "R": ("Pumped return", (7.4, .8), "#267f85", run["pumped_return_C"], pumped),
        "P": ("Mixed pool", (.7, 6.7), "#526475", run["pool_C"], None),
        "M": ("Open mouth", (3., 6.7), "#a32e42", run["mouth_in_C"], upper[0]+upper[1]),
    }
    diagram.set(xlim=(-.28, 9.2), ylim=(0, 7.65))
    diagram.set_axis_off()
    ink = "#344b59"

    def pipe(*points, color=ink, **options):
        line, = diagram.plot(*zip(*points), color=color, lw=1.4, solid_capstyle="butt", **options)
        return line

    def arrow(start, end, color=ink):
        diagram.annotate("", end, start, arrowprops=dict(arrowstyle="-|>", color=color, lw=1.5))

    def label(x, y, text, **opts):
        return diagram.text(x, y, text, va="center", size=9, **opts)

    diagram.add_patch(Rectangle((2.6,1.08), .8, 1.05, fc="#fff3e0", ec="#bb905e", lw=1, zorder=0))
    pipe(stations["I"][1], stations["O"][1])
    arrow((3,1.35), (3,1.9))
    label(3, .40, "I  Core inlet", ha="center")
    label(3.34, 2.43, "O  Core outlet")
    probe_labels = {"T0": label(4.18, 3.05, "L  T0")}
    pipe((2,3.1), (2,6.2), (3,6.7), (4,6.2), (4,3.1))
    pipe((.7,6.7), (3,6.7))
    suction = stations["W"][2]
    pipe((2,4.6), stations["W"][1], (4,4.6), color=suction)
    for x in (2, 4):
        diagram.plot(x, 4.6, "o", ms=4, color=suction)
        arrow((x,4.6), (.45*x+.55*3,4.93), suction)
    # Bridge the TC lane without adding a third withdrawal connection at the crossing.
    diagram.plot([3,7.4], [5.2,5.2], color="white", lw=6)
    pipe(stations["W"][1], stations["H"][1], color=suction)
    pipe(stations["H"][1], stations["R"][1], stations["I"][1])
    arrow((5.6,5.2), (6.2,5.2), suction)
    arrow((7.4,3.1), (7.4,2.55))
    arrow((5.6,.8), (4.9,.8))
    pipe((7.4,.8), (8.75,.8), (8.75,7.4), (.7,7.4), (.7,6.7))
    arrow((6.2,7.4), (5.5,7.4))
    passive = "#636971"
    flap_path = pipe(stations["P"][1], (.05,6.7), (.05,.8), stations["I"][1], color=passive)
    diagram.plot(1.05, .8, marker="s", ms=5, mfc="white", mec=passive, zorder=5)
    flap_arrow, = diagram.plot(2.15, .8, ">", ms=6, color=passive)
    flap_label = label(.13, 1.24, "", color=passive)
    label(.74, 6.96, "P  Pool")
    label(2.75, 6.96, "M  Mouth")
    label(4.32, 5.45, "W  Side outlet to pump", color=suction)
    label(7.4, .40, "R  Return", ha="center")
    bypass_label = label(5.2, 7.12, "")
    pump_label = label(7.4, 5.82, "", ha="center")
    core_label = label(3.6, 1.65, "")
    share_label = label(4.32, 4.93, "", color=suction)
    hx_pos = (7.4, 3.67)
    diagram.plot(*hx_pos, marker="s", mfc="white", mec=ink, ms=7)
    hx_label = label(7.15, 3.67, "HX sink", ha="right")
    label(1.85, 4.14, "Plume", ha="right")
    if experiment:
        label(4.68, 3.92, "TC lane")
    else:
        label(4.18, 4.33, "Probe lane")
    for _, pos, color, _, _ in stations.values():
        diagram.plot(*pos, marker="s", ms=3.5, color=color, zorder=5)
    takeoff_z = run["takeoff_height_m"][0]
    tc_positions = {k: (4., 3.1+(4.6-3.1)*z/takeoff_z) for k,z in (("T1",.5),("T2",1.5))}
    for name, pos in tc_positions.items():
        diagram.plot(*pos, "o", ms=5, mfc="white", mec=stations["L"][2], zorder=4)
        probe_labels[name] = diagram.annotate(name, pos, xytext=(6, 0), textcoords="offset points", va="center", size=8)

    # Signed lane arrows have fixed stations; the core and turn feeds change when the lower lane reverses.
    positions = np.array([(2,3.81), (4,3.81), (2,5.85), (4,5.85)])
    directions = diagram.quiver(*positions.T, np.zeros(4), np.ones(4), angles="xy", scale_units="xy",
                                scale=1, pivot="mid", color=ink, width=.0065, minlength=0)
    pipe((3,2.45), (2,3.1))
    feed_line, = diagram.plot([3,4], [2.45,3.1], color=ink, lw=1.6)
    turn_line, = diagram.plot([4,3.6,2.4,2], [3.1,3.35,3.35,3.1], color=ink, lw=1.6)
    turn_arrow = diagram.annotate("", (2.55,3.35), (3.18,3.35),
                                  arrowprops=dict(arrowstyle="-|>", color=ink))

    ledger.set(xlim=(0, 1), ylim=(0, 1))
    ledger.set_axis_off()
    for offset in (0, .51):
        for x, name, align in ((.005,"Model station","left"), (.231,"Water (°C)","right"),
                               (.321,"Flow (kg/s)","right"), (.34,"Interpretation","left")):
            ledger.text(offset+x, .88, name, size=9, weight="bold", ha=align)
        ledger.plot([offset+.005, offset+.485], [.84, .84], color="0.55", lw=.6)
    notes = ("Flap joins here if flowing", "Before chimney mixing", "Lower lane, + upward", "Half from each chimney lane",
             "Head input, not absolute p", "Before bypass split", "Multiple branches",
             "T3 input; net flow, + up" if experiment else "Pool inflow; net flow, + up")
    readouts = []
    for row, ((key, (name, _, _, temp, rate)), note) in enumerate(zip(stations.items(), notes)):
        x0, y = (row//4)*.51, .711-(row%4)*.14
        ledger.text(x0+.005, y, f"{key}   {name}", size=10)
        for x, values in ((.231,temp), (.321,rate)):
            text = ledger.text(x0+x, y, "—", ha="right", size=10)
            if values is not None:
                readouts.append((text, values))
        ledger.text(x0+.34, y, note, size=9)
    pressure_label = ledger.text(.005, .045, "", size=9)
    note = ("Secondary flow is context only; no secondary circuit or absolute pressure is solved." if experiment else
            "Secondary pump running   |   Arrows show direction, not speed.   |   Positive lane flow is upward.")
    ledger.text(.515, .045, note, size=9)

    def update_network(i):
        bypass_label.set_text(f"Bypass to pool: {bleed[i]:.2f} kg/s")
        pump_label.set_text(f"H  Primary pump\nSpeed law: {speed[i]:.1f}%")
        core_label.set_text(f"Heated core\n{run['power_W'][i]/1e6:.2f} MW")
        share_label.set_text(f"{pumped[i]/2:.2f} kg/s " + ("from each lane" if experiment else "per lane"))
        flowing = abs(flap[i]) > 1e-8
        flap_path.set_linestyle("-" if flowing else "--")
        flap_arrow.set_visible(flowing)
        flap_arrow.set_marker(">" if flap[i] >= 0 else "<")
        precision = 4 if not experiment and flowing and abs(flap[i]) < .01 else 2
        rate = f"{flap[i]:+.{precision}f} kg/s" if flowing else "No modeled flow"
        flap_label.set_text("F  Pool return flap\n" + rate)
        pressure_label.set_text(f"H pump rise: {head[i]:+.3f} kPa    |    P − I: {junction[i]:+.3f} kPa"
                                f"    |    Flap: {flap[i]:.{precision}f} kg/s")
        signs = np.sign([v[i] for v in (*lower,*upper)])
        directions.set_UVC(np.zeros(4), .60*signs)
        if not experiment:
            hx_label.set_text(f"HX\n{run['hx_W'][i]/1e6:.2f} MW")
            for name, text in probe_labels.items():
                prefix = "L  " if name == "T0" else ""
                text.set_text(f"{prefix}{name}  {run[name+'_C'][i]:.2f} °C")
            directions.set_color(["#0072b2" if s < 0 else "#bd500c" for s in signs])
            flap_path.set_color("#137753" if flowing else passive)
        feed_line.set_visible(lower[1][i] > 0)
        turn_line.set_visible(lower[1][i] < 0)
        turn_arrow.set_visible(turn_line.get_visible())
        for text, values in readouts:
            text.set_text(f"{values[i]:.2f}")

    return stations, tc_positions, hx_pos, update_network


@plt.rc_context({"font.family": ["Tinos", "Liberation Serif", "DejaVu Serif"],
                 "axes.spines.top": False, "axes.spines.right": False,
                 "axes.linewidth": .7, "legend.frameon": False})
def _station_figure(run, observed, sensor_prediction):
    t = run["time_s"]
    if not np.array_equal(sensor_prediction["time_s"][1:], t):
        raise ValueError("Sensor predictions and station history must share the same post-trip clock.")
    fig = plt.figure(figsize=(16.6, 9.6))
    grid = fig.add_gridspec(2, 3, left=.045, right=.985, bottom=.025, top=.916,
                            width_ratios=(1, 1.1, 1), height_ratios=(3.55, 1),
                            wspace=.22, hspace=.30)
    left_grid = grid[0,0].subgridspec(3, 1, hspace=.44)
    left = [fig.add_subplot(left_grid[i]) for i in range(3)]
    diagram = fig.add_subplot(grid[0,1])
    ledger = fig.add_subplot(grid[1,:])
    right_grid = grid[0,2].subgridspec(3, 1, hspace=.44)
    mouth_ax, flow_ax, inlet_ax = (fig.add_subplot(right_grid[i]) for i in range(3))
    fig.text(.045, .968, "Lines: model     Open symbols: measurements     Dotted leaders: instrument locations, not flow paths",
             fontsize=11, va="top")
    clock = fig.text(.985, .968, "", ha="right", va="top", fontsize=12)
    stations, tc_positions, hx_pos, update_network = station_network(diagram, ledger, run, experiment=True)

    traces, cursors, samples = [], [], []

    def measurement(ax, key, color, marker, name):
        data = observed[key]
        data = data[(data[:,0] >= t[0]) & (data[:,0] <= t[-1])]
        artist, = ax.plot([], [], ls="none", marker=marker, ms=3.1, mfc="none", mec=color,
                          mew=.75, label=name, zorder=3)
        samples.append((artist, data))
        return data[:,1]

    def model_trace(ax, values, name, color):
        line, = ax.plot([], [], lw=1.7, color=color, label=name)
        dot, = ax.plot([], [], "o", ms=3, color=color, clip_on=False)
        traces.append((line, dot, values))

    # Arrowheads end on the schematic; dotted leaders are visually distinct from hydraulic branches.
    def pointer(ax, start, target, color):
        fig.add_artist(ConnectionPatch(start, target, ax.transAxes, diagram.transData,
                                       arrowstyle="-|>", mutation_scale=11, lw=1.15, ls=":",
                                       color=color, alpha=.77, shrinkB=7, zorder=3))

    model_trace(flow_ax, run["primary_m3_h"], "Primary pump prediction", stations["H"][2])
    primary = measurement(flow_ax, "primary_m3_h", stations["H"][2], "o", "Primary record")
    secondary = measurement(flow_ax, "secondary_m3_h", "#626262", "^", "Secondary record only")
    flow_ax.set_ylim(0, 1.12*max(v.max() for v in (run["primary_m3_h"], primary, secondary) if v.size))
    flow_ax.set_title("Loop flow (m³/h)", loc="left", fontsize=10)
    flow_ax.legend(loc="upper right", fontsize=8)
    pointer(flow_ax, (0,.78), stations["H"][1], stations["H"][2])
    pointer(flow_ax, (0,.43), hx_pos, "#626262")

    probe_specs = [
        (left[0], "T2_C", "T2 · 1.5 m above core", tc_positions["T2"], "L"),
        (left[1], "T1_C", "T1 · 0.5 m above core", tc_positions["T1"], "L"),
        (left[2], "T0_C", "L · T0 at core top", stations["L"][1], "L"),
        (mouth_ax, "T3_C", "M · T3 at open mouth  |  measured input only", stations["M"][1], "M"),
        (inlet_ax, "inlet_C", "I · Inlet RTD  |  5 s response in model", stations["I"][1], "I"),
    ]
    temp_extent = []
    for ax, key, title, pos, station in probe_specs:
        color = stations[station][2]
        if key != "T3_C":
            values = sensor_prediction[key][1:]
            model_trace(ax, values, "Sensor prediction", color)
            temp_extent.append(values)
        temp_extent.append(measurement(ax, key, "#262626", "o", "Recorded "+key))
        pointer(ax, (1,.50) if ax in left else (0,.76), pos, color)
        ax.set_title(title, loc="left", fontsize=10, pad=3)
        ax.set_ylabel("°C", fontsize=9)
    probe_axes = [spec[0] for spec in probe_specs]
    for ax in probe_axes:
        ax.set_ylim(np.floor(min(v.min() for v in temp_extent if v.size))-1,
                    np.ceil(max(v.max() for v in temp_extent if v.size))+1)
    for ax in (left[-1], inlet_ax):
        ax.set_xlabel("Time after trip (s)", fontsize=9)
    for ax in [flow_ax, *probe_axes]:
        ax.grid(axis="y", color="0.88", lw=.55)
        ax.tick_params(labelsize=8, length=3)
        cursors.append(ax.axvline(0, color="0.35", lw=.9, ls=":"))
    early = min(240., t[-1])

    def update(i):
        clock.set_text(f"Time after trip: +{t[i]:g} s")
        update_network(i)
        for line, dot, values in traces:
            line.set_data(t[:i+1], values[:i+1])
            dot.set_data([t[i]], [values[i]])
        for artist, data in samples:
            end = np.searchsorted(data[:,0], t[i], side="right")
            artist.set_data(*data[:end].T)
        for cursor in cursors:
            cursor.axes.set_xlim(0, early if t[i] <= early else t[-1])
            cursor.set_xdata([t[i], t[i]])

    update(0)
    return fig, update


def write_station_transient(run, observed, sensor_prediction, gif: Path) -> None:
    """Render one set of synchronized frames and publish a looping GIF and seekable MP4."""
    if not writers.is_available("ffmpeg"):
        raise RuntimeError("Rendering station playback requires FFmpeg with VP9 and H.264 encoders.")
    time = run["time_s"]
    split = min(240., time[-1])
    sample_times = np.r_[np.arange(0, split, 2.), np.arange(split, time[-1], 12.), time[-1]]
    frames = np.unique(np.searchsorted(time, sample_times))
    fig, update = _station_figure(run, observed, sensor_prediction)
    try:
        with TemporaryDirectory(dir=gif.parent) as tmp:
            stage = Path(tmp)
            movie, palette = stage/"frames.webm", stage/"palette.png"
            gif_stage, mp4_stage = stage/gif.name, stage/gif.with_suffix(".mp4").name
            writer = FFMpegWriter(fps=8, codec="libvpx-vp9", extra_args=["-pix_fmt", "yuv420p", "-crf", "32",
                                  "-b:v", "0", "-cpu-used", "4", "-threads", "2"])
            with writer.saving(fig, movie, dpi=100):
                for i in frames:
                    update(i)
                    writer.grab_frame()
            ffmpeg = [FFMpegWriter.bin_path(), "-nostdin", "-v", "error", "-threads", "2", "-i", str(movie)]
            subprocess.run([*ffmpeg, "-map", "0:v:0", "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "18",
                            "-threads", "2", "-movflags", "+faststart", str(mp4_stage), "-map", "0:v:0", "-vf",
                            "palettegen=stats_mode=diff", "-frames:v", "1", "-threads", "1", str(palette)], check=True)
            subprocess.run([*ffmpeg, "-i", str(palette), "-filter_complex_threads", "1", "-lavfi",
                            "paletteuse=dither=bayer:diff_mode=rectangle", "-loop", "0", str(gif_stage)], check=True)
            gif_stage.replace(gif)
            mp4_stage.replace(gif.with_suffix(".mp4"))
    finally:
        plt.close(fig)
