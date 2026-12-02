"""Log-jam haplotype figure: haplotype frequency vs generation, with a cartoon
of the haplotypes above each steady state, and the genetic load underneath.
Reads the per-generation output that SLiM prints when PRINT_COMMON_HAPLOTYPES=T
(see log_jam_sims.sh).

Usage:
  python log_jam_figure.py N      one run: data/log-jam-sims/log-jam-simN.txt
                                  -> figures/log-jam-sims/log-jam-simN.pdf
  python log_jam_figure.py 0 2    several runs stacked, with panel letters
                                  -> figures/log-jam-sims/log-jam-sim0-2.pdf"""

import os
import re
import argparse
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import FancyBboxPatch

plt.rcParams.update({
    "font.size": 12,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
})

DATA_DIR = "data/log-jam-sims"
FIG_DIR = "figures/log-jam-sims"

# True: haplotypes include the drive site (d_rddr and r_rddr are different
#       haplotypes, and the cartoons draw the drive site as well)
# False: frequencies are summed over the drive site, so only the target sites
#        are shown (d_rddr + r_rddr -> rddr)
SHOW_DRIVE_SITE = False

# Target-site states: r = resistance, d = disrupted, w = wild-type. SLiM prints
# disrupted sites as "b"; parse_haplotypes converts them to "d".
# Drive-site states: d = drive, r = resistance, w = wild-type.
# Haplotype colours are assigned in order of first appearance.
PALETTE = ["#0072B2", "#E69F00", "#009E73", "#CC79A7", "#D55E00", "#56B4E9",
           "#882255", "#999933", "#332288", "#44AA99"]
TARGET_BLUE = "#2b8fd1"
RESIST_GREEN = "#4c9a3c"
DISRUPT_RED = "#e8302a"
DRIVE_RED = "#e8302a"
DRIVE_WT_BLACK = "#111111"

# A steady state is a stretch of at least MIN_GENS generations during which
# the set of haplotypes at frequency >= MIN_FREQ doesn't change. It must begin
# with a loss (a haplotype falling below MIN_FREQ) and end with an arrival (a
# new haplotype rising above it); stretches that begin with an arrival and end
# with a loss are transitions between steady states. The first steady state,
# and one that lasts until the end of the run, are exempt.
# A haplotype's line is drawn while it is persistent: from when it appears
# until it drops to 0, if it stays >= MIN_FREQ for MIN_GENS generations in a
# row in between (one that drops to 0 and re-enters is judged again).
MIN_FREQ = 0.05
MIN_GENS = 200

# recombination events drawn between the cartoons in the combined (main)
# figure, per simulation: (parent, parent, recombinant product)
RECOMBINATIONS = {
    0: [("rddd", "dddr", "rddr"),     # blue + pink -> orange
        ("rddr", "drdd", "rrdd"),     # orange + yellow -> light blue
        ("rddr", "rrdd", "rrdr")],    # orange + light blue -> purple
    2: [("rrdd", "ddrr", "rrrr")],    # blue + yellow -> green
}
LINE_GRAY = "#9a9a9a"   # dashed transition lines and recombination lines

# figure layout, in inches. The cartoon boxes get taller with the largest
# number of haplotypes shown in any cartoon, and the figure height follows.
FIG_WIDTH_IN = 12.0
PLOT_HEIGHT_IN = 3.9         # haplotype frequency panel
LOAD_HEIGHT_IN = 1.5         # genetic load panel underneath it
PANEL_GAP_IN = 0.45          # between the frequency and genetic load panels
GAP_IN = 0.2                 # between the cartoon row and the frequency plot
BLOCK_GAP_IN = 0.45          # between runs stacked in one figure
MARGIN_TOP_IN = 0.2
MARGIN_BOTTOM_IN = 0.7       # room for the x-axis label
LOAD_COLOR = "#333333"
BOX_FIRST_ROW_IN = 0.31      # box top -> first haplotype row
BOX_ROW_IN = 0.35            # spacing between haplotype rows
BOX_BOTTOM_IN = 0.31         # last haplotype row -> box bottom
BOX_PAD_IN = 0.18            # box side -> haplotype (left and right)
BOX_SPACE_IN = 0.15          # minimum space between neighbouring boxes
SITE_W_IN = 0.25             # one target site segment
SITE_GAP_IN = 0.045          # between target site segments
TAB_W_IN = 0.115             # coloured tab identifying the haplotype
TAB_OFFSET_IN = 0.23         # tab left edge -> first site
KEY_LINE_IN = 0.27           # line spacing in the site key
# the site key is top-aligned with the cartoon boxes and right-aligned with
# the line-plot legend


def parse_haplotypes(path, show_drive=SHOW_DRIVE_SITE):
    """Return a DataFrame (index = generation, columns = haplotype) of
    haplotype frequencies. Haplotypes are "<drive>_<targets>" (e.g. "d_rddr")
    if show_drive, otherwise just "<targets>" summed over the drive site.
    Only the top NUM_HAPLOTYPES_PRINT haplotypes are printed each generation.
    A haplotype missing from a generation's list is at frequency 0 only if
    the list wasn't full; if it was full, the haplotype may just have ranked
    lower, so its frequency there is unknown and is interpolated from the
    generations around it (a haplotype never exits because of the cutoff)."""
    rows = {}
    n_printed = {}
    gen = None
    hap_re = re.compile(r"^([a-z])_([a-z]+):\s+(\d+)\s+([\d.eE+-]+)")
    with open(path) as fh:
        for line in fh:
            if line.startswith("GEN::"):
                gen = int(line.split()[1])
                rows[gen] = {}
                n_printed[gen] = 0
                continue
            m = hap_re.match(line)
            if m and gen is not None:
                n_printed[gen] += 1
                sites = m.group(2).replace("b", "d")
                key = f"{m.group(1)}_{sites}" if show_drive else sites
                rows[gen][key] = rows[gen].get(key, 0.0) + float(m.group(4))
    df = pd.DataFrame.from_dict(rows, orient="index").sort_index()
    full_range = range(df.index.min(), df.index.max() + 1)
    df = df.reindex(full_range)
    n_printed = pd.Series(n_printed).reindex(full_range).fillna(0)
    full = n_printed >= n_printed.max()    # the list hit the print limit
    # missing from a list that wasn't full: truly 0; from a full list: unknown
    df = df.where(df.notna() | full.values[:, None], 0.0)
    return df.interpolate(limit_area="inside").fillna(0.0)


def parse_genetic_load(path):
    """Genetic load each generation, from SLiM's "GEN:: ..." lines."""
    load = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("GEN::"):
                fields = line.split()
                load[int(fields[1])] = float(
                    fields[fields.index("GENETIC_LOAD:") + 1])
    return pd.Series(load).sort_index()


def target_sites(hap):
    """Target-site part of a haplotype name ("d_rddr" -> "rddr")."""
    return hap.split("_")[-1]


def drive_site(hap):
    """Drive-site state of a haplotype name ("d_rddr" -> "d"), or None."""
    return hap.split("_")[0] if "_" in hap else None


def stretches(mask):
    """(start, stop) index pairs of the runs of True in a boolean array."""
    edges = np.flatnonzero(np.diff(np.r_[0, mask.astype(int), 0]))
    return list(zip(edges[::2], edges[1::2]))


def persistent_episodes(df, min_freq=MIN_FREQ, min_gens=MIN_GENS):
    """Split each haplotype's history into episodes (unbroken stretches of
    frequency > 0; it exits when it drops to 0). An episode is persistent if
    the frequency stays >= `min_freq` for `min_gens` generations in a row
    within it. A haplotype that exits and re-enters is judged afresh.

    Returns (keep, arrivals): keep is a boolean DataFrame like df, True inside
    persistent episodes; arrivals is a list of (gen, haplotype), one per
    persistent episode, at the start of its first stretch >= `min_freq`."""
    gens = df.index.values
    keep = pd.DataFrame(False, index=df.index, columns=df.columns)
    arrivals = []
    for hap in df.columns:
        freq = df[hap].values
        for a, b in stretches(freq > 0):
            high = [(s, e) for s, e in stretches(freq[a:b] >= min_freq)
                    if e - s >= min_gens]
            if high:
                keep.iloc[a:b, keep.columns.get_loc(hap)] = True
                arrivals.append((gens[a + high[0][0]], hap))
    return keep, sorted(arrivals)


def detect_states(df, min_freq=MIN_FREQ, min_gens=MIN_GENS):
    """Find the steady states (see the comment at MIN_FREQ / MIN_GENS).

    Returns (states, colors): states is a list of (first gen, last gen,
    haplotypes at >= min_freq); colors maps each of those haplotypes to its
    colour.
    """
    gens = df.index.values
    above = df.values >= min_freq
    sets = [frozenset(df.columns[row]) for row in above]
    # stretches with an unchanged set lasting min_gens; brief flickers of a
    # haplotype around min_freq in between are ignored (neighbouring stretches
    # with the same set are joined)
    runs = []
    start = 0
    for i in range(1, len(sets) + 1):
        if i == len(sets) or sets[i] != sets[start]:
            if i - start >= min_gens and sets[start]:
                if runs and runs[-1][2] == sets[start]:
                    runs[-1][1] = i - 1
                else:
                    runs.append([start, i - 1, sets[start]])
            start = i
    states = []
    for k, (a, b, cur) in enumerate(runs):
        lost = k == 0 or bool(runs[k - 1][2] - cur)
        arrived = (k == len(runs) - 1 and b == len(gens) - 1) or (
            k + 1 < len(runs) and bool(runs[k + 1][2] - cur))
        if lost and arrived:
            states.append((int(gens[a]), int(gens[b]), sorted(cur)))
    if not states:
        raise RuntimeError("no steady states; try lowering MIN_FREQ or "
                           "MIN_GENS")

    def sort_key(h):
        t = target_sites(h)
        return (t.index("r") if "r" in t else len(t), t, drive_site(h) or "")

    # haplotypes of the first steady state by position of their r, then the
    # others in the order their steady states come
    order = sorted(states[0][2], key=sort_key)
    for _, _, haps in states[1:]:
        order += sorted(set(haps) - set(order))
    colors = {h: PALETTE[i % len(PALETTE)] for i, h in enumerate(order)}
    return states, colors


def transition_gens(df, states):
    """One generation per transition between consecutive steady states, where
    the haplotypes being replaced cross the ones replacing them: for each pair
    (new haplotype, lost haplotype), the first generation between the two
    states at which the new one is at least as frequent (or, if they never
    cross, where they are closest); the transition is the average over pairs."""
    lines = []
    for (_, end, old), (start, _, new) in zip(states[:-1], states[1:]):
        window = df.loc[end:start]
        crossings = []
        for a in set(new) - set(old):
            for l in set(old) - set(new):
                diff = (window[a] - window[l]).values
                i = np.argmax(diff >= 0) if (diff >= 0).any() \
                    else np.argmin(np.abs(diff))
                crossings.append(window.index[i])
        lines.append(int(round(np.mean(crossings))))
    return lines


def draw_site(ax, x0, x1, y, state, lw=3, ms=9):
    """One target site in the style of the model schematic: a blue segment,
    with a green dot (resistance) or red X (disrupted) on top."""
    ax.plot([x0, x1], [y, y], color=TARGET_BLUE, lw=lw, solid_capstyle="butt",
            zorder=2)
    xm = (x0 + x1) / 2
    if state == "r":
        ax.plot(xm, y, "o", color=RESIST_GREEN, ms=ms, zorder=3)
    elif state == "d":
        ax.plot(xm, y, "x", color=DISRUPT_RED, ms=ms, mew=2.5, zorder=3)


def draw_drive_site(ax, x0, x1, y, state, lw=3, ms=9):
    """Drive site in the style of the model schematic: red line for the drive,
    black line for wild-type, black line + green dot for resistance."""
    color = DRIVE_RED if state == "d" else DRIVE_WT_BLACK
    ax.plot([x0, x1], [y, y], color=color, lw=lw, solid_capstyle="butt",
            zorder=2)
    if state == "r":
        ax.plot((x0 + x1) / 2, y, "o", color=RESIST_GREEN, ms=ms, zorder=3)


def haplotype_layout(hap):
    """Segment width, gap and extra gap after the drive site (inches);
    segments are a little narrower when the drive site is drawn."""
    if drive_site(hap) is None:
        return SITE_W_IN, SITE_GAP_IN, 0.0
    return 0.23, SITE_GAP_IN, 0.09


def haplotype_width(hap):
    """Width (inches) of a haplotype's sites, not counting its tab."""
    site_w, gap, drive_gap = haplotype_layout(hap)
    n = len(target_sites(hap)) + (drive_site(hap) is not None)
    return n * site_w + (n - 1) * gap + drive_gap


def box_width_in(haps):
    """Width (inches) of a cartoon box fitting the widest of these haplotypes."""
    return TAB_OFFSET_IN + max(map(haplotype_width, haps)) + 2 * BOX_PAD_IN


def box_height_in(n_rows):
    """Height (inches) of a cartoon box holding n_rows haplotypes."""
    return BOX_FIRST_ROW_IN + (n_rows - 1) * BOX_ROW_IN + BOX_BOTTOM_IN


def draw_haplotype(ax, x, y, hap, color, tab_h=0.16):
    """Coloured identity tab (matches the line plot) + the sites (drive site
    first, if the haplotype has one). The target sites are linked, so they
    sit on one continuous blue line. x and y are in inches."""
    site_w, gap, drive_gap = haplotype_layout(hap)
    ax.add_patch(FancyBboxPatch((x - TAB_OFFSET_IN, y - tab_h / 2), TAB_W_IN,
                                tab_h, boxstyle="round,pad=0,rounding_size=0.035",
                                fc=color, ec="none", zorder=2))
    if drive_site(hap) is not None:
        draw_drive_site(ax, x, x + site_w, y, drive_site(hap))
        x += site_w + gap + drive_gap
    n = len(target_sites(hap))
    ax.plot([x, x + n * site_w + (n - 1) * gap], [y, y], color=TARGET_BLUE,
            lw=3, solid_capstyle="butt", zorder=2)
    for i, s in enumerate(target_sites(hap)):
        x0 = x + i * (site_w + gap)
        draw_site(ax, x0, x0 + site_w, y, s)


def draw_cartoon(ax, haps, colors, width_in, height_in):
    """Axes coordinates are inches from the box's bottom-left corner."""
    ax.set_xlim(0, width_in)
    ax.set_ylim(0, height_in)
    ax.axis("off")
    ax.add_patch(FancyBboxPatch((0.02, 0.02), width_in - 0.04, height_in - 0.04,
                                boxstyle="round,pad=0,rounding_size=0.09",
                                fc="#f7f7f5", ec="#cfcfcf", lw=1.0))
    # haplotypes (with their tabs) centred in the box
    x = (width_in - haplotype_width(haps[0]) + TAB_OFFSET_IN) / 2
    for k, hap in enumerate([h for h in colors if h in haps]):
        y = height_in - BOX_FIRST_ROW_IN - k * BOX_ROW_IN
        draw_haplotype(ax, x, y, hap, colors[hap])




def load_run(n, show_drive=SHOW_DRIVE_SITE):
    """Read one simulation and find its steady states and the transitions
    between them."""
    path = f"{DATA_DIR}/log-jam-sim{n}.txt"
    df = parse_haplotypes(path, show_drive=show_drive)
    states, colors = detect_states(df)
    transitions = transition_gens(df, states)
    keep, _ = persistent_episodes(df)
    for a, b, haps in states:
        print(f"sim{n}: steady state, generations {a}-{b}: {', '.join(haps)}")
    print(f"sim{n}: transitions at generations {transitions}")
    return {"df": df, "shown": df.where(keep),   # NaN when not persistent
            "load": parse_genetic_load(path), "states": states,
            "transitions": transitions, "colors": colors}


def site_key(colors, show_drive):
    """Site key entries: (draw function or None for a header, state, label)."""
    key = []
    if show_drive:
        drive_states = sorted({drive_site(h) for h in colors},
                              key="dwr".index)
        drive_labels = {"d": "drive (d)", "r": "resistance (r)",
                        "w": "wild-type (w)"}
        key += [(None, None, "Drive site")]
        key += [(draw_drive_site, s, drive_labels[s]) for s in drive_states]
    key += [(None, None, "Target site"),
            (draw_site, "r", "resistance (r)"),
            (draw_site, "d", "disrupted (d)")]
    return key


def block_layout(run, key_h_in=0.0):
    """Heights (inches) of one run's block: cartoon row, frequency panel and
    genetic load panel. The gap under the cartoons grows if the site key
    (drawn beside the cartoons) would otherwise hang into the plot legend."""
    box_h = box_height_in(max(len(haps) for _, _, haps in run["states"]))
    gap = max(GAP_IN, key_h_in - box_h + 0.2)
    total = (box_h + gap + PLOT_HEIGHT_IN + PANEL_GAP_IN + LOAD_HEIGHT_IN
             + MARGIN_BOTTOM_IN)
    return {"box_h": box_h, "gap": gap, "total": total}


def place_boxes(centers, width, space, lo, hi):
    """Left edges for boxes of the given width, each centred on its target if
    possible. Overlapping neighbours (closer than `space`) are pushed apart
    equally, just far enough, and boxes are kept within [lo, hi]."""
    x = [c - width / 2 for c in centers]
    for _ in range(1000):
        moved = False
        for i in range(len(x) - 1):
            overlap = x[i] + width + space - x[i + 1]
            if overlap > 1e-9:
                x[i] -= overlap / 2
                x[i + 1] += overlap / 2
                moved = True
        if x[0] < lo:
            x[0], moved = lo, True
        if x[-1] + width > hi:
            x[-1], moved = hi - width, True
        if not moved:
            break
    return x


def draw_block(fig, run, layout, bottom_in, load_ymax, key=None,
               letter_room=False):
    """Draw one run (cartoons, frequency panel, genetic load panel) with its
    bottom edge `bottom_in` inches above the bottom of the figure. Returns
    the two panels' axes and the top of the cartoon row (figure fraction).
    letter_room: keep the cartoons clear of a panel letter at the top left."""
    fig_w, fig_h = fig.get_figwidth(), fig.get_figheight()
    df, states, colors = run["df"], run["states"], run["colors"]
    gens = df.index.values
    left, right = 0.07, 0.9            # figure fractions (width is fixed)
    y = bottom_in + MARGIN_BOTTOM_IN
    lax = fig.add_axes([left, y / fig_h, right - left, LOAD_HEIGHT_IN / fig_h])
    y += LOAD_HEIGHT_IN + PANEL_GAP_IN
    ax = fig.add_axes([left, y / fig_h, right - left, PLOT_HEIGHT_IN / fig_h],
                      sharex=lax)
    y += PLOT_HEIGHT_IN + layout["gap"]
    box_top = (y + layout["box_h"]) / fig_h

    # haplotype frequencies: only haplotypes in a cartoon, while persistent
    for hap, color in colors.items():
        ax.plot(gens, run["shown"][hap].values, color=color, lw=2, label=hap,
                zorder=2, clip_on=False)
    lax.plot(run["load"].index, run["load"].values, color=LOAD_COLOR, lw=1.5,
             zorder=2, clip_on=False)

    # one dashed line per transition between steady states, on both panels
    for g in run["transitions"]:
        for axis in (ax, lax):
            axis.axvline(g, color=LINE_GRAY, ls="--", lw=1, zorder=0)

    lax.set_xlim(0, gens[-1])
    ax.set_ylim(0, 1)
    lax.set_ylim(0, load_ymax)
    lax.set_yticks(np.arange(0, load_ymax + 1e-9, 0.1 if load_ymax <= 0.5
                             else 0.2))
    for axis in (ax, lax):
        axis.yaxis.set_major_formatter("{x:.1f}")
        # same offset in inches for both panels, so the y labels line up
        axis.yaxis.set_label_coords(-0.55 / ((right - left) * fig_w), 0.5)
    ax.tick_params(labelbottom=False)
    lax.set_xlabel("Generation", fontsize=14)
    ax.set_ylabel("Haplotype frequency", fontsize=14)
    lax.set_ylabel("Genetic load", fontsize=14)
    leg = ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0),
                    frameon=False, prop={"family": "monospace", "size": 11},
                    handlelength=1.5)

    fig.canvas.draw()
    inv = fig.transFigure.inverted()
    box_hi = right                     # boxes stay left of this
    if key:
        # site key, drawn with the same marks as the cartoons; top-aligned
        # with the boxes (offset by the box outline inset) and right-aligned
        # with the legend
        key_h_in = len(key) * KEY_LINE_IN
        kax = fig.add_axes([0.905, box_top - 0.02 / fig_h - key_h_in / fig_h,
                            0.1, key_h_in / fig_h])
        kax.set_xlim(0, 1)
        kax.set_ylim(0, len(key))
        kax.axis("off")
        key_texts = []
        for k, (draw, state, label) in enumerate(key):
            ky = len(key) - k - 0.5
            if draw is None:
                key_texts.append(kax.text(0.0, ky, label, fontsize=11,
                                          fontweight="bold", va="center"))
            else:
                draw(kax, 0.0, 0.22, ky, state)
                key_texts.append(kax.text(0.3, ky, label, fontsize=10,
                                          va="center"))
        fig.canvas.draw()
        leg_right = max(inv.transform(t.get_window_extent())[1, 0]
                        for t in leg.get_texts())
        key_right = max(inv.transform(t.get_window_extent())[1, 0]
                        for t in key_texts)
        pos = kax.get_position()
        kax.set_position([pos.x0 + leg_right - key_right, pos.y0, pos.width,
                          pos.height])
        box_hi = min(right, pos.x0 + leg_right - key_right
                     - BOX_SPACE_IN / fig_w)

    # cartoon boxes, each centred over its steady state (between transition
    # lines, or a line and the end of the plot) and shifted only as far as
    # needed to clear its neighbours. They may extend left of the plot as far
    # as the y-axis label (leaving room for a panel letter there), but not
    # past the right end of the plot or into the site key. Each box hangs
    # from a shared top edge.
    box_lo = inv.transform(ax.yaxis.label.get_window_extent())[0, 0]
    if letter_room:
        box_lo += 0.3 / fig_w
    box_w_in = box_width_in([h for _, _, haps in states for h in haps])
    to_fig = lambda g: left + (right - left) * g / gens[-1]
    bounds = [gens[0]] + run["transitions"] + [gens[-1]]
    centers = [to_fig((a + b) / 2) for a, b in zip(bounds[:-1], bounds[1:])]
    xs = place_boxes(centers, box_w_in / fig_w, BOX_SPACE_IN / fig_w,
                     box_lo, box_hi)
    rows = []      # per box: haplotype -> (box left, box right, row y), fig
    for x, (_, _, haps) in zip(xs, states):
        h_in = box_height_in(len(haps))
        cax = fig.add_axes([x, box_top - h_in / fig_h, box_w_in / fig_w,
                            h_in / fig_h])
        draw_cartoon(cax, haps, colors, box_w_in, h_in)
        order = [h for h in colors if h in haps]       # as draw_cartoon
        rows.append({h: (x, x + box_w_in / fig_w,
                         box_top - (BOX_FIRST_ROW_IN + k * BOX_ROW_IN) / fig_h)
                     for k, h in enumerate(order)})
    return ax, lax, box_top, rows


def draw_recombinations(fig, run, rows, recombinations):
    """Connect recombining haplotypes in the cartoons with thin solid lines,
    the colour and width of the dashed transition lines: for each (parent,
    parent, product), a line from each parent's row on the right edge of the
    box before the product first appears, both meeting at the product's row
    on the left edge of its box."""
    from matplotlib.lines import Line2D
    for p1, p2, child in recombinations:
        j = next(i for i, r in enumerate(rows) if child in r)
        if j == 0 or p1 not in rows[j - 1] or p2 not in rows[j - 1]:
            raise ValueError(f"{p1} and {p2} are not both in the cartoon "
                             f"before {child} first appears")
        child_x, _, child_y = rows[j][child]
        for p in (p1, p2):
            _, px, py = rows[j - 1][p]
            fig.add_artist(Line2D([px, child_x], [py, child_y],
                                  transform=fig.transFigure, color=LINE_GRAY,
                                  lw=1, solid_capstyle="round"))


def add_panel_labels(fig, ax, lax, box_top, letters, dy_in=0.08):
    """Bold panel letters in the style of figure_making_RG.py, left-aligned
    with the y-axis labels: the first at the top of the cartoon row, the
    second just above the genetic load panel."""
    fig.canvas.draw()
    inv = fig.transFigure.inverted()
    x = inv.transform(ax.yaxis.label.get_window_extent())[0, 0]
    fig.text(x, box_top, letters[0], fontsize=18, fontweight="bold",
             va="top", ha="left")
    fig.text(x, lax.get_position().y1 + dy_in / fig.get_figheight(),
             letters[1], fontsize=18, fontweight="bold", va="bottom",
             ha="left")


def make_figure(run_numbers, show_drive=SHOW_DRIVE_SITE):
    """One run: its figure. Several runs: stacked top to bottom in one figure,
    with panel letters (A, B for the first run's frequencies and genetic load,
    C, D for the second, ...). The site key is drawn beside the top run."""
    runs = [load_run(n, show_drive) for n in run_numbers]
    key = site_key({h for r in runs for h in r["colors"]}, show_drive)
    key_h_in = len(key) * KEY_LINE_IN
    layouts = [block_layout(r, key_h_in if i == 0 else 0.0)
               for i, r in enumerate(runs)]
    # genetic load axis: 0-0.5 if no run goes above 0.5, otherwise 0-1
    load_ymax = 0.5 if max(r["load"].max() for r in runs) <= 0.5 else 1.0
    fig_h = (MARGIN_TOP_IN + sum(l["total"] for l in layouts)
             + BLOCK_GAP_IN * (len(runs) - 1))
    fig = plt.figure(figsize=(FIG_WIDTH_IN, fig_h))
    bottom = 0.0
    letters = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
    for i in range(len(runs) - 1, -1, -1):     # bottom block first
        ax, lax, box_top, rows = draw_block(
            fig, runs[i], layouts[i], bottom, load_ymax,
            key=key if i == 0 else None, letter_room=len(runs) > 1)
        if len(runs) > 1:
            add_panel_labels(fig, ax, lax, box_top, letters[2 * i:2 * i + 2])
            draw_recombinations(fig, runs[i], rows,
                                RECOMBINATIONS.get(run_numbers[i], []))
        bottom += layouts[i]["total"] + BLOCK_GAP_IN

    name = "-".join(str(n) for n in run_numbers)
    save_path = f"{FIG_DIR}/log-jam-sim{name}.pdf"
    os.makedirs(FIG_DIR, exist_ok=True)
    fig.savefig(save_path, bbox_inches="tight", pad_inches=0.15)
    plt.close(fig)
    print(f"saved {save_path}")


if __name__ == "__main__":
    os.chdir(os.path.dirname(os.path.abspath(__file__)))
    parser = argparse.ArgumentParser(description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("runs", type=int, nargs="+",
                        help="simulation number(s), N in log-jam-simN.txt")
    make_figure(parser.parse_args().runs)
