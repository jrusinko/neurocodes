"""Figures for place-cell analyses (matplotlib; ``pip install neurocodes[viz]``).

Colours follow a fixed, colour-blind-checked categorical order and a single
blue ramp for magnitudes; text stays in neutral inks.
"""

from __future__ import annotations

import numpy as np

BLUE, ORANGE, AQUA, YELLOW = "#257de0", "#f47230", "#00b894", "#f2a600"
INK, INK_2, GRID, OVERLAP = "#191919", "#666666", "#e6e6e6", "#d9d9d9"


def _plt():
    import matplotlib

    matplotlib.use("Agg", force=False)
    import matplotlib.pyplot as plt

    plt.rcParams.update(
        {
            "axes.edgecolor": INK_2,
            "axes.labelcolor": INK,
            "xtick.color": INK_2,
            "ytick.color": INK_2,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "font.size": 9,
        }
    )
    return plt


def _order(result):
    """Cells sorted by the position of their rate-map peak."""
    peaks = [np.nanargmax(np.nan_to_num(r.ravel())) for r in result.maps.rates]
    return np.argsort(peaks, kind="stable")


def plot_fields_1d(result, ax=None, title="Place fields: the receptive-field cover of the track"):
    """Rate maps (blue ramp) with each cell's place field drawn as a bar beneath its row.

    On a line, the fields themselves are the realization of the code, so this
    is the 1-D version of the Venn diagram.
    """
    plt = _plt()
    if ax is None:
        _, ax = plt.subplots(figsize=(7, 0.35 * len(result.labels) + 1.2))
    order = _order(result)
    edges = result.maps.edges[0]
    rates = np.nan_to_num(result.maps.rates[order])
    norm = rates / np.maximum(rates.max(axis=1, keepdims=True), 1e-9)
    ax.imshow(
        norm,
        aspect="auto",
        cmap="Blues",
        extent=[edges[0], edges[-1], len(order) - 0.5, -0.5],
        interpolation="nearest",
        vmin=0,
        vmax=1,
    )
    width = np.diff(edges)
    for row, j in enumerate(order):
        f = result.fields[j]
        for b in np.flatnonzero(f):
            ax.add_patch(plt.Rectangle((edges[b], row + 0.28), width[b], 0.16, color=ORANGE, lw=0))
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([str(result.labels[j]) for j in order])
    ax.set_xlabel("position on track (m)")
    ax.set_ylabel("unit (sorted by peak)")
    ax.set_title(title, loc="left", color=INK)
    handles = [
        plt.Rectangle((0, 0), 1, 1, color=BLUE, label="rate (normalised per cell)"),
        plt.Rectangle((0, 0), 1, 1, color=ORANGE, label="place field"),
    ]
    ax.legend(handles=handles, loc="upper center", fontsize=8, frameon=False, bbox_to_anchor=(0.5, -0.12), ncol=2)
    return ax


def plot_pairwise_relations(result, ax=None, title="Disjoint fields (U_i ∩ U_j = ∅): measured vs inferred"):
    """Grid over cell pairs: which Type-1 relations hold for the fields, and which were inferred from spikes."""
    plt = _plt()
    from matplotlib.colors import ListedColormap

    if ax is None:
        _, ax = plt.subplots(figsize=(5.2, 4.6))
    order = _order(result)
    n = len(order)
    truth = {tuple(sorted(p.sigma)) for p in result.cf_truth if p.relation_type == 1 and p.degree == 2}
    inferred = {tuple(sorted(r.pm.sigma)) for r in result.relations if r.pm.relation_type == 1 and r.pm.degree == 2}
    grid = np.zeros((n, n))  # 0 fields overlap, 1 both, 2 missed, 3 spurious
    for i in range(n):
        for j in range(n):
            if i == j:
                grid[i, j] = np.nan
                continue
            key = tuple(sorted((order[i], order[j])))
            t, s = key in truth, key in inferred
            grid[i, j] = 1 if (t and s) else 2 if t else 3 if s else 0
    cmap = ListedColormap([OVERLAP, BLUE, YELLOW, ORANGE])
    cmap.set_bad("white")
    ax.imshow(np.ma.masked_invalid(grid), cmap=cmap, vmin=-0.5, vmax=3.5)
    ticks = [str(result.labels[j]) for j in order]
    ax.set_xticks(range(n))
    ax.set_xticklabels(ticks, rotation=90, fontsize=7)
    ax.set_yticks(range(n))
    ax.set_yticklabels(ticks, fontsize=7)
    ax.set_xticks(np.arange(-0.5, n), minor=True)
    ax.set_yticks(np.arange(-0.5, n), minor=True)
    ax.grid(which="minor", color="white", lw=2)
    ax.tick_params(which="minor", length=0)
    ax.spines[:].set_visible(False)
    labels = ["fields overlap, none inferred", "disjoint: recovered", "disjoint: missed", "inferred, fields overlap"]
    colors = [OVERLAP, BLUE, YELLOW, ORANGE]
    handles = [plt.Rectangle((0, 0), 1, 1, color=c, label=lab) for c, lab in zip(colors, labels)]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.02, 1), frameon=False, fontsize=8)
    ax.set_title(title, loc="left", color=INK)
    return ax


def plot_null(result, ax=None, title="Recovered relations vs shuffled spikes"):
    """Recall of the true relations: observed value against the circular-shift null."""
    plt = _plt()
    if not result.null:
        raise ValueError("run neurocodes.pipeline.shuffle_test first")
    if ax is None:
        _, ax = plt.subplots(figsize=(5, 2.6))
    null = result.null["recall"]
    ax.hist(null, bins=np.linspace(0, 1, 41), color=OVERLAP, edgecolor="white", linewidth=1, label="shuffled spikes")
    obs = result.comparison.recall
    ax.axvline(obs, color=BLUE, lw=2, label=f"observed ({obs:.2f})")
    ax.set_xlim(0, 1)
    ax.set_xlabel("fraction of true relations recovered")
    ax.set_ylabel("shuffles")
    ax.set_title(title + f"  (p ≤ {result.null['p_recall']:.3f})", loc="left", color=INK)
    ax.legend(frameon=False, fontsize=8)
    return ax


def plot_fields_2d(result, ax=None, title="Place fields in the arena"):
    """Outline of each 2-D place field, one colour per cell in fixed order (first 8), labelled."""
    plt = _plt()
    if ax is None:
        _, ax = plt.subplots(figsize=(4.8, 4.8))
    colors = [BLUE, ORANGE, AQUA, YELLOW, "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
    ex, ey = result.maps.edges
    cx, cy = (ex[:-1] + ex[1:]) / 2, (ey[:-1] + ey[1:]) / 2
    for k, f in enumerate(result.fields):
        c = colors[k % len(colors)] if k < len(colors) else INK_2
        ax.contour(cx, cy, f.T.astype(float), levels=[0.5], colors=[c], linewidths=2)
        if f.any():
            ii, jj = np.nonzero(f)
            ax.text(
                cx[int(ii.mean())],
                cy[int(jj.mean())],
                str(result.labels[k]),
                color=INK,
                ha="center",
                va="center",
                fontsize=8,
            )
    ax.set_aspect("equal")
    ax.set_xlabel("x (m)")
    ax.set_ylabel("y (m)")
    ax.set_title(title, loc="left", color=INK)
    return ax


# --- topology of the track map (neurocodes.topology) -------------------------


def _pos_cmap():
    """Single-hue blue ramp for position along the track (light end kept visible on white)."""
    from matplotlib.colors import LinearSegmentedColormap

    return LinearSegmentedColormap.from_list("track", ["#b9d6f5", BLUE, "#0b3a75"])


def plot_field_overlaps(tt, ax=None, ax_profile=None, title="Field overlaps along the track"):
    """Each cell's place field as a bar (sorted by peak, shaded by peak position); below, cover and dropout.

    Lower panel: how many fields cover each point (grey bars) and, for the cells
    covering it, the share of in-field time bins in which a cell is silent
    (dropout per bin, blue) and the share of passes through its field with no
    activity at all (dropout per pass, orange).  Both dropout curves are on a 0-1
    scale, so they share the axis with a rescaled cover count; the cover count
    is labelled on the bars' own tick labels.
    """
    plt = _plt()
    if ax is None:
        fig, (ax, ax_profile) = plt.subplots(2, 1, figsize=(6, 6), height_ratios=[3, 1.4], sharex=True)
    cmap = _pos_cmap()
    e = tt.edges
    order = np.argsort(tt.peaks, kind="stable")
    lo, hi = e[0], e[-1]
    for row, j in enumerate(order):
        f = tt.fields[j]
        col = cmap((tt.peaks[j] - lo) / (hi - lo))
        for b in np.flatnonzero(f):
            ax.add_patch(plt.Rectangle((e[b], row - 0.35), e[b + 1] - e[b], 0.7, color=col, lw=0))
    ax.set_xlim(lo, hi)
    ax.set_ylim(len(order) - 0.5, -0.5)
    ax.set_ylabel("cell (sorted by field peak)")
    ax.set_yticks([])
    ax.set_title(title, loc="left", color=INK)
    if ax_profile is not None:
        pr = tt.profile
        w = (e[1] - e[0]) * 0.9
        ax_profile.bar(pr.centers, pr.cover, width=w, color=OVERLAP, label="fields covering the point")
        ax2 = ax_profile.twinx()  # same x; dropout share on its own 0-1 scale, labelled
        ax2.plot(pr.centers, pr.bin_dropout, color=BLUE, lw=2, label="silent in-field time bins")
        ax2.plot(pr.centers, pr.pass_dropout, color=ORANGE, lw=2, label="silent whole passes")
        ax2.set_ylim(0, 1)
        ax2.set_ylabel("dropout share", color=INK_2)
        ax2.spines["right"].set_visible(True)
        ax_profile.set_ylabel("fields", color=INK_2)
        ax_profile.set_xlabel("position on track (m)")
        h1, l1 = ax_profile.get_legend_handles_labels()
        h2, l2 = ax2.get_legend_handles_labels()
        ax_profile.legend(
            h1 + h2, l1 + l2, frameon=False, fontsize=7, loc="upper center", ncol=3, bbox_to_anchor=(0.5, -0.45)
        )
    return ax


def plot_nerve_arcs(tt, ax=None, title="Co-firing beyond chance, drawn over the track"):
    """Arc diagram: cells at their field peaks; an arc for each pair whose co-firing beats the shuffle null.

    Blue arcs join cells whose measured fields overlap (a true edge of the
    field nerve); orange arcs join cells whose fields do not overlap.  Spikes
    alone decide which arcs exist; position only places the cells and grades
    the arcs.
    """
    plt = _plt()
    from matplotlib.patches import Arc

    from .topology import overlap_matrix

    if ax is None:
        _, ax = plt.subplots(figsize=(6, 2.6))
    over = overlap_matrix(tt.fields)
    L = tt.lift
    n = len(L)
    ymax = 0.1
    for i in range(n):
        for j in range(i + 1, n):
            if L[i, j] <= tt.threshold:
                continue
            a, b = sorted((tt.peaks[i], tt.peaks[j]))
            wdt = max(b - a, 1e-3)
            col = BLUE if over[i, j] else ORANGE
            ax.add_patch(Arc(((a + b) / 2, 0), wdt, wdt, theta1=0, theta2=180, color=col, lw=1.2, alpha=0.8))
            ymax = max(ymax, wdt / 2)
    ax.scatter(tt.peaks, np.zeros(n), s=24, color=INK, zorder=3, edgecolor="white", linewidth=1)
    ax.set_xlim(tt.edges[0], tt.edges[-1])
    ax.set_ylim(-0.03, ymax * 1.1)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("field peak on track (m)")
    handles = [
        plt.Line2D([], [], color=BLUE, lw=2, label="fields overlap"),
        plt.Line2D([], [], color=ORANGE, lw=2, label="fields disjoint"),
    ]
    ax.legend(handles=handles, frameon=False, fontsize=7, loc="upper right")
    s = tt.stats
    ax.set_title(
        f"{title}\n{s['edges_beyond_chance']} edges, {s['edge_precision']:.0%} between overlapping fields",
        loc="left",
        color=INK,
    )
    return ax


def plot_nerve_layout(tt, ax=None, title="The co-firing nerve, laid out from spikes alone"):
    """Laplacian-eigenmap layout of the cells; edges beyond chance in grey; cells shaded by their true field peak."""
    plt = _plt()
    if ax is None:
        _, ax = plt.subplots(figsize=(4.6, 4.2))
    Y = tt.layout.coords
    L = tt.lift
    n = len(L)
    for i in range(n):
        for j in range(i + 1, n):
            if L[i, j] > tt.threshold and not (np.isnan(Y[i]).any() or np.isnan(Y[j]).any()):
                ax.plot(Y[[i, j], 0], Y[[i, j], 1], color=GRID, lw=1, zorder=1)
    sc = ax.scatter(
        Y[:, 0],
        Y[:, 1],
        c=tt.peaks,
        cmap=_pos_cmap(),
        vmin=tt.edges[0],
        vmax=tt.edges[-1],
        s=46,
        edgecolor="white",
        linewidth=1.5,
        zorder=2,
    )
    cb = plt.colorbar(sc, ax=ax, fraction=0.046, pad=0.02)
    cb.set_label("true field peak (m)", color=INK_2)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlabel("layout coordinate 1")
    ax.set_ylabel("layout coordinate 2")
    s = tt.stats
    ax.set_title(
        f"{title}\norder vs track: |ρ| = {s['layout_rho']:.2f} (shuffled {s['layout_rho_null_mean']:.2f})",
        loc="left",
        color=INK,
    )
    return ax


def plot_barcodes(tt, ax_spike=None, ax_field=None, max_bars: int = 25):
    """Barcodes of the co-firing nerve (spikes) and of the field nerve (rate maps), H0 and H1.

    Spikes: the filtration adds pairs from strongest co-firing (log-lift) down to
    independence (0); the dashed line is the shuffle threshold and the grey band
    the 95th percentile of the longest H1 bar in shuffled data.  Fields: the
    filtration lowers the field threshold θ from 1 (W3's Type-1 filtration).
    Longest bars first; at most ``max_bars`` per dimension.
    """
    plt = _plt()
    if ax_spike is None:
        _, (ax_spike, ax_field) = plt.subplots(1, 2, figsize=(9, 3.6))

    def draw(ax, bars, lo, xlabel, title):
        row = 0
        ticks, names = [], []
        for dim, col in ((0, INK_2), (1, BLUE)):
            bs = sorted([b for b in bars if b.dim == dim], key=lambda b: -(b.birth - (lo if b.essential else b.death)))
            bs = bs[:max_bars]
            start = row
            for b in bs:
                d = lo if b.essential else b.death
                ax.plot([d, b.birth], [row, row], color=col, lw=2.5, solid_capstyle="round")
                if b.essential:
                    ax.plot([d], [row], marker="<", color=col, ms=5)
                row += 1
            if bs:
                ticks.append((start + row - 1) / 2)
                names.append(f"H{dim}\n({len([b for b in bars if b.dim == dim])})")
            row += 1.5
        ax.set_yticks(ticks)
        ax.set_yticklabels(names)
        ax.invert_yaxis()
        ax.invert_xaxis()  # filtration runs left to right as the threshold falls
        ax.set_xlabel(xlabel)
        ax.set_title(title, loc="left", color=INK)
        return ax

    top = max([b.birth for b in tt.spike_bars if not (b.dim == 0 and b.essential)] + [1.0])
    vis = [b if b.birth < top + 0.5 else type(b)(b.dim, top + 0.2, b.death, b.essential) for b in tt.spike_bars]
    lo = getattr(tt, "floor", 0.0)
    draw(ax_spike, vis, lo, "co-firing log-lift (falls →)", "Spikes: co-firing nerve")
    if lo < 0:
        ax_spike.axvline(0.0, color=INK_2, ls=":", lw=1, label="independence (log-lift 0)")
    ax_spike.axvline(tt.threshold, color=ORANGE, ls="--", lw=1.2, label="shuffle threshold (99%)")
    nb = tt.stats["h1_longest_null_95"]
    ax_spike.legend(frameon=False, fontsize=7, loc="lower left")
    ax_spike.set_title(
        f"Spikes: co-firing nerve\nlongest H1 bar {tt.stats['h1_longest']:.2f} (shuffled, 95%: {nb:.2f})",
        loc="left",
        color=INK,
    )
    if ax_field is not None:
        title = "Rate maps: field nerve\n(measured from position)"
        draw(ax_field, tt.field_bars, 0.05, "field threshold θ (falls →)", title)
    return ax_spike, ax_field


def plot_manifold(tt, ax=None, color_by=None, title="Population activity: the map as a point cloud"):
    """Isomap of the time bins' population vectors (spikes only), each point shaded by the true position."""
    plt = _plt()
    if ax is None:
        _, ax = plt.subplots(figsize=(4.6, 4.2))
    Y = tt.manifold.coords
    c = tt.positions[tt.manifold_index] if color_by is None else color_by
    sc = ax.scatter(Y[:, 0], Y[:, 1], c=c, cmap=_pos_cmap(), s=6, linewidth=0)
    cb = plt.colorbar(sc, ax=ax, fraction=0.046, pad=0.02)
    cb.set_label("true position (m)", color=INK_2)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlabel("Isomap 1")
    ax.set_ylabel("Isomap 2")
    ax.set_title(title, loc="left", color=INK)
    return ax


def plot_reconstruction(tt, ax=None, title="Reconstructed track vs true track", reference=None):
    """Position read off the population manifold (arc length along it, put on the track's scale) against the truth."""
    plt = _plt()
    if ax is None:
        _, ax = plt.subplots(figsize=(4.4, 4.2))
    true = tt.positions[tt.manifold_index] if reference is None else reference
    rec = tt.manifold_track
    ok = ~(np.isnan(true) | np.isnan(rec))
    lo, hi = np.nanmin(true), np.nanmax(true)
    ax.hist2d(true[ok], rec[ok], bins=32, range=[[lo, hi], [lo, hi]], cmap="Blues", cmin=1)
    ax.plot([lo, hi], [lo, hi], color=ORANGE, lw=1.2, ls="--", label="perfect reconstruction")
    ax.set_aspect("equal")
    ax.set_xlabel("true position (m)")
    ax.set_ylabel("reconstructed from spikes (m)")
    err = np.nanmedian(np.abs(rec[ok] - true[ok]))
    from .interval import rank_correlation

    ax.set_title(
        f"{title}\n|ρ| = {abs(rank_correlation(rec, true)):.2f}, median error {100 * err:.0f} cm", loc="left", color=INK
    )
    ax.legend(frameon=False, fontsize=7, loc="upper left")
    return ax


def plot_lap_traces(tt, ax=None, n_laps: int = 4, title="Reconstructed position on single laps"):
    """True position (grey) and the position read off the population manifold (blue dots) on a few laps."""
    plt = _plt()
    if ax is None:
        _, ax = plt.subplots(figsize=(4.6, 3.2))
    seg = tt.segments
    idx = tt.manifold_index
    laps = [lap for lap in np.unique(seg[idx])][:: max(1, len(np.unique(seg[idx])) // n_laps)][:n_laps]
    t0 = 0.0
    for lap in laps:
        bins = np.flatnonzero(seg == lap)
        tb = (bins - bins[0]) * 0.05 + t0  # 50 ms bins
        ax.plot(tb, tt.positions[bins], color=INK_2, lw=1.5)
        m = seg[idx] == lap
        ax.scatter((idx[m] - bins[0]) * 0.05 + t0, tt.manifold_track[m], s=9, color=BLUE, zorder=3, linewidth=0)
        t0 = tb[-1] + 1.0
    ax.set_xlabel("time within the laps shown (s)")
    ax.set_ylabel("position (m)")
    handles = [
        plt.Line2D([], [], color=INK_2, lw=1.5, label="true"),
        plt.Line2D([], [], color=BLUE, marker="o", ls="", ms=4, label="from spikes"),
    ]
    ax.legend(handles=handles, frameon=False, fontsize=7, loc="upper right")
    ax.set_title(title, loc="left", color=INK)
    return ax


def plot_track_topology(tt, suptitle=None):
    """Eight-panel figure of the map a population builds of a 1-D track.

    Top row: (a) measured fields with cover and dropout, (b) arc diagram of
    co-firing beyond chance, (c) layout of the co-firing nerve, (d) population
    manifold.  Bottom row: (e) barcode of the co-firing nerve, (f) barcode of
    the field nerve, (g) reconstructed vs true position, (h) single laps.
    """
    plt = _plt()
    fig = plt.figure(figsize=(20, 10))
    gs = fig.add_gridspec(2, 4, hspace=0.45, wspace=0.32)
    sub = gs[0, 0].subgridspec(2, 1, height_ratios=[2.2, 1], hspace=0.08)
    ax_f = fig.add_subplot(sub[0])
    ax_p = fig.add_subplot(sub[1], sharex=ax_f)
    plot_field_overlaps(tt, ax_f, ax_p, title="(a) Measured fields; cover and dropout")
    plt.setp(ax_f.get_xticklabels(), visible=False)
    plot_nerve_arcs(tt, fig.add_subplot(gs[0, 1]), title="(b) Co-firing beyond chance")
    plot_nerve_layout(tt, fig.add_subplot(gs[0, 2]), title="(c) Nerve layout")
    plot_manifold(tt, fig.add_subplot(gs[0, 3]), title="(d) Population manifold")
    ax_s, ax_r = fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])
    plot_barcodes(tt, ax_s, ax_r)
    ax_s.set_title("(e) " + ax_s.get_title(loc="left"), loc="left")
    ax_r.set_title("(f) " + ax_r.get_title(loc="left"), loc="left")
    plot_reconstruction(tt, fig.add_subplot(gs[1, 2]), title="(g) Reconstructed vs true track")
    plot_lap_traces(tt, fig.add_subplot(gs[1, 3]), title="(h) Single laps")
    if suptitle:
        fig.suptitle(suptitle, x=0.01, ha="left", color=INK, fontsize=13)
    return fig


# ------------------------------------------------------------------ overlap pictures (neurocodes.overlap)

# fixed categorical order (colour-blind checked); neurons 9-12 reuse the hues with dashed outlines and hatching
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]


def _series_style(i: int) -> dict:
    return {"color": SERIES[i % len(SERIES)], "dashed": i >= len(SERIES)}


def _word_label(R, w) -> str:
    from .overlap import word_string

    return word_string(w, R.n)


def _place_callouts(points: dict, centre: np.ndarray, radius: float) -> dict:
    """Spread labels for small regions on a circle around the drawing, in the order of their angles."""
    if not points:
        return {}
    ang = {w: float(np.arctan2(*(p - centre)[::-1])) for w, p in points.items()}
    order = sorted(points, key=lambda w: ang[w])
    k = len(order)
    gap = 2 * np.pi / max(k, 1)
    out, prev = {}, None
    for w in order:
        a = ang[w] if prev is None else max(ang[w], prev + min(gap, 0.32))
        prev = a
        out[w] = centre + radius * np.array([np.cos(a), np.sin(a)])
    return out


def plot_realization(R, ax=None, title=None, label_words: bool = True, legend: bool = True, callout: float = 0.02):
    """Draw a :class:`neurocodes.overlap.Realization`: each neuron's convex set in its own colour, each region
    labelled with its codeword (0/1 string, neuron 0 first), as in Figure 14 of Boucher's 2022 thesis.

    1-D: one interval per row, with the line they cover and its regions below.  2-D: filled polygons; regions
    smaller than ``callout`` of the drawing area are labelled outside with a leader line.  3-D: translucent
    polytopes with a label at a point of each region.  The status (realized / impossible / not found) and any
    missing or extra words are written under the picture, so a picture that is not a realization says so.
    """
    plt = _plt()
    from .overlap import word_string

    if ax is None:
        if R.dim == 3:
            fig = plt.figure(figsize=(7.2, 6.2))
            ax = fig.add_subplot(111, projection="3d")
        else:
            fig, ax = plt.subplots(figsize=(7.2, 5.6 if R.dim == 2 else 3.6))
    used = [i for i, s in enumerate(R.sets) if s is not None]
    names = [str(x) for x in R.labels]
    handles = []
    if R.dim == 1:
        lo, hi = float(R.box[0, 0]), float(R.box[1, 0])
        for row, i in enumerate(used):
            st = _series_style(i)
            a, b = R.sets[i].vertices[:, 0]
            y = len(used) - row
            ax.plot([a, b], [y, y], color=st["color"], lw=6, solid_capstyle="butt", ls="-",
                    alpha=0.55 if st["dashed"] else 1.0)
            ax.text(lo, y, f"neuron {names[i]}  ", ha="right", va="center", color=INK, fontsize=8)
        ax.axhline(0, color=INK_2, lw=1)
        if label_words:
            for w, p in R.label_points.items():
                ax.text(float(p[0]), -0.45, word_string(w, R.n), ha="center", va="top", rotation=90, fontsize=7,
                        color=INK)
        ax.set_xlim(lo, hi)
        ax.set_ylim(-2.2, len(used) + 0.8)
        ax.set_yticks([])
        ax.spines["left"].set_visible(False)
        ax.set_xlabel("position on the line (regions labelled with their codeword)")
        legend = False
    elif R.dim == 2:
        from matplotlib.patches import Patch, Polygon

        for i in used:
            st = _series_style(i)
            V = R.sets[i].vertices
            ax.add_patch(Polygon(V, closed=True, facecolor=st["color"], alpha=0.16, edgecolor="none"))
            ax.add_patch(Polygon(V, closed=True, fill=False, edgecolor=st["color"], lw=2,
                                 ls="--" if st["dashed"] else "-", hatch="//" if st["dashed"] else None))
            handles.append(Patch(facecolor=st["color"] + "33", edgecolor=st["color"], lw=2,
                                 ls="--" if st["dashed"] else "-", label=f"neuron {names[i]}"))
        lo, hi = R.box
        span = float((hi - lo).max())
        if label_words:
            total = float(np.prod(hi - lo))
            small = {w: np.asarray(p) for w, p in R.label_points.items() if w and R.sizes.get(w, 0) < callout * total}
            centre = (lo + hi) / 2
            spots = _place_callouts(small, centre, 0.62 * span)
            for w, p in R.label_points.items():
                txt = word_string(w, R.n)
                if w in spots:
                    ax.annotate(txt, xy=p, xytext=spots[w], fontsize=7, color=INK, ha="center", va="center",
                                arrowprops={"arrowstyle": "-", "color": INK_2, "lw": 0.7})
                elif w:
                    ax.text(p[0], p[1], txt, fontsize=7, color=INK, ha="center", va="center")
            ax.text(lo[0] - 0.15 * span, hi[1] + 0.15 * span, word_string(frozenset(), R.n) + " (outside every set)",
                    fontsize=7, color=INK_2, ha="left", va="top")
        pad = 0.2 * span
        ax.set_xlim(lo[0] - pad, hi[0] + pad)
        ax.set_ylim(lo[1] - pad, hi[1] + pad)
        ax.set_aspect("equal")
        ax.axis("off")
    else:
        from matplotlib.patches import Patch
        from mpl_toolkits.mplot3d.art3d import Poly3DCollection

        for i in used:
            st = _series_style(i)
            s = R.sets[i]
            polys = [s.vertices[f] for f in s.faces]
            ax.add_collection3d(Poly3DCollection(polys, facecolor=st["color"], alpha=0.12, edgecolor=st["color"],
                                                 linewidths=0.4, linestyles="--" if st["dashed"] else "-"))
            handles.append(Patch(facecolor=st["color"] + "33", edgecolor=st["color"], label=f"neuron {names[i]}"))
        if label_words:
            for w, p in R.label_points.items():
                if w:
                    ax.text(*p, word_string(w, R.n), fontsize=6, color=INK, ha="center", va="center")
        lo, hi = R.box
        ax.set_xlim(lo[0], hi[0])
        ax.set_ylim(lo[1], hi[1])
        ax.set_zlim(lo[2], hi[2])
        ax.set_box_aspect((1, 1, 1))
        for a in (ax.xaxis, ax.yaxis, ax.zaxis):
            a.set_ticklabels([])
    if legend and handles:
        ax.legend(handles=handles, loc="center left", bbox_to_anchor=(1.0, 0.5), frameon=False, fontsize=8)
    status = {"realized": f"{R.dim}-D realization", "impossible": f"no realization in R^{R.dim} (proved)",
              "not found": f"no realization found in R^{R.dim} (not a proof)"}[R.status]
    if R.status == "realized" and getattr(R, "lifted_from", None):
        status += f" (prisms over a {R.lifted_from}-D one)"
    ax.set_title(title or status, color=INK, fontsize=10)
    note = []
    if R.missing:
        note.append("missing: " + ", ".join(word_string(w, R.n) for w in R.missing))
    if R.extra:
        note.append("extra: " + ", ".join(word_string(w, R.n) for w in R.extra))
    if R.status == "realized" and R.check == "sampled":
        note.append(f"code checked on {R.samples:,} sample points")
    if note:
        import textwrap

        txt = "\n".join(textwrap.wrap("; ".join(note), 110))
        if R.dim == 3:
            ax.figure.text(0.02, 0.01, txt, fontsize=7, color=INK_2, ha="left", va="bottom")
        else:
            ax.text(0.0, -0.3 if R.dim == 1 else -0.02, txt, transform=ax.transAxes, fontsize=7, color=INK_2,
                    ha="left", va="top")
    return ax


_DIM_COLOURS = {0: INK_2, 1: ORANGE, 2: BLUE, 3: AQUA}


def plot_variety_barcode(pv, ax=None, eps=None, reference=None, max_bars: int = 30, order=None,
                         title="Persistent variety: components and their thresholds"):
    """Barcode of a :class:`~neurocodes.varieties.PersistentVariety`, one row per component.

    Each row is a pattern ``Q`` (a cube of codewords, an affine subspace ``L_Q``
    of dimension ``dim Q``), drawn over the thresholds where ``L_Q`` is an
    irreducible component of ``V(theta)``; colour = dimension.  With ``eps``,
    the part with component margin above ``eps`` (certified under any
    eps-perturbation, docs/theory/persistent-varieties.md Theorem 5) is drawn
    solid and the rest faded.  With ``reference`` (e.g. the variety of the true
    tuning curves), components that never occur there are marked with a cross.
    The threshold axis runs from 1 down to ``theta_min``, as in the other barcodes.
    ``order`` (a list of patterns) fixes the rows, e.g. to align two panels;
    components not in it follow.
    """
    plt = _plt()
    if ax is None:
        _, ax = plt.subplots(figsize=(5, 4.5))
    bars = pv.barcode()
    if order is not None:
        rank = {q: k for k, q in enumerate(order)}
        bars = sorted(bars, key=lambda b: rank.get(b.pattern, len(rank)))
    bars = bars[:max_bars]
    ticks, names = [], []
    for row, b in enumerate(bars):
        col = _DIM_COLOURS.get(b.dim, INK)
        solid = pv.robust(b.pattern, eps) if eps is not None else b.component
        if eps is not None:
            for lo, hi in b.component:
                ax.plot([lo, hi], [row, row], color=col, lw=2.5, alpha=0.25, solid_capstyle="butt")
        for lo, hi in solid:
            ax.plot([lo, hi], [row, row], color=col, lw=2.5, solid_capstyle="butt")
        if reference is not None and reference.bar(b.pattern) is None:
            ax.plot([b.component[0][1]], [row], marker="x", color=INK, ms=5)
        ticks.append(row)
        names.append(b.pattern.symbol())
    ax.set_yticks(ticks)
    ax.set_yticklabels(names, fontsize=6, family="monospace")
    ax.invert_yaxis()
    ax.set_xlim(pv.theta_max + 0.02, pv.theta_min - 0.02)
    ax.set_xlabel("field threshold θ (falls →)")
    for d in sorted({b.dim for b in bars}):
        ax.plot([], [], color=_DIM_COLOURS.get(d, INK), lw=2.5, label=f"dim {d}")
    if reference is not None:
        ax.plot([], [], ls="none", marker="x", color=INK, label="not a true component")
    ax.legend(frameon=False, fontsize=7, loc="lower left")
    ax.set_title(title, loc="left", color=INK)
    return ax


def plot_variety_dimension(pv, ax=None, reference=None, n_grid: int = 400, title="Dimension of V(θ)"):
    """``dim V(theta)`` (left axis) and the number of components (right axis) against the threshold.

    Solid lines: ``pv``; dashed: ``reference`` (e.g. the truth), if given.
    """
    plt = _plt()
    if ax is None:
        _, ax = plt.subplots(figsize=(4.5, 3))
    th = np.linspace(pv.theta_min, pv.theta_max, n_grid + 2)[1:-1]
    ax2 = ax.twinx()
    ax2.spines["right"].set_visible(True)
    ax.step(th, pv.dimension_profile(th), where="mid", color=BLUE, lw=2, label="dimension")
    ax2.step(th, pv.n_components(th), where="mid", color=ORANGE, lw=1.4, label="components")
    if reference is not None:
        ax.step(th, reference.dimension_profile(th), where="mid", color=BLUE, lw=1, ls="--", label="dimension (truth)")
        ax2.step(th, reference.n_components(th), where="mid", color=ORANGE, lw=1, ls="--", label="components (truth)")
    top = max(int(pv.dimension_profile(th).max()), 1)
    ax.set_ylim(-0.3, top + 0.6)
    ax.set_yticks(range(top + 1))
    ax.set_ylabel("dim V(θ)", color=BLUE)
    ax2.set_ylabel("number of components", color=ORANGE)
    ax2.set_ylim(0, None)
    ax.set_xlim(pv.theta_max, pv.theta_min)
    ax.set_xlabel("field threshold θ (falls →)")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, frameon=False, fontsize=7, loc="lower center")
    ax.set_title(title, loc="left", color=INK)
    return ax
