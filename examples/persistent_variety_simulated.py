"""The persistent variety of a simulated linear track, from spikes with a lap-bootstrap band.

Run: python examples/persistent_variety_simulated.py   (about 20 seconds; the figure needs matplotlib)

Five place cells with Gaussian fields (centres and widths fixed below, 0.2 Hz background firing) are
simulated on 120 laps.  The script

1. computes the *true* persistent variety from the population rate maps (expected spike counts, same
   binning and smoothing as the estimate);
2. estimates rate maps from the spikes and computes the persistent variety of the estimate;
3. takes the 90% lap-bootstrap band eps of the normalised maps (W3, `bootstrap_band`) and keeps the
   components whose component margin exceeds eps (Theorem 5 of docs/theory/persistent-varieties.md:
   if the true curves are within eps of the estimate, each kept component is a true component on
   that threshold set);
4. prints both barcodes and checks the kept components against the truth;
5. saves docs/figures/persistent_varieties/simulated_track.png.

`python examples/persistent_variety_simulated.py curves` compares with the tuning curves at the bin centres
instead, which the band does not cover (the smoothing bias of W3 Theorem 3); no figure.

Noise handling: Poisson spiking, background firing and finite laps are the noise; the bootstrap band
is the error bar (valid asymptotically for single-peak maps, W3 Theorem 9; no dropout is simulated).
"""

import pathlib

import numpy as np

from neurocodes.binarize import bin_centers, count_spikes, interval_bins, sample_at
from neurocodes.place import rate_maps
from neurocodes.simulate import simulate_linear_track
from neurocodes.threshold import bootstrap_band, contains, rate_map_values
from neurocodes.varieties import persistent_variety

CENTERS = np.array([0.25, 0.5, 0.8, 1.0, 1.35])
WIDTHS = np.array([0.11, 0.14, 0.10, 0.15, 0.11])
PEAK, BACKGROUND = 15.0, 0.2
N_LAPS = 120
D_TITLE = "(d) dim V(θ) and number of components\n(solid: from spikes; dashed: truth)"
EDGES = np.linspace(0, 1.6, 33)
OUT = pathlib.Path(__file__).resolve().parents[1] / "docs" / "figures" / "persistent_varieties"


def main(save_figure: bool = True, target: str = "population"):
    sim = simulate_linear_track(
        n_cells=5, n_laps=N_LAPS, seed=11, centers=CENTERS, widths=WIDTHS, peak_rate=PEAK, noise_rate=BACKGROUND
    )
    bins, seg = interval_bins(sim.laps, 0.05, return_index=True)
    counts = count_spikes(sim.spike_times, bins)
    pos = sample_at(sim.times, sim.positions, bin_centers(bins))
    maps = rate_maps(counts, pos, 0.05, [EDGES])
    V = rate_map_values(maps)

    centres = 0.5 * (EDGES[1:] + EDGES[:-1])[maps.visited.ravel()]
    # The target of the estimate: the population rate map at this resolution, i.e. the same binning and
    # smoothing applied to the *expected* spike counts (not the tuning curve at bin centres, which differs
    # from it by the smoothing bias of W3 Theorem 3).
    rate = PEAK * np.exp(-0.5 * ((pos[:, None] - CENTERS) / WIDTHS) ** 2) + BACKGROUND
    expected = rate * 0.05
    T = rate_map_values(rate_maps(expected, pos, 0.05, [EDGES]))
    if target == "curves":  # the tuning curves at the bin centres: includes the smoothing and binning bias
        true = PEAK * np.exp(-0.5 * ((centres[:, None] - CENTERS) / WIDTHS) ** 2) + BACKGROUND
        T = true / true.max(axis=0)

    truth = persistent_variety(T, 0.05, 1.0)
    est = persistent_variety(V, 0.05, 1.0)
    band = bootstrap_band(counts, pos, 0.05, [EDGES], seg, n_boot=200, seed=0)
    err = float(np.abs(V - T).max())

    print(f"true variety: {len(truth.bars)} components; estimated: {len(est.bars)} components")
    print(f"90% lap-bootstrap band eps = {band.eps:.3f}; actual sup error of the estimate = {err:.3f}")
    kept, wrong = [], []
    for b in est.barcode():
        iv = est.robust(b.pattern, band.eps)
        if not iv:
            continue
        kept.append((b, iv))
        tb = truth.bar(b.pattern)
        mids = [0.5 * (x + y) for x, y in iv]
        if tb is None or not all(contains(tb.component, t) for t in mids):
            wrong.append(b.pattern.symbol())
    print(f"certified components (margin > eps): {len(kept)}; not true components there: {len(wrong)} {wrong}")
    print("\npattern  dim  true bars                    certified part of the estimate")
    for b in truth.barcode():
        cert = next((iv for k, iv in kept if k.pattern == b.pattern), [])
        tb = ", ".join(f"({x:.2f}, {y:.2f}]" for x, y in b.component)
        cb = ", ".join(f"({x:.2f}, {y:.2f})" for x, y in cert) or "-"
        print(f"{b.pattern.symbol():<8} {b.dim:>3}  {tb:<28} {cb}")

    if save_figure:
        from neurocodes.viz import _plt, plot_variety_barcode, plot_variety_dimension

        plt = _plt()
        fig, axes = plt.subplots(1, 4, figsize=(17, 4.4), gridspec_kw=dict(width_ratios=[1.1, 1, 1, 1]))
        ax = axes[0]
        for i in range(T.shape[1]):
            ax.plot(centres, T[:, i], lw=1.2, color="#999999")
            ax.plot(centres, V[:, i], lw=1.6)
        ax.set_xlabel("position (m)")
        ax.set_ylabel("normalised rate")
        ax.set_title("(a) Rate maps from spikes (colour)\nand population maps (grey)", loc="left")
        plot_variety_barcode(truth, axes[1], title="(b) True persistent variety")
        order = [b.pattern for b in truth.barcode()]
        plot_variety_barcode(
            est,
            axes[2],
            eps=band.eps,
            reference=truth,
            order=order,
            title=f"(c) From spikes: solid = margin > band\n(eps = {band.eps:.2f}, {N_LAPS} laps)",
        )
        plot_variety_dimension(est, axes[3], reference=truth, title=D_TITLE)
        fig.tight_layout()
        OUT.mkdir(parents=True, exist_ok=True)
        fig.savefig(OUT / "simulated_track.png", dpi=150)
        print(f"\nsaved {OUT / 'simulated_track.png'}")
    return truth, est, band, kept, wrong


if __name__ == "__main__":
    import sys

    tgt = sys.argv[1] if len(sys.argv) > 1 else "population"
    main(save_figure=tgt == "population", target=tgt)
