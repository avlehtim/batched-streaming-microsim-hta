# make_figures.py
# Generates 4 publication-grade 300 DPI PNG figures from benchmark CSV datasets in results/.

from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
RES_DIR = ROOT / "results"
FIG_DIR = ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial"],
    "font.size": 10,
    "axes.titlesize": 11.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 10.5,
    "legend.fontsize": 8.8,
    "xtick.labelsize": 9.5,
    "ytick.labelsize": 9.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
    "savefig.dpi": 300,
})

# Okabe-Ito colorblind-safe palette
PAL = {
    "R_vec_full": "#D55E00",        # vermilion
    "R_vec_time_step": "#E69F00",   # orange
    "R_stream_batched": "#0072B2",  # blue
    "Rcpp_full": "#CC79A7",         # reddish purple
    "Rcpp_stream": "#009E73",       # bluish green
}
LABELS = {
    "R_vec_full": "R Vectorized Full-History O(n_i·n_t)",
    "R_vec_time_step": "R Time-Stepped O(n_i)",
    "R_stream_batched": "R Batched Streaming O(B) [Proposed]",
    "Rcpp_full": "C++/Rcpp Full-History O(n_i·n_t)",
    "Rcpp_stream": "C++/Rcpp Streaming O(1) [Proposed]",
}
MARKERS = {
    "R_vec_full": "o",
    "R_vec_time_step": "s",
    "R_stream_batched": "^",
    "Rcpp_full": "D",
    "Rcpp_stream": "P",
}


def make_fig1():
    fig, ax = plt.subplots(figsize=(11.5, 6.2))
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 62)
    ax.axis("off")

    ax.text(50, 59.5, "Memory & Computation Paradigms in Health Economic Microsimulation",
            ha="center", va="center", fontsize=13, fontweight="bold", color="#111111")

    def box(x, y, w, h, fc, ec, title, lines, lw=1.4, title_color="#111111"):
        p = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.6,rounding_size=1.2",
                           facecolor=fc, edgecolor=ec, linewidth=lw)
        ax.add_patch(p)
        ax.text(x + w / 2, y + h - 2.3, title, ha="center", va="top",
                fontsize=9.5, fontweight="bold", color=title_color)
        body = "\n".join(lines)
        ax.text(x + w / 2, y + h / 2 - 1.1, body, ha="center", va="center",
                fontsize=8.3, color="#222222", linespacing=1.32)

    def arrow(x1, y1, x2, y2, col="#444444"):
        ax.annotate("", xy=(x2, y2), xytext=(x1, y1),
                    arrowprops=dict(arrowstyle="-|>,head_width=0.45,head_length=0.7",
                                    color=col, lw=1.5))

    # Row A: Classical Full-History
    ax.text(1.2, 49.0, "A. Classical\nFull-History\n$O(n_i \\cdot n_t)$", ha="left", va="center",
            fontsize=9.5, fontweight="bold", color=PAL["R_vec_full"])
    box(15, 43.0, 23, 12.0, "#FFF2EB", PAL["R_vec_full"], "1. Allocate Full Matrices",
        ["m.M, m.C, m.E, trackers", "Size: $2 \\times n_i \\times (n_t+1)$", "27.0 GiB across 16 PSA workers"])
    box(43, 43.0, 23, 12.0, "#FFF2EB", PAL["R_vec_full"], "2. Simulate All Cycles",
        ["All $n_i$ trajectories retained", "Exceeds L2/L3 CPU cache", "RAM contention / OOM risk"])
    box(71, 43.0, 26, 12.0, "#FFF2EB", PAL["R_vec_full"], "3. Post-Hoc Reduction",
        ["Reduce after loop ends", "Shrinks $n_i$ under RAM cap", "→ +16% to +44% EVPI bias"])
    arrow(38.8, 49.0, 42.2, 49.0, PAL["R_vec_full"])
    arrow(66.8, 49.0, 70.2, 49.0, PAL["R_vec_full"])

    # Row B: Time-Stepped Vectorized
    ax.text(1.2, 31.0, "B. Time-Stepped\nVectorized\n$O(n_i)$", ha="left", va="center",
            fontsize=9.5, fontweight="bold", color=PAL["R_vec_time_step"])
    box(15, 25.0, 23, 12.0, "#FFF8E7", PAL["R_vec_time_step"], "1. State Vectors Only",
        ["Length $n_i$ current vectors", "Eliminates $n_t$ dimension", "551 MiB at $n_i$ = 1M (R)"])
    box(43, 25.0, 23, 12.0, "#FFF8E7", PAL["R_vec_time_step"], "2. Cycle-by-Cycle Update",
        ["Full $n_i$ still exceeds cache", "when $n_i \\geq 100{,}000$", "Fixed $n_i$ before PSA starts"])
    box(71, 25.0, 26, 12.0, "#FFF8E7", PAL["R_vec_time_step"], "3. Post-Loop Statistics",
        ["Incremental Markov traces", "DCEA & MCSE at loop end", "No early adaptive stopping"])
    arrow(38.8, 31.0, 42.2, 31.0, PAL["R_vec_time_step"])
    arrow(66.8, 31.0, 70.2, 31.0, PAL["R_vec_time_step"])

    # Row C: Proposed Batched Data Streaming
    ax.text(1.2, 13.5, "C. Proposed\nBatched Streaming\n$O(B) = O(1)$", ha="left", va="center",
            fontsize=9.5, fontweight="bold", color=PAL["R_stream_batched"])
    box(15, 6.5, 23, 14.0, "#EAF4FC", PAL["R_stream_batched"], "1. Cache-Sized Batch B",
        ["R: $B^*$ = 25,000 (L2/L3 fit)", "C++: $B$ = 1 (register-resident)", "Flat RAM: 129 MiB (R), 80 MiB (C++)"], lw=1.9)
    box(43, 6.5, 23, 14.0, "#E8F7F2", PAL["Rcpp_stream"], "2. Chan–Welford Merge",
        ["Exact online mean & $M_2$", "Incremental Markov traces", "Exact DCEA quintile stats"], lw=1.9)
    box(71, 6.5, 26, 14.0, "#E8F7F2", PAL["Rcpp_stream"], "3. Adaptive MCSE Stop",
        ["Check MCSE(INMB) per batch", "Stop early if |INMB| > 4·MCSE", "4.18× speedup, <0.8% EVPI err"], lw=1.9)
    arrow(38.8, 13.5, 42.2, 13.5, PAL["R_stream_batched"])
    arrow(66.8, 13.5, 70.2, 13.5, PAL["Rcpp_stream"])

    # Feedback loop arrow completely below Row C boxes
    ax.annotate("", xy=(26.5, 5.6), xytext=(84.0, 5.6),
                arrowprops=dict(arrowstyle="-|>,head_width=0.45,head_length=0.7",
                                connectionstyle="arc3,rad=0.07",
                                color=PAL["R_stream_batched"], lw=1.4, ls="--"))
    ax.text(55.0, 1.3, "Next batch b+1 (discard completed trajectories) until $n = n_{max}$ or adaptive MCSE criterion met",
            ha="center", va="center", fontsize=8.5, style="italic", color=PAL["R_stream_batched"])

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_architecture.png", bbox_inches="tight")
    plt.close(fig)


def make_fig2():
    e2i = pd.read_csv(RES_DIR / "exp2_scaling_ni.csv")
    e2t = pd.read_csv(RES_DIR / "exp2_scaling_nt.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.9))

    # Panel A: Peak RSS vs n_i (log-log)
    g_ni = e2i[e2i["status"] == "OK"].groupby(["architecture", "n_i"])["peak_rss_mib"].mean().reset_index()
    for arch in ["R_vec_full", "Rcpp_full", "R_vec_time_step", "R_stream_batched", "Rcpp_stream"]:
        sub = g_ni[g_ni["architecture"] == arch].sort_values("n_i")
        ax1.plot(sub["n_i"], sub["peak_rss_mib"], marker=MARKERS[arch], color=PAL[arch],
                 lw=2.0, ms=6, label=LABELS[arch])

    # Analytical extrapolation dashed segments for skipped full-history points
    skip_r = e2i[(e2i["architecture"] == "R_vec_full") & (e2i["status"] == "EXCEEDS_SAFE_RAM")]
    if len(skip_r) > 0:
        last_r = g_ni[g_ni["architecture"] == "R_vec_full"].sort_values("n_i").iloc[-1]
        # Analytical raw GB -> MiB
        xs = [last_r["n_i"]] + skip_r["n_i"].tolist()
        ys = [last_r["peak_rss_mib"]] + (skip_r["analytical_raw_gb"] * 1024.0).tolist()
        ax1.plot(xs, ys, linestyle=":", color=PAL["R_vec_full"], lw=1.5, alpha=0.85)
        ax1.scatter(xs[1:], ys[1:], marker="x", s=55, color=PAL["R_vec_full"], zorder=5)
        ax1.plot([], [], linestyle=":", marker="x", markersize=6.5, color=PAL["R_vec_full"],
                 lw=1.5, label="Skipped (>14 GiB cap; analytical array size)")

    ax1.axhline(16 * 1024, color="#333333", linestyle="--", lw=1.2)
    ax1.text(1200, 16 * 1024 * 1.15, "16 GiB workstation ceiling (raw 1M arrays = 18.8 GiB)",
             fontsize=8.3, color="#333333")

    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlabel("Cohort size $n_i$ (individuals, $n_t = 360$ months)")
    ax1.set_ylabel("Peak RSS (MiB, log scale)")
    ax1.set_title("A. Cohort Size Scaling ($n_i = 10^3$ to $10^6$)")
    ax1.grid(True, which="major", linestyle=":", alpha=0.45)
    ax1.set_ylim(50, 35000)

    # Panel B: Peak RSS vs n_t (at n_i = 100,000)
    g_nt = e2t[e2t["status"] == "OK"].groupby(["architecture", "n_t"])["peak_rss_mib"].mean().reset_index()
    for arch in ["R_vec_full", "Rcpp_full", "R_vec_time_step", "R_stream_batched", "Rcpp_stream"]:
        sub = g_nt[g_nt["architecture"] == arch].sort_values("n_t")
        ax2.plot(sub["n_t"], sub["peak_rss_mib"], marker=MARKERS[arch], color=PAL[arch],
                 lw=2.0, ms=6, label=LABELS[arch])

    ax2.set_xlabel("Time horizon $n_t$ (monthly cycles, $n_i = 100{,}000$)")
    ax2.set_ylabel("Peak RSS (MiB)")
    ax2.set_title("B. Time Horizon Scaling ($n_t = 30$ to $600$ months)")
    ax2.set_xticks([30, 120, 360, 600])
    ax2.grid(True, which="major", linestyle=":", alpha=0.45)
    ax2.set_ylim(0, 3650)

    # Shared legend below
    handles, labels = ax1.get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.5, -0.06))
    fig.tight_layout(rect=[0, 0.08, 1, 1])
    fig.savefig(FIG_DIR / "fig2_memory_runtime_scaling.png", bbox_inches="tight")
    plt.close(fig)


def make_fig3():
    e3 = pd.read_csv(RES_DIR / "exp3_batch_tuning.csv")
    e4 = pd.read_csv(RES_DIR / "exp4_parallel_psa.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.9))

    # Panel A: Batch size U-curve
    g3 = e3.groupby("batch_size").agg(
        sim_mean=("sim_sec", "mean"),
        sim_sd=("sim_sec", "std"),
        rss_mean=("peak_rss_mib", "mean")
    ).reset_index().sort_values("batch_size")

    l1 = ax1.plot(g3["batch_size"], g3["sim_mean"], marker="o", color=PAL["R_stream_batched"],
                  lw=2.2, ms=6, label="Execution time (s)")
    ax1.fill_between(g3["batch_size"], g3["sim_mean"] - g3["sim_sd"], g3["sim_mean"] + g3["sim_sd"],
                     color=PAL["R_stream_batched"], alpha=0.15)
    best_row = g3.loc[g3["sim_mean"].idxmin()]
    ax1.scatter([best_row["batch_size"]], [best_row["sim_mean"]], color="#D55E00", s=90, zorder=6)
    ax1.annotate(f"Optimal $B^* = {int(best_row['batch_size']):,}$\n({best_row['sim_mean']:.2f} s; -21.7% vs unbatched)",
                 xy=(best_row["batch_size"], best_row["sim_mean"]),
                 xytext=(best_row["batch_size"] * 0.22, best_row["sim_mean"] + 8.5),
                 arrowprops=dict(arrowstyle="->", color="#D55E00", lw=1.2),
                 fontsize=8.8, fontweight="bold", color="#D55E00")

    ax1.set_xscale("log")
    ax1.set_xlabel("Batch size $B$ (individuals, $n_i = 100{,}000, n_t = 360$)")
    ax1.set_ylabel("Simulation time (s)", color=PAL["R_stream_batched"])
    ax1.set_ylim(7, 32)
    ax1.grid(True, which="major", linestyle=":", alpha=0.45)
    ax1.set_title("A. Native R Batch Size Cache-Locality Curve")

    ax1_r = ax1.twinx()
    ax1_r.spines["top"].set_visible(False)
    l2 = ax1_r.plot(g3["batch_size"], g3["rss_mean"], marker="^", linestyle="--", color="#555555",
                    lw=1.6, ms=5.5, label="Peak RSS (MiB)")
    ax1_r.set_ylabel("Peak RSS (MiB)", color="#555555")
    ax1_r.set_ylim(80, 220)

    lines = l1 + l2
    labs = [l.get_label() for l in lines]
    ax1.legend(lines, labs, loc="upper right", frameon=True, facecolor="white", framealpha=0.9)

    # Panel B: Parallel PSA Aggregate Peak RSS (GiB)
    workers = [1, 2, 4, 8, 16]
    x = np.arange(len(workers))
    w = 0.20
    arch_order = ["R_vec_full", "R_vec_time_step", "R_stream_batched", "Rcpp_stream"]
    short_names = {
        "R_vec_full": "R Full-History",
        "R_vec_time_step": "R Time-Stepped",
        "R_stream_batched": "R Batched Stream",
        "Rcpp_stream": "C++/Rcpp Stream",
    }

    for idx, arch in enumerate(arch_order):
        sub = e4[e4["architecture"] == arch].sort_values("workers")
        vals_gb = sub["agg_peak_rss_mib"].values / 1024.0
        secs = sub["psa_sec"].values
        bars = ax2.bar(x + (idx - 1.5) * w, vals_gb, width=w, color=PAL[arch], label=short_names[arch])
        if arch in ("R_vec_full", "Rcpp_stream"):
            for bi, b in enumerate(bars):
                h = b.get_height()
                if arch == "R_vec_full" and workers[bi] >= 4:
                    ax2.text(b.get_x() + b.get_width() / 2, h + 0.5, f"{h:.1f}G\n({secs[bi]:.0f}s)",
                             ha="center", va="bottom", fontsize=7.3, color=PAL[arch], fontweight="bold")
                elif arch == "Rcpp_stream" and workers[bi] >= 8:
                    ax2.text(b.get_x() + b.get_width() * 0.65, h + 0.6, f"{h:.1f}G\n({secs[bi]:.1f}s)",
                             ha="center", va="bottom", fontsize=7.3, color=PAL[arch], fontweight="bold")

    ax2.axhline(16.0, color="#333333", linestyle="--", lw=1.2)
    ax2.text(0.05, 16.5, "16 GiB workstation RAM", fontsize=8.3, color="#333333")
    ax2.set_xticks(x)
    ax2.set_xticklabels([f"P={p}" for p in workers])
    ax2.set_xlabel("Parallel worker processes $P$ (16 PSA draws, $n_i = 100{,}000$)")
    ax2.set_ylabel("Aggregate Peak RSS (GiB)")
    ax2.set_ylim(0, 32.5)
    ax2.grid(True, axis="y", linestyle=":", alpha=0.45)
    ax2.set_title("B. Parallel PSA Memory Wall Across Workers")
    ax2.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.9)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_batch_and_parallel_psa.png", bbox_inches="tight")
    plt.close(fig)


def make_fig4():
    e5c = pd.read_csv(RES_DIR / "exp5_evpi_curve.csv")
    e5d = pd.read_csv(RES_DIR / "exp5_all_draws.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.9))

    # Panel A: EVPI curves across WTP
    curve_specs = [
        ("Fixed_100", r"Fixed $n_i = 100$ (+44.1% bias at \$50k)", "#D55E00", "--", "o"),
        ("Fixed_250", r"Fixed $n_i = 250$ (+16.5% bias at \$50k)", "#E69F00", "-.", "s"),
        ("Fixed_500", r"Fixed $n_i = 500$ (+5.7% bias at \$50k)", "#CC79A7", ":", "^"),
        ("Fixed_100000", r"Reference $n_i = 100{,}000$", "#111111", "-", None),
        ("Adapt_Boundary", "Adaptive Streaming (+0.74% err, 4.18× faster)", "#009E73", "--", "D"),
    ]
    for key, lab, col, ls, mk in curve_specs:
        sub = e5c[e5c["setting"] == key].sort_values("wtp")
        ax1.plot(sub["wtp"] / 1000.0, sub["evpi"], color=col, linestyle=ls, marker=mk,
                 ms=4.5 if mk else 0, lw=2.3 if key == "Fixed_100000" else 1.8, label=lab)

    ax1.axvline(50.0, color="#666666", linestyle=":", lw=1.1)
    ax1.text(48.5, 4800, "WTP =\n$50k", ha="right", va="center", fontsize=8.3, color="#444444")
    ax1.set_xlabel("Willingness-to-pay threshold ($ thousands / QALY)")
    ax1.set_ylabel("Per-person EVPI ($)")
    ax1.set_ylim(-200, 7500)
    ax1.set_title("A. First-Order MC Inflation of EVPI Across WTP")
    ax1.grid(True, linestyle=":", alpha=0.45)
    ax1.legend(loc="upper right", fontsize=7.6, frameon=True, facecolor="white", framealpha=0.94)

    # Panel B: Adaptive stopping n_sim vs |INMB_k| across 1,000 PSA draws
    ad = e5d[e5d["setting"] == "Adapt_Boundary"].copy()
    ad["abs_inmb_k"] = ad["inmb"].abs() / 1000.0
    hit_max = ad["n_sim"] >= 100000
    early = ad[~hit_max]

    ax2.scatter(early["abs_inmb_k"], early["n_sim"] / 1000.0, s=16, alpha=0.55,
                color=PAL["R_stream_batched"], edgecolors="none", label="Early adaptive stop ($n_i^* < 100$k)")
    ax2.scatter(ad[hit_max]["abs_inmb_k"], ad[hit_max]["n_sim"] / 1000.0, s=22, alpha=0.8,
                color="#D55E00", marker="^", label="Max cap near boundary ($n_i^* = 100$k)")

    ax2.axhline(ad["n_sim"].mean() / 1000.0, color=PAL["Rcpp_stream"], linestyle="--", lw=1.7,
                label=f"Mean simulated cohort: {ad['n_sim'].mean():,.0f} (4.18× speedup)")
    ax2.set_xlabel(r"Distance from decision boundary $|\widehat{\mathrm{INMB}}_k|$ (\$ thousands)")
    ax2.set_ylabel("Simulated cohort size per PSA draw $n_i^*$ (thousands)")
    ax2.set_title("B. Boundary-Aware Adaptive Effort Allocation (1,000 Draws)")
    ax2.grid(True, linestyle=":", alpha=0.45)
    ax2.legend(loc="upper right", fontsize=8.0, frameon=True, facecolor="white", framealpha=0.92)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig4_evpi_bias_and_adaptive.png", bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    print("Generated all 4 figures in", FIG_DIR)
