# make_figures.py
# Generates 4 publication-grade 300 DPI PNG figures from verified results/*.csv datasets.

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
    "axes.titlesize": 11.2,
    "axes.titleweight": "bold",
    "axes.labelsize": 10.2,
    "legend.fontsize": 8.4,
    "xtick.labelsize": 9.2,
    "ytick.labelsize": 9.2,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
    "savefig.dpi": 300,
})

# Okabe-Ito colorblind-safe palette
PAL = {
    "R_vec_full": "#D55E00",        # vermilion
    "Rcpp_full": "#CC79A7",         # reddish purple
    "R_vec_time_step": "#E69F00",   # orange
    "R_stream_batched": "#0072B2",  # blue
    "Rcpp_stream": "#009E73",       # bluish green
}
LABELS = {
    "R_vec_full": r"R Full-History $O(n_i \cdot n_t)$",
    "Rcpp_full": r"C++/Rcpp Full-History $O(n_i \cdot n_t)$",
    "R_vec_time_step": r"R Time-Stepped $O(n_i)$",
    "R_stream_batched": r"R Batched Streaming $O(n_t S + B)$",
    "Rcpp_stream": r"C++/Rcpp Streaming $O(n_t S)$",
}
MARKERS = {
    "R_vec_full": "o",
    "Rcpp_full": "D",
    "R_vec_time_step": "s",
    "R_stream_batched": "^",
    "Rcpp_stream": "P",
}


def make_fig1():
    fig, ax = plt.subplots(figsize=(11.5, 6.2))
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 62)
    ax.axis("off")

    ax.text(50, 59.5, "Architectural Progression for Health Economic Microsimulation",
            ha="center", va="center", fontsize=13, fontweight="bold", color="#111111")

    def box(x, y, w, h, fc, ec, title, lines, lw=1.4, title_color="#111111"):
        p = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.6,rounding_size=1.2",
                           facecolor=fc, edgecolor=ec, linewidth=lw)
        ax.add_patch(p)
        ax.text(x + w / 2, y + h - 2.2, title, ha="center", va="top",
                fontsize=9.4, fontweight="bold", color=title_color)
        ax.text(x + w / 2, y + h / 2 - 1.2, "\n".join(lines), ha="center", va="center",
                fontsize=8.2, color="#222222", linespacing=1.32)

    def arrow(x1, y1, x2, y2, col="#444444"):
        ax.annotate("", xy=(x2, y2), xytext=(x1, y1),
                    arrowprops=dict(arrowstyle="-|>,head_width=0.45,head_length=0.7",
                                    color=col, lw=1.5))

    # Row A: Full-History
    ax.text(1.0, 49.0, "A. Full-History\nVectorization\n$O(n_i \\cdot n_t)$", ha="left", va="center",
            fontsize=9.2, fontweight="bold", color=PAL["R_vec_full"])
    box(16, 43.0, 22.5, 12.0, "#FFF2EB", PAL["R_vec_full"], "1. Full Trajectory Matrices",
        ["m.M, m.C, m.E, trackers", "Size: $2 \\times n_i \\times (n_t+1)$", "21.1 GiB (R) / 18.9 GiB (C++) at 1M"])
    box(43.5, 43.0, 22.5, 12.0, "#FFF2EB", PAL["R_vec_full"], "2. Simulate All Cycles",
        ["All $n_i$ trajectories retained", "25.6–30.3 GiB PSS across 16 workers", "High workstation RAM demand"])
    box(71, 43.0, 26.5, 12.0, "#FFF2EB", PAL["R_vec_full"], "3. Post-Hoc Reduction",
        ["Reduce after cycle loop ends", "Under-sizing $n_i$ (<500) inflates", "EVPI (+16% to +44% at \\$50k)"])
    arrow(39.3, 49.0, 42.7, 49.0, PAL["R_vec_full"])
    arrow(66.8, 49.0, 70.2, 49.0, PAL["R_vec_full"])

    # Row B: Time-Stepped
    ax.text(1.0, 31.0, "B. Time-Stepped\nVectorization\n$O(n_i)$", ha="left", va="center",
            fontsize=9.2, fontweight="bold", color=PAL["R_vec_time_step"])
    box(16, 25.0, 22.5, 12.0, "#FFF8E7", PAL["R_vec_time_step"], "1. Length-$n_i$ Vectors Only",
        ["Primary RAM reduction step", "Drops $n_t$ matrix factor", "513 MiB PSS at $n_i$ = 1M (R)"])
    box(43.5, 25.0, 22.5, 12.0, "#FFF8E7", PAL["R_vec_time_step"], "2. Cycle-by-Cycle Update",
        ["1.83 GiB PSS at $P = 16$ workers", "Still allocates length-$n_i$ vectors", "(24.6 s GC time at $n_i$ = 1M)"])
    box(71, 25.0, 26.5, 12.0, "#FFF8E7", PAL["R_vec_time_step"], "3. Fixed Cohort at End",
        ["Incremental Markov traces", "Fixed $n_i$ chosen before PSA", "No draw-level MCSE stopping"])
    arrow(39.3, 31.0, 42.7, 31.0, PAL["R_vec_time_step"])
    arrow(66.8, 31.0, 70.2, 31.0, PAL["R_vec_time_step"])

    # Row C: Batched Streaming
    ax.text(1.0, 13.5, "C. Batched Data\nStreaming\n$O(n_t S + B)$", ha="left", va="center",
            fontsize=9.2, fontweight="bold", color=PAL["R_stream_batched"])
    box(16, 6.5, 22.5, 14.0, "#EAF4FC", PAL["R_stream_batched"], "1. Bounded Batch $B$",
        ["R: $B \\in [5\\mathrm{k}, 25\\mathrm{k}]$ cuts R GC 4×", "C++: $B = 1$ (scalar registers)", "Constant in $n_i$ ($\\Delta$PSS 2.7–79 MiB)"], lw=1.9)
    box(43.5, 6.5, 22.5, 14.0, "#E8F7F2", PAL["Rcpp_stream"], "2. Chan–Welford Moments",
        ["Online running mean & $M_2$", "Incremental Markov traces", "Incremental DCEA quintiles"], lw=1.9)
    box(71, 6.5, 26.5, 14.0, "#E8F7F2", PAL["Rcpp_stream"], "3. Online MCSE Control",
        ["Two-stage Stein or sequential tol", "No $n_i$ guesswork per PSA draw", "CoW Fork PSS = 150 MiB ($P=16$, C++)"], lw=1.9)
    arrow(39.3, 13.5, 42.7, 13.5, PAL["R_stream_batched"])
    arrow(66.8, 13.5, 70.2, 13.5, PAL["Rcpp_stream"])

    ax.annotate("", xy=(27.2, 5.6), xytext=(84.2, 5.6),
                arrowprops=dict(arrowstyle="-|>,head_width=0.45,head_length=0.7",
                                connectionstyle="arc3,rad=0.07",
                                color=PAL["R_stream_batched"], lw=1.4, ls="--"))
    ax.text(55.5, 1.3, "Next batch (discard completed individual trajectories) until $n = n_{\\max}$ or target MCSE reached",
            ha="center", va="center", fontsize=8.4, style="italic", color=PAL["R_stream_batched"])

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_architecture.png", bbox_inches="tight")
    plt.close(fig)


def make_fig2():
    e2i = pd.read_csv(RES_DIR / "exp2_scaling_ni.csv")
    e2t = pd.read_csv(RES_DIR / "exp2_scaling_nt.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.9))

    g_ni = e2i[e2i["status"] == "OK"].groupby(["architecture", "n_i"])["peak_tree_pss_mib"].mean().reset_index()
    for arch in ["R_vec_full", "Rcpp_full", "R_vec_time_step", "R_stream_batched", "Rcpp_stream"]:
        sub = g_ni[g_ni["architecture"] == arch].sort_values("n_i")
        ax1.plot(sub["n_i"], sub["peak_tree_pss_mib"], marker=MARKERS[arch], color=PAL[arch],
                 lw=2.0, ms=6, label=LABELS[arch])

    ax1.axhline(16 * 1024, color="#333333", linestyle="--", lw=1.2)
    ax1.text(1300, 16 * 1024 * 1.15, "16 GiB workstation RAM (empirical 1M full: 18.9–21.1 GiB)",
             fontsize=8.2, color="#333333")

    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlabel("Cohort size $n_i$ (individuals, $n_t = 360$ months)")
    ax1.set_ylabel("Peak Tree PSS (MiB, log scale)")
    ax1.set_title("A. Empirical Cohort Size Scaling ($n_i = 10^3$ to $10^6$)")
    ax1.grid(True, which="major", linestyle=":", alpha=0.45)
    ax1.set_ylim(50, 35000)

    g_nt = e2t[e2t["status"] == "OK"].groupby(["architecture", "n_t"])["peak_tree_pss_mib"].mean().reset_index()
    for arch in ["R_vec_full", "Rcpp_full", "R_vec_time_step", "R_stream_batched", "Rcpp_stream"]:
        sub = g_nt[g_nt["architecture"] == arch].sort_values("n_t")
        ax2.plot(sub["n_t"], sub["peak_tree_pss_mib"], marker=MARKERS[arch], color=PAL[arch],
                 lw=2.0, ms=6, label=LABELS[arch])

    ax2.set_xlabel("Time horizon $n_t$ (monthly cycles, $n_i = 100{,}000$)")
    ax2.set_ylabel("Peak Tree PSS (MiB)")
    ax2.set_title("B. Empirical Time Horizon Scaling ($n_t = 30$ to $600$)")
    ax2.set_xticks([30, 120, 360, 600])
    ax2.grid(True, which="major", linestyle=":", alpha=0.45)
    ax2.set_ylim(0, 3600)

    handles, labels = ax1.get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.5, -0.06))
    fig.tight_layout(rect=[0, 0.08, 1, 1])
    fig.savefig(FIG_DIR / "fig2_memory_runtime_scaling.png", bbox_inches="tight")
    plt.close(fig)


def make_fig3():
    e3 = pd.read_csv(RES_DIR / "exp3_batch_tuning.csv")
    e4 = pd.read_csv(RES_DIR / "exp4_parallel_psa.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.4, 5.0))

    # Panel A: 5-rep batch-size runtime & GC curve
    g3 = e3.groupby("batch_size").agg(
        sim_mean=("sim_sec", "mean"),
        sim_sd=("sim_sec", "std"),
        gc_mean=("gc_sec", "mean"),
        gc_sd=("gc_sec", "std"),
    ).reset_index().sort_values("batch_size")

    ax1.axvspan(5000, 25000, color=PAL["R_stream_batched"], alpha=0.08, label=r"Broad optimum ($B \in [5\mathrm{k}, 25\mathrm{k}]$)")
    ax1.plot(g3["batch_size"], g3["sim_mean"], marker="o", color=PAL["R_stream_batched"],
             lw=2.2, ms=6, label="Total simulation time (s, mean ± SD)")
    ax1.fill_between(g3["batch_size"], g3["sim_mean"] - g3["sim_sd"], g3["sim_mean"] + g3["sim_sd"],
                     color=PAL["R_stream_batched"], alpha=0.16)

    ax1.plot(g3["batch_size"], g3["gc_mean"], marker="s", linestyle="--", color="#D55E00",
             lw=1.9, ms=5.5, label="R garbage-collection time (gc.time())")
    ax1.fill_between(g3["batch_size"], np.maximum(0, g3["gc_mean"] - g3["gc_sd"]), g3["gc_mean"] + g3["gc_sd"],
                     color="#D55E00", alpha=0.14)

    ax1.annotate("Unbatched $B = 100$k:\n12.97 s total (6.96 s GC)",
                 xy=(100000, 12.97), xytext=(22000, 19.5),
                 arrowprops=dict(arrowstyle="->", color="#444444", lw=1.1),
                 fontsize=8.3, color="#222222")
    ax1.annotate("$B = 25$k: 9.90 s\n(1.77 s GC; -23.7%)",
                 xy=(25000, 9.90), xytext=(3200, 15.2),
                 arrowprops=dict(arrowstyle="->", color=PAL["R_stream_batched"], lw=1.1),
                 fontsize=8.3, fontweight="bold", color=PAL["R_stream_batched"])

    ax1.set_xscale("log")
    ax1.set_xlabel("Batch size $B$ (individuals, $n_i = 100{,}000, n_t = 360$, $r = 5$)")
    ax1.set_ylabel("Time (seconds)")
    ax1.set_ylim(0, 31)
    ax1.grid(True, which="major", linestyle=":", alpha=0.45)
    ax1.set_title("A. Native R Batch-Size Runtime & GC Decomposition")
    ax1.legend(loc="upper right", fontsize=8.0, frameon=True, facecolor="white", framealpha=0.92)

    # Panel B: Parallel PSA Concurrent Tree PSS (GiB) across all 5 architectures
    workers = [1, 2, 4, 8, 16]
    x = np.arange(len(workers))
    w = 0.165
    arch_order = ["Rcpp_full", "R_vec_full", "R_vec_time_step", "R_stream_batched", "Rcpp_stream"]
    short_names = {
        "Rcpp_full": "C++/Rcpp Full",
        "R_vec_full": "R Full-History",
        "R_vec_time_step": "R Time-Stepped",
        "R_stream_batched": "R Batched Stream",
        "Rcpp_stream": "C++/Rcpp Stream",
    }

    g4 = e4[e4["status"] == "OK"].groupby(["architecture", "workers"]).agg(
        pss_gb=("peak_tree_pss_mib", lambda s: s.mean() / 1024.0),
        sec=("psa_sec", "mean"),
    ).reset_index()

    for idx, arch in enumerate(arch_order):
        sub = g4[g4["architecture"] == arch].sort_values("workers")
        vals = sub["pss_gb"].values
        secs = sub["sec"].values
        bars = ax2.bar(x + (idx - 2.0) * w, vals, width=w, color=PAL[arch], label=short_names[arch])
        if arch in ("Rcpp_full", "R_vec_full", "Rcpp_stream"):
            for bi, b in enumerate(bars):
                h = b.get_height()
                if workers[bi] == 16:
                    if arch == "Rcpp_stream":
                        ax2.annotate(f"{h*1024:.0f}M\n({secs[bi]:.1f}s)",
                                     xy=(b.get_x() + b.get_width() / 2, h),
                                     xytext=(b.get_x() + b.get_width() * 0.65, h + 2.8),
                                     arrowprops=dict(arrowstyle="->", color=PAL[arch], lw=1.0),
                                     ha="center", va="bottom", fontsize=7.0, color=PAL[arch], fontweight="bold")
                    else:
                        ax2.text(b.get_x() + b.get_width() / 2, h + 0.5, f"{h:.1f}G\n({secs[bi]:.1f}s)",
                                 ha="center", va="bottom", fontsize=7.0, color=PAL[arch], fontweight="bold")

    ax2.axhline(16.0, color="#333333", linestyle="--", lw=1.2)
    ax2.text(0.05, 16.6, "16 GiB workstation RAM", fontsize=8.2, color="#333333")
    ax2.set_xticks(x)
    ax2.set_xticklabels([f"P={p}" for p in workers])
    ax2.set_xlabel("Forked worker processes $P$ (16 PSA draws, $n_i = 100{,}000$)")
    ax2.set_ylabel("Concurrent Peak Tree PSS (GiB)")
    ax2.set_ylim(0, 35.5)
    ax2.grid(True, axis="y", linestyle=":", alpha=0.45)
    ax2.set_title("B. Parallel PSA Concurrent Memory (All 5 Architectures)")
    ax2.legend(loc="upper left", fontsize=7.9, frameon=True, facecolor="white", framealpha=0.92)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_batch_and_parallel_psa.png", bbox_inches="tight")
    plt.close(fig)


def make_fig4():
    e5c = pd.read_csv(RES_DIR / "exp5_evpi_curve.csv")
    e5s = pd.read_csv(RES_DIR / "exp5_evpi_bias.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.4, 5.0))

    # Panel A: EVPI curves across WTP
    curve_specs = [
        ("Fixed_100", r"Fixed $n_i = 100$ (+44.1% at \$50k)", "#D55E00", "--", "o"),
        ("Fixed_250", r"Fixed $n_i = 250$ (+16.5% at \$50k)", "#E69F00", "-.", "s"),
        ("Fixed_500", r"Fixed $n_i = 500$ (+5.7% at \$50k)", "#CC79A7", ":", "^"),
        ("Fixed_100000", r"Reference $n_i = 100{,}000$", "#111111", "-", None),
        ("Stein_Tol450", r"Stein Two-Stage ($\tau=\$450$, +0.18%)", "#009E73", "--", "D"),
    ]
    for key, lab, col, ls, mk in curve_specs:
        sub = e5c[e5c["setting"] == key].sort_values("wtp")
        ax1.plot(sub["wtp"] / 1000.0, sub["evpi"], color=col, linestyle=ls, marker=mk,
                 ms=4.3 if mk else 0, lw=2.3 if key == "Fixed_100000" else 1.8, label=lab)

    ax1.axvline(50.0, color="#666666", linestyle=":", lw=1.1)
    ax1.text(48.7, 5600, "WTP =\n$50k", ha="right", va="center", fontsize=8.3, color="#444444")
    ax1.set_xlabel("Willingness-to-pay threshold ($ thousands / QALY)")
    ax1.set_ylabel("Per-person EVPI ($)")
    ax1.set_ylim(-200, 6200)
    ax1.set_title("A. First-Order MC Inflation of EVPI Across WTP")
    ax1.grid(True, linestyle=":", alpha=0.45)
    ax1.legend(loc="upper right", fontsize=7.6, frameon=True, facecolor="white", framealpha=0.94)

    # Panel B: Runtime vs Absolute EVPI Error (%) Pareto Frontier
    e5s["abs_evpi_err_pct"] = e5s["evpi_bias_pct"].abs().clip(lower=0.004)
    fixed = e5s[e5s["setting"].str.startswith("Fixed_") & (e5s["setting"] != "Fixed_100000")].sort_values("elapsed_sec")
    ax2.plot(fixed["elapsed_sec"], fixed["abs_evpi_err_pct"], "-o", color="#555555", lw=1.7, ms=5.5,
             label="Fixed $n_i$ (100 to 50,000)")

    # Label key fixed points
    for k, off in [("Fixed_100", (1.15, 1.05)), ("Fixed_1000", (1.15, 1.1)),
                   ("Fixed_10000", (0.52, 1.35)), ("Fixed_25000", (0.55, 1.45)), ("Fixed_50000", (0.68, 1.5))]:
        row = fixed[fixed["setting"] == k].iloc[0]
        ax2.annotate(k.replace("Fixed_", "n="),
                     xy=(row["elapsed_sec"], row["abs_evpi_err_pct"]),
                     xytext=(row["elapsed_sec"] * off[0], row["abs_evpi_err_pct"] * off[1]),
                     fontsize=7.6, color="#333333")

    bnd = e5s[e5s["setting"].str.startswith("Adapt_Boundary_")].sort_values("elapsed_sec")
    ax2.plot(bnd["elapsed_sec"], bnd["abs_evpi_err_pct"], "--^", color="#D55E00", lw=1.7, ms=6.5,
             label="Boundary-aware adaptive (Fast/Mid/Strict)")
    for _, r in bnd.iterrows():
        lbl = r["setting"].replace("Adapt_Boundary_", "")
        ax2.annotate(lbl, xy=(r["elapsed_sec"], r["abs_evpi_err_pct"]),
                     xytext=(r["elapsed_sec"] * 1.12, r["abs_evpi_err_pct"] * 1.08),
                     fontsize=7.6, color="#D55E00", fontweight="bold")

    tol = e5s[e5s["setting"] == "Adapt_Tol450"].iloc[0]
    stein = e5s[e5s["setting"] == "Stein_Tol450"].iloc[0]
    ax2.scatter([tol["elapsed_sec"]], [tol["abs_evpi_err_pct"]], color="#0072B2", marker="s", s=70, zorder=6,
                label=r"Fixed-tol online ($\tau=\$450$, all draws $\leq\$450$)")
    ax2.scatter([stein["elapsed_sec"]], [stein["abs_evpi_err_pct"]], color="#009E73", marker="D", s=70, zorder=6,
                label=r"Two-stage Stein ($\tau=\$450$, zero peeking)")
    ax2.annotate("Tol450", xy=(tol["elapsed_sec"], tol["abs_evpi_err_pct"]),
                 xytext=(tol["elapsed_sec"] * 0.85, tol["abs_evpi_err_pct"] * 0.42),
                 fontsize=7.8, fontweight="bold", color="#0072B2")
    ax2.annotate("Stein450", xy=(stein["elapsed_sec"], stein["abs_evpi_err_pct"]),
                 xytext=(stein["elapsed_sec"] * 0.42, stein["abs_evpi_err_pct"] * 0.65),
                 fontsize=7.8, fontweight="bold", color="#009E73")

    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlabel("1,000-PSA wall-clock time (s, 16 workers, log scale)")
    ax2.set_ylabel("Absolute EVPI error vs. $n_i=100$k (%, log scale)")
    ax2.set_ylim(0.003, 90)
    ax2.set_xlim(0.15, 130)
    ax2.set_title("B. Accuracy vs. Runtime Across Fixed & Adaptive Rules")
    ax2.grid(True, which="major", linestyle=":", alpha=0.45)
    ax2.legend(loc="lower left", fontsize=7.4, frameon=True, facecolor="white", framealpha=0.94)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig4_evpi_bias_and_adaptive.png", bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    print("Generated all 4 v2 figures in", FIG_DIR)
