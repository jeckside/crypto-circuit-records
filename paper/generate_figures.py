"""Generate publication-grade vector PDF figures for the IACR ePrint manuscript."""
import pathlib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUT_DIR = pathlib.Path(__file__).resolve().parent / "figures"
OUT_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["DejaVu Serif", "Times New Roman", "Computer Modern Roman"],
    "mathtext.fontset": "cm",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "axes.linewidth": 0.7,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "axes.edgecolor": "#333333",
    "axes.titlesize": 9.0,
    "axes.labelsize": 8.0,
    "xtick.labelsize": 7.2,
    "ytick.labelsize": 7.2,
    "legend.fontsize": 7.0,
})

C_OURS = "#1B4F72"
C_JOE = "#B9770E"
C_NIST = "#922B21"
C_BAR_WIN = "#1B4F72"
C_BAR_TIE = "#5DADE2"
C_BAR_ARM = ["#7FB3D5", "#D4AC0D", "#148F77"]


def make_ab_figure():
    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(7.2, 2.75), gridspec_kw={"width_ratios": [1.55, 1.0]}
    )

    # Panel (a): BoolHyperFlux vs Python G45-v2
    labels = ["CLEFIA\nS1*", "Camellia\nS1*", "SM4\n28-AND", "AES-Inv\n31-AND", "Whirlpool\n26-AND*", "Kuznyechik\n437g"]
    speedups = [53.6, 47.0, 45.4, 55.1, 64.6, 35.5]
    wins = [True, True, False, False, True, False]
    colors = [C_BAR_WIN if w else C_BAR_TIE for w in wins]
    x = np.arange(len(labels))

    bars = ax1.bar(x, speedups, width=0.64, color=colors, edgecolor="#1A252F", linewidth=0.6, zorder=3)
    ax1.axhline(49.4, color=C_NIST, linestyle="--", linewidth=1.1, zorder=4)
    ax1.text(
        5.0, 52.0, r"geomean $49.4\times$",
        color=C_NIST, fontsize=6.8, ha="center", va="bottom", fontweight="bold",
        bbox=dict(facecolor="white", edgecolor="none", pad=1.0, alpha=0.88), zorder=5
    )

    for b, val, is_win in zip(bars, speedups, wins):
        cx = b.get_x() + b.get_width() / 2.0
        if 42.0 <= val <= 49.0:
            ax1.text(
                cx, val - 2.4, f"{val:.1f}x",
                ha="center", va="top", fontsize=6.5, fontweight="bold",
                color="#FFFFFF" if is_win else "#0B2545", zorder=5
            )
        else:
            ax1.text(
                cx, val + 1.4, f"{val:.1f}x",
                ha="center", va="bottom", fontsize=6.7, color="#111111", zorder=5
            )
    ax1.text(5.0, 18.0, "536x\nwall", ha="center", va="center", fontsize=6.0, color="#0B2545", fontweight="bold", zorder=5)

    ax1.set_xticks(x)
    ax1.set_xticklabels(labels, fontsize=6.8)
    ax1.set_ylabel(r"Throughput Speedup (iter / CPU-s, $\times$)")
    ax1.set_ylim(0, 76)
    ax1.set_title(r"(a) BoolHyperFlux (Rust AVX2) vs. Python G45-v2 (equal CPU)")
    ax1.grid(axis="y", linestyle="--", alpha=0.35, zorder=0)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    # Minimal inline legend for win vs tie
    from matplotlib.patches import Patch
    ax1.legend(
        handles=[
            Patch(facecolor=C_BAR_WIN, edgecolor="#1A252F", linewidth=0.6, label="*Strict equal-CPU win (3)"),
            Patch(facecolor=C_BAR_TIE, edgecolor="#1A252F", linewidth=0.6, label="Equal-CPU tie (3)"),
        ],
        loc="upper left",
        frameon=True,
        framealpha=0.88,
        edgecolor="#CCCCCC",
        fontsize=6.4,
    )

    # Panel (b): XORFlux v9 3-arm ablation
    arm_labels = ["Arm A\n100% Strict", "Arm B\n80/20 Repair", "Arm C\nPing-Pong"]
    saved = [7, 13, 18]
    notes = ["14 stall\nrestarts", "0% accept\n393 rst.", "2.6x Arm A\nfixed D"]
    xb = np.arange(len(arm_labels))
    bars2 = ax2.bar(xb, saved, width=0.64, color=C_BAR_ARM, edgecolor="#1A252F", linewidth=0.6, zorder=3)
    for b, val, note in zip(bars2, saved, notes):
        ax2.text(
            b.get_x() + b.get_width() / 2.0,
            val + 0.45,
            f"-{val}G",
            ha="center",
            va="bottom",
            fontsize=7.4,
            fontweight="bold",
            color="#111111",
        )
        ax2.text(
            b.get_x() + b.get_width() / 2.0,
            val / 2.0,
            note,
            ha="center",
            va="center",
            fontsize=5.9,
            color="#FFFFFF" if val >= 18 else "#111111",
            fontweight="bold" if val >= 18 else "normal",
        )

    ax2.set_xticks(xb)
    ax2.set_xticklabels(arm_labels, fontsize=7.0)
    ax2.set_ylabel(r"Total Gates Saved ($-\Delta G$)")
    ax2.set_ylim(0, 22.5)
    ax2.set_title(r"(b) XORFlux v9 Ablation (3.33 CPU-h/arm)")
    ax2.grid(axis="y", linestyle="--", alpha=0.35, zorder=0)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    fig.tight_layout(w_pad=1.5)
    out_p = OUT_DIR / "fig_ab_benchmarks.pdf"
    fig.savefig(out_p, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote {out_p} ({out_p.stat().st_size} bytes)")


def make_pareto_figure():
    panels = [
        (
            r"Khazad ($64 \times 64$)",
            [(18, 366)],
            [(5, 467), (6, 434), (9, 348), (10, 346), (11, 339), (15, 338)],
            [(5, 460), (6, 433), (7, 412), (8, 362), (9, 346), (12, 338), (13, 334), (14, 333), (15, 332)],
            (4.3, 18.8), (313, 478),
            [(5, 460, "460@5", (10, -10)), (15, 332, "332@15 (-6G)", (-58, -11))],
        ),
        (
            r"FOX MU8 ($64 \times 64$)",
            [(14, 540)],
            [(5, 612), (6, 542), (7, 506), (8, 496)],
            [(5, 570), (6, 528), (7, 494), (8, 489)],
            (4.4, 14.7), (476, 624),
            [(5, 570, "570@5 (-42G)", (9, -6)), (8, 489, "489@8 (-7G)", (8, -5))],
        ),
        (
            "Grøstl ($64 \\times 64$)",
            [(12, 410)],
            [(5, 460), (8, 358), (10, 347)],
            [(5, 439), (6, 403), (7, 368), (8, 356), (9, 350), (12, 340), (13, 339)],
            (4.4, 13.7), (320, 470),
            [(5, 439, "439@5 (-21G)", (10, -4)), (13, 339, "339@13 (-8G)", (-60, -11))],
        ),
        (
            r"Whirlpool / Maelstrom ($64 \times 64$)",
            [(11, 425)],
            [(5, 418), (6, 391), (8, 390), (9, 383)],
            [(5, 401), (6, 388), (7, 380), (8, 376)],
            (4.5, 11.6), (368, 431),
            [(5, 401, "401@5 (-17G)", (10, 5)), (8, 376, "376@8 (-7G, -1D)", (6, -3))],
        ),
    ]

    fig, axes = plt.subplots(2, 2, figsize=(7.2, 4.7))
    for idx, (ax, (title, nist, joe, ours, xlim, ylim, annots)) in enumerate(zip(axes.flat, panels)):
        nx, ny = zip(*nist)
        jx, jy = zip(*joe)
        ox, oy = zip(*ours)

        ax.plot(jx, jy, linestyle="--", marker="s", markersize=4.2, linewidth=1.2, color=C_JOE, label="b1583caa (XORFlux)", zorder=3)
        ax.plot(ox, oy, linestyle="-", marker="o", markersize=4.4, linewidth=1.4, color=C_OURS, label=r"This work (v3 $\cup$ v4, Lean 4)", zorder=4)
        ax.scatter(nx, ny, marker="^", s=34, color=C_NIST, label="NIST 12030e3", zorder=5)

        for px, py, txt, (dx, dy) in annots:
            ax.annotate(
                txt,
                xy=(px, py),
                xytext=(dx, dy),
                textcoords="offset points",
                fontsize=6.5,
                color=C_OURS,
                fontweight="bold",
                arrowprops=dict(arrowstyle="-", color=C_OURS, lw=0.5, shrinkA=0, shrinkB=2.5),
            )

        ax.set_title(title)
        ax.set_xlim(*xlim)
        ax.set_ylim(*ylim)
        if idx >= 2:
            ax.set_xlabel(r"Circuit Depth $D$")
        if idx % 2 == 0:
            ax.set_ylabel(r"2-Input XOR Gates $G$")
        ax.grid(True, linestyle="--", alpha=0.32, zorder=0)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        if idx == 0:
            ax.legend(loc="upper right", frameon=True, framealpha=0.9, edgecolor="#CCCCCC", fontsize=6.5)

    fig.tight_layout(h_pad=1.0, w_pad=1.0)
    out_p = OUT_DIR / "fig_pareto_64x64.pdf"
    fig.savefig(out_p, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote {out_p} ({out_p.stat().st_size} bytes)")


if __name__ == "__main__":
    make_ab_figure()
    make_pareto_figure()
