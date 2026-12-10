#!/usr/bin/env python3
"""
Generate publication-grade STIX figures for Mission #15:
  1. fig1_xxz_phase_diagram.pdf (+ .png):
     (a) Exact 2-qubit XXZ phase diagram in (c, Delta) with c_crit(Delta) = 2*sqrt(2*(1+Delta))/(3+Delta),
         Heisenberg collapse at Delta = 1, XY endpoint at Delta = 0, and exact Pythagorean radii.
     (b) Three-branch extremal energy E*_XXZ(Delta; c, t) vs product energy at c = 24/25 = 0.96
         for Delta in {0, 0.5, 1.0}, illustrating C^1 branch junctions t_LM, t_MR and universal strict gain.
  2. fig2_xxz_approx_curve.pdf (+ .png):
     (a) Certified continuous-in-Delta approximation ratio curves across ALL Delta in [0, 1]:
         product-state ceiling, unconditional d = 4/5 (10 zero-float slabs + 5 exact benchmarks),
         and full-polytope d = 1 (10 zero-float slabs + 5 exact benchmarks).
     (b) Sharp two-axis hybrid transition: certified Z-mixture weight lambda(Delta) and
         planar Bloch radius c_XY(Delta) across [0, 1], revealing pure-XY optimality on [0, 0.30]
         and sharp Z-channel turn-on for Delta > 0.30.
"""
import os
import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

plt.rcParams.update({
    "font.family": "serif",
    "mathtext.fontset": "stix",
    "font.serif": ["STIXGeneral", "DejaVu Serif", "Times New Roman"],
    "axes.labelsize": 10.5,
    "axes.titlesize": 11.0,
    "xtick.labelsize": 9.5,
    "ytick.labelsize": 9.5,
    "legend.fontsize": 8.6,
    "axes.linewidth": 0.9,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
    "figure.dpi": 200,
    "savefig.dpi": 220,
})

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures")
os.makedirs(OUT_DIR, exist_ok=True)


def E_xxz_exact(Delta, c, t):
    """Exact three-branch 2-qubit XXZ extremal energy E*_XXZ(Delta; c, t)."""
    sc = math.sqrt(1.0 - c * c)
    tLM = (Delta - (2.0 + Delta) * sc) / (1.0 + sc)
    tMR = (Delta + (2.0 + Delta) * sc) / (1.0 - sc)
    if t <= tLM:
        return 0.5 * (1.0 + Delta * sc - (1.0 + sc) * t)
    elif t >= tMR:
        return 0.5 * (1.0 - Delta * sc - (1.0 - sc) * t)
    else:
        return 0.5 * (3.0 + Delta) - c * math.sqrt((1.0 + Delta) * (1.0 + t))


def make_fig1():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.35), constrained_layout=True)

    # --- Panel (a): (Delta, c) Phase Diagram ---
    D_grid = np.linspace(-0.98, 1.0, 600)
    c_crit = 2.0 * np.sqrt(2.0 * (1.0 + D_grid)) / (3.0 + D_grid)

    # Shade 2-branch vs 3-branch regions
    ax1.fill_between(D_grid, 0.0, c_crit, color="#E8F0FE", alpha=0.85, label="2-branch regime (L, M only)")
    ax1.fill_between(D_grid, c_crit, 1.0, color="#FDE8E8", alpha=0.85, label="3-branch regime (L, M, R active)")
    ax1.plot(D_grid, c_crit, color="#B22222", lw=2.2,
             label=r"$c_{\mathrm{crit}}(\Delta)=\frac{2\sqrt{2(1+\Delta)}}{3+\Delta}$")

    # Reference vertical lines at Delta = 0 (XY) and Delta = 1 (Heisenberg)
    ax1.axvline(0.0, color="#475569", lw=1.0, ls="--", alpha=0.7)
    ax1.axvline(1.0, color="#475569", lw=1.0, ls=":", alpha=0.7)

    # Highlight XY and Heisenberg endpoints
    c0 = 2.0 * math.sqrt(2.0) / 3.0
    ax1.scatter([0.0, 1.0], [c0, 1.0], s=55, zorder=6, color=["#00796B", "#1B365D"], edgecolor="white", lw=0.8)
    ax1.annotate(
        r"XY ($\Delta=0$)" + "\n" + r"$c_{\mathrm{crit}}=\frac{2\sqrt{2}}{3}\approx 0.9428$",
        xy=(0.0, c0), xytext=(-0.62, 0.87),
        fontsize=8.5, color="#005B4F",
        arrowprops=dict(arrowstyle="->", color="#005B4F", lw=1.0),
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#00796B", alpha=0.92, lw=0.7),
    )
    ax1.annotate(
        r"Heisenberg ($\Delta=1$)" + "\n" + r"$c_{\mathrm{crit}}=1$ (Branch R collapses)",
        xy=(1.0, 1.0), xytext=(0.12, 0.72),
        fontsize=8.5, color="#1B365D",
        arrowprops=dict(arrowstyle="->", color="#1B365D", lw=1.0),
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#1B365D", alpha=0.92, lw=0.7),
    )

    # Plot certified Pythagorean benchmark radii on [0, 1]
    bench_pts = [
        (0.0, 24 / 25), (0.25, 24 / 25), (0.5, 24 / 25),
        (0.75, 12 / 13), (1.0, 77 / 85),
    ]
    ax1.plot([p[0] for p in bench_pts], [p[1] for p in bench_pts],
             "o-", color="#1B365D", ms=4.8, lw=1.3, zorder=5,
             label=r"Certified $c_{XY}^*(\Delta)$ ($d=\frac{4}{5}$)")

    ax1.text(-0.55, 0.43, "Two-branch\n(Heisenberg-like)\nL & M", fontsize=9.0, color="#1B365D",
             ha="center", va="center", fontweight="bold")
    ax1.text(-0.80, 0.85, "Three-branch\n(easy-plane)\nL, M & R", fontsize=8.6, color="#8B1A1A",
             ha="center", va="center", fontweight="bold")

    ax1.set_xlim(-1.0, 1.06)
    ax1.set_ylim(0.25, 1.03)
    ax1.set_xlabel(r"Anisotropy parameter $\Delta$")
    ax1.set_ylabel(r"Planar Bloch radius $c = \|r_1\| = \|r_2\|$")
    ax1.set_title(r"(a) Exact Two-Qubit XXZ Phase Diagram & Collapse at $\Delta=1$")
    ax1.grid(True, ls=":", lw=0.5, alpha=0.5)
    ax1.legend(loc="lower right", frameon=True, framealpha=0.94, edgecolor="#CBD5E1")

    # --- Panel (b): 3-Branch Extremal Energy vs Product at c = 24/25 = 0.96 ---
    c_val = 24.0 / 25.0
    sc_val = 7.0 / 25.0
    ts = np.linspace(-1.0, 1.0, 500)

    e_prod = 0.5 * (1.0 - c_val * c_val * ts)
    ax2.plot(ts, e_prod, color="#475569", lw=1.6, ls="--",
             label=r"Product energy $\frac{1-c^2 t}{2}$ (all $\Delta$)")

    specs = [
        (0.0, "#00796B", r"$\Delta=0$ (XY; 3 branches L, M, R)"),
        (0.5, "#D97706", r"$\Delta=\frac{1}{2}$ (XXZ; 2 branches L, M)"),
        (1.0, "#1B365D", r"$\Delta=1$ (Heisenberg; 2 branches L, M)"),
    ]
    for D, col, lab in specs:
        ys = np.array([E_xxz_exact(D, c_val, float(t)) for t in ts])
        ax2.plot(ts, ys, color=col, lw=2.1, label=lab)
        if D == 0.0:
            ax2.fill_between(ts, e_prod, ys, color="#00796B", alpha=0.12)
            tLM = (D - (2.0 + D) * sc_val) / (1.0 + sc_val)
            tMR = (D + (2.0 + D) * sc_val) / (1.0 - sc_val)
            for tj, name, off in [(tLM, r"$t_{\mathrm{LM}}$", (-0.16, -0.24)),
                                  (tMR, r"$t_{\mathrm{MR}}$", (-0.15, 0.24))]:
                ej = E_xxz_exact(D, c_val, tj)
                ax2.scatter([tj], [ej], s=42, color="#B22222", zorder=7, edgecolor="white", lw=0.7)
                ax2.annotate(
                    name, xy=(tj, ej), xytext=(tj + off[0], ej + off[1]),
                    fontsize=9.2, color="#8B1A1A", fontweight="bold",
                    arrowprops=dict(arrowstyle="->", color="#8B1A1A", lw=0.95),
                )

    ax2.text(0.42, 0.72, r"Strict gain $\Delta_{\mathrm{XXZ}} > 0$" + "\n" + r"(shaded for $\Delta=0$)",
             fontsize=8.4, color="#005B4F", ha="center",
             bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#00796B", alpha=0.92, lw=0.7))

    ax2.set_xlim(-1.02, 1.02)
    ax2.set_ylim(0.0, 1.58)
    ax2.set_xlabel(r"Bloch angle cosine $t = \cos(2\phi) \in [-1, 1]$")
    ax2.set_ylabel(r"Extremal two-qubit energy $E^{*,\mathrm{XXZ}}_\Delta(c, t)$")
    ax2.set_title(r"(b) Three-Branch Extremal Energy at $c=\frac{24}{25}=0.96$")
    ax2.grid(True, ls=":", lw=0.5, alpha=0.5)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.94, edgecolor="#CBD5E1")

    pdf_path = os.path.join(OUT_DIR, "fig1_xxz_phase_diagram.pdf")
    png_path = os.path.join(OUT_DIR, "fig1_xxz_phase_diagram.png")
    fig.savefig(pdf_path, bbox_inches="tight")
    fig.savefig(png_path, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {pdf_path} and {png_path}")


def F2_exact(s):
    """Exact 2D O(2) Gaussian rounding correlation F_2(s) = (pi/4)*s*2F1(1/2,1/2;2;s^2)."""
    if abs(s) >= 1.0:
        return math.copysign(1.0, s)
    s2 = s * s
    ck = 1.0
    sp = 1.0
    acc = 0.0
    for k in range(60):
        acc += ck * sp
        ck *= ((2 * k + 1) ** 2) / (4.0 * (k + 1) * (k + 2))
        sp *= s2
    return (math.pi / 4.0) * s * acc


def product_ratio_exact(Delta):
    """Optimal product-state approximation ratio on the Bell triangle for H^(Delta) (vectorized)."""
    sxy_grid = np.linspace(-1.0, 0.0, 201)
    sz_grid = np.linspace(-1.0, 1.0, 101)
    F2_vals = np.array([F2_exact(float(s)) for s in sxy_grid])[:, None]
    panti_vals = (np.arccos(np.clip(sz_grid, -1.0, 1.0)) / math.pi)[None, :]

    SXY = sxy_grid[:, None]
    SZ = sz_grid[None, :]
    mask = (SZ <= 1.0 + 2.0 * SXY + 1e-12)
    esdp = 0.5 * (1.0 - 2.0 * SXY - Delta * SZ)
    valid = mask & (esdp > 1e-12)
    e_xy = np.broadcast_to(0.5 * (1.0 - F2_vals), esdp.shape)[valid]
    e_z = np.broadcast_to(0.5 * (1.0 + Delta * (2.0 * panti_vals - 1.0)), esdp.shape)[valid]
    es = esdp[valid]

    best = 0.0
    for lam in np.linspace(0.0, 0.5, 101):
        r = np.min(((1.0 - lam) * e_xy + lam * e_z) / es)
        if r > best:
            best = float(r)
    return best


def make_fig2():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.35), constrained_layout=True)

    # Exact zero-float certified 16 slabs (matching verify_m15_zero_float.py verbatim!)
    slabs_45 = [
        (0.00, 0.04, 24/25, 0.00, 0.668),
        (0.04, 0.08, 24/25, 0.00, 0.659),
        (0.08, 0.12, 24/25, 0.00, 0.651),
        (0.12, 0.16, 24/25, 0.00, 0.643),
        (0.16, 0.20, 24/25, 0.00, 0.635),
        (0.20, 0.24, 24/25, 0.00, 0.627),
        (0.24, 0.28, 24/25, 0.00, 0.619),
        (0.28, 0.32, 24/25, 0.06, 0.612),
        (0.32, 0.36, 24/25, 0.14, 0.606),
        (0.36, 0.40, 24/25, 0.22, 0.601),
        (0.40, 0.50, 24/25, 0.28, 0.592),
        (0.50, 0.60, 35/37, 0.35, 0.587),
        (0.60, 0.70, 35/37, 0.38, 0.584),
        (0.70, 0.80, 12/13, 0.40, 0.582),
        (0.80, 0.90, 12/13, 0.41, 0.579),
        (0.90, 1.00, 77/85, 0.42, 0.578),
    ]
    slabs_10 = [
        (0.00, 0.04, 260/269, 0.00, 0.674),
        (0.04, 0.08, 260/269, 0.00, 0.665),
        (0.08, 0.12, 260/269, 0.00, 0.657),
        (0.12, 0.16, 260/269, 0.00, 0.649),
        (0.16, 0.20, 260/269, 0.00, 0.641),
        (0.20, 0.24, 24/25,   0.00, 0.633),
        (0.24, 0.28, 24/25,   0.00, 0.625),
        (0.28, 0.32, 24/25,   0.04, 0.618),
        (0.32, 0.36, 24/25,   0.12, 0.612),
        (0.36, 0.40, 24/25,   0.20, 0.607),
        (0.40, 0.50, 260/269, 0.28, 0.599),
        (0.50, 0.60, 24/25,   0.34, 0.595),
        (0.60, 0.70, 35/37,   0.37, 0.594),
        (0.70, 0.80, 35/37,   0.38, 0.590),
        (0.80, 0.90, 12/13,   0.39, 0.589),
        (0.90, 1.00, 12/13,   0.40, 0.588),
    ]
    bench_D = [0.0, 0.25, 0.5, 0.75, 1.0]
    bench_45 = [0.678, 0.628, 0.600, 0.590, 0.584]
    bench_10 = [0.684, 0.634, 0.608, 0.600, 0.595]

    # Exact universal K_2 product-state barrier 2/(3 + Delta) across Delta in [0, 1]
    D_bar = np.linspace(0.0, 1.0, 401)
    y_bar = 2.0 / (3.0 + D_bar)

    # Build step arrays for slabs
    def step_xy(slabs):
        xs, ys = [], []
        for d0, d1, _, _, a in slabs:
            xs.extend([d0, d1])
            ys.extend([a, a])
        return np.array(xs), np.array(ys)

    x45, y45 = step_xy(slabs_45)
    x10, y10 = step_xy(slabs_10)

    y_bar_on_x45 = 2.0 / (3.0 + x45)
    ax1.fill_between(x45, y_bar_on_x45, y45, color="#1B365D", alpha=0.13,
                     label=r"Universal barrier break ($d=\frac{4}{5} > \frac{2}{3+\Delta}$)")

    ax1.plot(D_bar, y_bar, color="#475569", lw=1.9, ls="--",
             label=r"Universal $K_2$ product barrier $\frac{2}{3+\Delta}$")
    ax1.plot(x45, y45, color="#1B365D", lw=2.0,
             label=r"16 continuous slabs ($d=\frac{4}{5}$, uncond., $\geq 0.578$)")
    ax1.plot(x10, y10, color="#B22222", lw=1.9,
             label=r"16 continuous slabs ($d=1$, cond., $\geq 0.588$)")

    ax1.scatter(bench_D, bench_45, s=44, marker="s", color="#1B365D", zorder=6,
                edgecolor="white", lw=0.7, label=r"Exact benchmarks ($d=\frac{4}{5}$)")
    ax1.scatter(bench_D, bench_10, s=48, marker="o", color="#B22222", zorder=6,
                edgecolor="white", lw=0.7, label=r"Exact benchmarks ($d=1$)")

    ax1.annotate(
        r"$+0.084$ above $\frac{1}{2}$" + "\n" + r"product ceiling at $\Delta=1$",
        xy=(1.0, 0.584), xytext=(0.61, 0.532),
        fontsize=8.2, color="#1B365D", fontweight="bold",
        arrowprops=dict(arrowstyle="->", color="#1B365D", lw=1.0),
        bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#1B365D", alpha=0.93, lw=0.6),
    )
    ax1.annotate(
        r"XY: $0.684$ ($d=1$), $0.678$ ($d=\frac{4}{5}$) $> \frac{2}{3}$",
        xy=(0.0, 0.684), xytext=(0.13, 0.692),
        fontsize=8.1, color="#8B1A1A",
        arrowprops=dict(arrowstyle="->", color="#8B1A1A", lw=0.9),
    )

    ax1.set_xlim(-0.03, 1.04)
    ax1.set_ylim(0.48, 0.718)
    ax1.set_xlabel(r"Anisotropy parameter $\Delta \in [0, 1]$")
    ax1.set_ylabel(r"Certified approximation ratio $\alpha(\Delta)$")
    ax1.set_title(r"(a) Universal Breaking of $\frac{2}{3+\Delta}$ Across All $\Delta\in[0,1]$")
    ax1.grid(True, ls=":", lw=0.5, alpha=0.5)
    ax1.legend(loc="lower left", frameon=True, framealpha=0.95, edgecolor="#CBD5E1", fontsize=7.8)

    # --- Panel (b): Certified Two-Axis Parameter Schedule lambda(Delta) & c_XY(Delta) ---
    mids = [0.5 * (s[0] + s[1]) for s in slabs_45]
    lam45 = [s[3] for s in slabs_45]
    lam10 = [s[3] for s in slabs_10]
    cxy45 = [s[2] for s in slabs_45]
    cxy10 = [s[2] for s in slabs_10]

    ax2_r = ax2.twinx()
    ax2.axvspan(0.0, 0.28, color="#E0F2F1", alpha=0.55)
    ax2.axvline(0.28, color="#00796B", lw=1.2, ls="--")
    ax2.text(0.14, 0.16, "Pure $XY$\nschedule\n($\\lambda=0$)", fontsize=8.8, color="#005B4F",
             ha="center", va="center", fontweight="bold")
    ax2.text(0.65, 0.45, "Two-axis hybrid ($XY + Z$)",
             fontsize=8.6, color="#1B365D", ha="center", va="center", fontweight="bold")

    l1, = ax2.step([s[0] for s in slabs_45] + [1.0], lam45 + [lam45[-1]], where="post",
                   color="#1B365D", lw=2.2, label=r"$Z$-weight $\lambda(\Delta)$ ($d=\frac{4}{5}$)")
    l2, = ax2.step([s[0] for s in slabs_10] + [1.0], lam10 + [lam10[-1]], where="post",
                   color="#B22222", lw=1.8, ls="--", label=r"$Z$-weight $\lambda(\Delta)$ ($d=1$)")
    l3, = ax2_r.plot(mids, cxy45, "s-", color="#00796B", lw=1.6, ms=4.2,
                     label=r"Bloch radius $c_{XY}(\Delta)$ ($d=\frac{4}{5}$)")
    l4, = ax2_r.plot(mids, cxy10, "o:", color="#D97706", lw=1.6, ms=4.2,
                     label=r"Bloch radius $c_{XY}(\Delta)$ ($d=1$)")

    ax2.set_xlim(0.0, 1.0)
    ax2.set_ylim(-0.02, 0.49)
    ax2_r.set_ylim(0.84, 0.99)
    ax2.set_xlabel(r"Anisotropy parameter $\Delta \in [0, 1]$")
    ax2.set_ylabel(r"Axial $Z$-channel mixture weight $\lambda(\Delta)$", color="#1B365D")
    ax2_r.set_ylabel(r"Pythagorean planar Bloch radius $c_{XY}(\Delta)$", color="#00796B")
    ax2.set_title(r"(b) Certified Two-Axis Parameter Schedule Across $[0, 1]$")
    ax2.grid(True, ls=":", lw=0.5, alpha=0.5)

    lines = [l1, l2, l3, l4]
    ax2.legend(lines, [l.get_label() for l in lines],
               loc="lower right", bbox_to_anchor=(0.985, 0.02),
               frameon=True, framealpha=0.95, edgecolor="#CBD5E1", fontsize=8.0)

    pdf_path = os.path.join(OUT_DIR, "fig2_xxz_approx_curve.pdf")
    png_path = os.path.join(OUT_DIR, "fig2_xxz_approx_curve.png")
    fig.savefig(pdf_path, bbox_inches="tight")
    fig.savefig(png_path, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {pdf_path} and {png_path}")


if __name__ == "__main__":
    make_fig1()
    make_fig2()
