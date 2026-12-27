#!/usr/bin/env python3
"""Generate publication-grade figures for the Paper #50 manuscript from certified results.

Outputs:
  figures/fig1_kaup_mass.pdf
  figures/fig2_branch_margins.pdf
  figures/fig3_spectral_crossing.pdf
"""

import re
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle


ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
FIG_DIR = Path(__file__).resolve().parent

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 9.5,
    "axes.labelsize": 10,
    "axes.titlesize": 10.5,
    "legend.fontsize": 8.0,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.linewidth": 0.8,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


def solve_boson_star_float(sigma0):
    """Fast rescaled floating-point shooting solver (for background illustration only)."""
    eps = sigma0

    def shoot(gam):
        def rhs(x, y):
            a, c, f, g = y
            A = 1.0 + eps * a
            C = 1.0 - eps * c
            wt2C = (1.0 + eps * gam) * C
            w2Cm1 = gam - c - eps * gam * c
            if x < 1e-8:
                return [0.0, 0.0, g, -A * w2Cm1 * f / 3.0]
            da = -a * A / x + x * A * (A * (wt2C + 1.0) * f**2 + eps * g**2)
            dc = a * C / x + eps * x * C * (A * w2Cm1 * f**2 + g**2)
            df = g
            dg = -(2.0 / x + eps * (a / x - x * A * f**2)) * g - A * w2Cm1 * f
            return [da, dc, df, dg]

        x0 = 1e-4
        g2 = -gam / 6.0
        a2 = (2.0 + eps * gam) / 3.0
        c2 = gam / 3.0
        y0 = [a2 * x0**2, c2 * x0**2, 1.0 + g2 * x0**2, 2.0 * g2 * x0]

        def ev_zero(x, y):
            return y[2]
        ev_zero.terminal = True
        ev_zero.direction = -1

        def ev_turn(x, y):
            return y[3]
        ev_turn.terminal = True
        ev_turn.direction = 1

        sol = solve_ivp(rhs, (x0, 9.0), y0, events=[ev_zero, ev_turn], rtol=1e-9, atol=1e-11, max_step=0.15)
        if len(sol.t_events[0]) > 0:
            return +1, sol  # crossed zero -> gam too high
        if len(sol.t_events[1]) > 0:
            return -1, sol  # turned up -> gam too low
        return (1 if sol.y[3, -1] < -2.0 * sol.y[2, -1] else -1), sol

    lo, hi = 0.5, 4.0
    for _ in range(42):
        mid = 0.5 * (lo + hi)
        if shoot(mid)[0] > 0:
            hi = mid
        else:
            lo = mid
    gam_star = 0.5 * (lo + hi)
    _, sol = shoot(gam_star)
    x_last = sol.t[-1]
    a_last = sol.y[0, -1]
    M_adm = 0.5 * np.sqrt(eps) * x_last * a_last / (1.0 + eps * a_last)
    return M_adm, np.sqrt(1.0 + eps * gam_star)


def parse_branch_results(path):
    pat = re.compile(
        r"task\[(\d+)\]\s+\[([0-9.]+),\s*([0-9.]+)\]\s+\((sub-Kaup|super-Kaup)\s*,\s*modes=(\d+),\s*X\*=([0-9.]+)\):\s+PASS\s+\|\s+leaves=(\d+)\s+\|\s+min eig\(R\+K\)>=([0-9.]+)\s+min eig\(Mtail\)>=([0-9.]+)"
    )
    rows = []
    for line in path.read_text().splitlines():
        m = pat.search(line)
        if m:
            rows.append({
                "id": int(m.group(1)),
                "lo": float(m.group(2)),
                "hi": float(m.group(3)),
                "branch": m.group(4),
                "modes": int(m.group(5)),
                "X_star": float(m.group(6)),
                "leaves": int(m.group(7)),
                "rk": float(m.group(8)),
                "mtail": float(m.group(9)),
            })
    rows.sort(key=lambda r: r["id"])
    return rows


def parse_kaup_point_checks(path):
    pat = re.compile(
        r"sigma0=([0-9.]+)\s+\(R\*=(\d+)\):\s+PASS\s+\|\s+modes=(\d+)\s+\|\s+M=\[([0-9.]+),\s*([0-9.]+)\]\s+\|\s+w0=\[([0-9.]+),\s*([0-9.]+)\]\s+\|\s+r_z=(none|\[([0-9.]+),\s*([0-9.]+)\])"
    )
    pts = []
    for line in path.read_text().splitlines():
        m = pat.search(line)
        if m:
            rz = None if m.group(8) == "none" else (float(m.group(9)), float(m.group(10)))
            pts.append({
                "sigma0": float(m.group(1)),
                "R_star": float(m.group(2)),
                "modes": int(m.group(3)),
                "M_lo": float(m.group(4)),
                "M_hi": float(m.group(5)),
                "w0_lo": float(m.group(6)),
                "w0_hi": float(m.group(7)),
                "rz": rz,
            })
    return pts


def make_fig1(pts):
    sigmas = np.concatenate([
        np.linspace(0.015, 0.24, 30),
        np.linspace(0.245, 0.30, 14),
        np.linspace(0.31, 0.40, 14),
    ])
    Ms = np.array([solve_boson_star_float(s)[0] for s in sigmas])
    # Sanity check against certified point 0.250
    M_250, _ = solve_boson_star_float(0.250)
    assert abs(M_250 - 0.6320783) < 5e-4, f"Float sanity mismatch at 0.250: {M_250}"

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.4, 4.1), gridspec_kw={"width_ratios": [1.22, 1.0]})

    # Left panel: global curve
    ax1.axvspan(0.271038, 0.271078, color="#d97706", alpha=0.22, zorder=1)
    ax1.plot(sigmas, Ms, color="#4b5563", lw=1.5, linestyle="-", label="Float-integrated $M(\\sigma_0)$ (illustration)", zorder=2)

    sub_pts = [p for p in pts if p["modes"] == 0]
    sup_pts = [p for p in pts if p["modes"] == 1]
    sub_outer = [p for p in sub_pts if p["sigma0"] < 0.26]
    sup_outer = [p for p in sup_pts if p["sigma0"] > 0.28]
    ax1.scatter(
        [p["sigma0"] for p in sub_outer],
        [0.5 * (p["M_lo"] + p["M_hi"]) for p in sub_outer],
        color="#1d4ed8", edgecolor="white", linewidth=0.5, s=36, zorder=4,
        label="Certified $N_{<0} = 0$ (0.20, 0.25, 0.270, 0.271)"
    )
    ax1.scatter(
        [p["sigma0"] for p in sup_outer],
        [0.5 * (p["M_lo"] + p["M_hi"]) for p in sup_outer],
        color="#b91c1c", marker="s", edgecolor="white", linewidth=0.5, s=34, zorder=4,
        label="Certified $N_{<0} = 1$ (0.272, 0.30, 0.35)"
    )
    ax1.axvline(0.271058, color="#d97706", lw=1.0, ls="--", zorder=3)
    ax1.annotate(
        "Kaup window $[\\sigma_L, \\sigma_R]$",
        xy=(0.271058, 0.63300086), xytext=(0.015, 0.618),
        arrowprops=dict(arrowstyle="->", color="#92400e", lw=0.9, shrinkA=0, shrinkB=4),
        fontsize=7.9, color="#78350f",
        bbox=dict(boxstyle="round,pad=0.22", fc="#fffbeb", ec="#d97706", alpha=0.94, lw=0.7)
    )
    ax1.set_xlim(0.0, 0.415)
    ax1.set_ylim(0.16, 0.685)
    ax1.set_xlabel("Central scalar amplitude $\\sigma_0$")
    ax1.set_ylabel("ADM mass $M(\\sigma_0)$")
    ax1.set_title("(a) Ground-state mass branch on $(0, 0.400]$")
    ax1.grid(True, alpha=0.25, lw=0.6)
    ax1.legend(loc="lower right", frameon=True, framealpha=0.95, fontsize=7.2)

    # Clean inset zoom resolving 0.270, 0.271, and 0.272 around the peak
    axins = ax1.inset_axes([0.38, 0.35, 0.44, 0.32], zorder=6)
    peak_sig = np.linspace(0.2695, 0.2725, 100)
    peak_M = 0.633000861 - 0.5 * 3.9 * (peak_sig - 0.2710584) ** 2
    axins.axvspan(0.271038, 0.271078, color="#d97706", alpha=0.24, zorder=1)
    axins.plot(peak_sig, peak_M, color="#4b5563", lw=1.2, zorder=2)
    near_sub = [p for p in sub_pts if p["sigma0"] >= 0.26]
    near_sup = [p for p in sup_pts if p["sigma0"] <= 0.28]
    axins.scatter(
        [p["sigma0"] for p in near_sub],
        [0.5 * (p["M_lo"] + p["M_hi"]) for p in near_sub],
        color="#1d4ed8", edgecolor="white", linewidth=0.5, s=30, zorder=4
    )
    axins.scatter(
        [p["sigma0"] for p in near_sup],
        [0.5 * (p["M_lo"] + p["M_hi"]) for p in near_sup],
        color="#b91c1c", marker="s", edgecolor="white", linewidth=0.5, s=28, zorder=4
    )
    axins.text(0.26992, 0.63299945, "0.270", fontsize=6.8, color="#1e40af", ha="center")
    axins.text(0.27082, 0.63300118, "0.271", fontsize=6.8, color="#1e40af", ha="right")
    axins.text(0.27208, 0.63299985, "0.272", fontsize=6.8, color="#991b1b", ha="center")
    axins.text(
        0.27105, 0.63299738, "Near-peak checks\n(illustrative curve)",
        fontsize=6.4, color="#374151", ha="center", va="bottom",
        bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.92), zorder=5
    )
    axins.set_xlim(0.2695, 0.2725)
    axins.set_ylim(0.6329972, 0.6330020)
    axins.set_xticks([0.270, 0.271, 0.272])
    axins.set_yticks([])
    axins.tick_params(labelsize=6.8)
    ax1.indicate_inset_zoom(axins, edgecolor="#92400e", alpha=0.65, lw=0.8)

    # Right panel: certified turning-point window zoom using offset Delta = (sigma0 - 0.271038)*1e6
    s_L, s_R = 0.271038, 0.271078
    M_max_lo, M_max_hi = 0.633000847, 0.633000875
    delta = np.linspace(-3.0, 43.0, 200)
    sz = s_L + delta * 1e-6
    sc_est = 0.2710584
    dc_est = (sc_est - s_L) * 1e6
    Mz_est = 0.633000861 - 0.5 * 3.9 * (sz - sc_est) ** 2

    ax2.axvspan(0.0, 40.0, color="#d97706", alpha=0.11, label="Certified window $[\\sigma_L, \\sigma_R]$", zorder=1)
    ax2.axhspan(M_max_lo, M_max_hi, color="#059669", alpha=0.20, label="Certified $M_{\\max}$ enclosure", zorder=1)
    ax2.plot(delta, Mz_est, color="#374151", lw=1.5, label="Illustrative concave profile ($M'' < 0$)", zorder=3)

    M_L_est = 0.633000861 - 0.5 * 3.9 * (s_L - sc_est) ** 2
    M_R_est = 0.633000861 - 0.5 * 3.9 * (s_R - sc_est) ** 2
    ax2.scatter([0.0, 40.0], [M_L_est, M_R_est], color=["#1d4ed8", "#b91c1c"], s=40, zorder=5)
    ax2.text(1.5, M_L_est + 2.8e-9, "$M'(\\sigma_L) > 0$", color="#1e40af", fontsize=8.3, ha="left")
    ax2.text(38.5, M_R_est + 2.8e-9, "$M'(\\sigma_R) < 0$", color="#991b1b", fontsize=8.3, ha="right")
    ax2.axvline(dc_est, color="#059669", lw=1.1, ls=":", zorder=2)
    ax2.annotate(
        "$\\sigma_c$",
        xy=(dc_est, 0.6330008615), xytext=(dc_est + 6.5, 0.6330008665),
        arrowprops=dict(arrowstyle="->", color="#065f46", lw=0.8, shrinkA=0, shrinkB=3),
        color="#065f46", fontsize=9.2, ha="left", va="center",
        bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="#059669", lw=0.5, alpha=0.92)
    )

    ax2.set_xlim(-3.0, 43.0)
    ax2.set_xticks([0, 10, 20, 30, 40])
    ax2.set_ylim(0.633000841, 0.633000881)
    ax2.set_xlabel("$(\\sigma_0 - \\sigma_L) \\times 10^6$ across $[0.271038, 0.271078]$")
    ax2.set_ylabel("ADM mass $M(\\sigma_0)$")
    ax2.set_title("(b) Turning-point window ($M'' \\in [-7.018, -0.811]$)")
    ax2.ticklabel_format(axis="both", style="plain", useOffset=False)
    ax2.grid(True, alpha=0.25, lw=0.6)
    ax2.legend(loc="lower center", frameon=True, framealpha=0.95, fontsize=7.6)

    fig.tight_layout()
    out = FIG_DIR / "fig1_kaup_mass.pdf"
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    print("Wrote", out)


def make_fig2(branch_rows):
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(9.6, 4.7), sharex=True)

    sub = [r for r in branch_rows if r["branch"] == "sub-Kaup"]
    sup = [r for r in branch_rows if r["branch"] == "super-Kaup"]

    for group, col, lbl in [
        (sub, "#1d4ed8", "Sub-Kaup $[0, 0.271038]$ ($N_{<0}=0$, 74 tasks, 1,893 leaves)"),
        (sup, "#b91c1c", "Super-Kaup $[0.271078, 0.400]$ ($N_{<0}=1$, 38 tasks, 1,511 leaves)"),
    ]:
        xs = [0.5 * (r["lo"] + r["hi"]) for r in group]
        ws = [max(r["hi"] - r["lo"], 0.0008) for r in group]
        rks = [r["rk"] for r in group]
        mts = [r["mtail"] for r in group]
        ax1.bar(xs, rks, width=ws, color=col, alpha=0.28, edgecolor=col, linewidth=0.5, label=lbl, zorder=3)
        ax2.bar(xs, mts, width=ws, color=col, alpha=0.28, edgecolor=col, linewidth=0.5, zorder=3)

    ax1.axvspan(0.271038, 0.271078, color="#d97706", alpha=0.25, zorder=2, label="Kaup window $[0.271038, 0.271078]$")
    ax2.axvspan(0.271038, 0.271078, color="#d97706", alpha=0.25, zorder=2)

    ax1.scatter([0.271058], [0.0022], color="#d97706", edgecolor="black", s=30, zorder=5)
    ax2.scatter([0.271058], [0.00187], color="#d97706", edgecolor="black", s=30, zorder=5)

    ax1.annotate(
        "Newtonian limit $\\varepsilon = 0$:\n$\\lambda_{\\min}(\\hat{R}+\\hat{K}) \\geq 0.4624$",
        xy=(0.002, 0.4624), xytext=(0.015, 3.0),
        arrowprops=dict(arrowstyle="->", color="#1e3a8a", lw=0.9, shrinkA=0, shrinkB=4),
        fontsize=8.0, color="#1e3a8a",
        bbox=dict(boxstyle="round,pad=0.22", fc="#eff6ff", ec="#3b82f6", lw=0.6)
    )
    ax1.annotate(
        "Kaup window min $\\geq 0.0022$ ($\\Lambda = +1/500$)",
        xy=(0.271058, 0.0022), xytext=(0.130, 1.25),
        arrowprops=dict(arrowstyle="->", color="#92400e", lw=0.9, shrinkA=0, shrinkB=4),
        fontsize=7.9, color="#78350f", ha="center",
        bbox=dict(boxstyle="round,pad=0.22", fc="#fffbeb", ec="#d97706", lw=0.6)
    )

    ax1.set_yscale("log")
    ax1.set_ylim(1e-3, 35.0)
    ax1.set_ylabel("$\\min\\,\\lambda_{\\min}(\\hat{R}+\\hat{K})$")
    ax1.set_title("Certified Riccati gluing and tail coercivity margins across $[0, 0.400]$ (zero gap)")
    ax1.grid(True, which="both", alpha=0.22, lw=0.5)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.95, fontsize=7.6)

    ax2.set_yscale("log")
    ax2.set_ylim(8e-4, 1.2)
    ax2.set_ylabel("$\\min\\,\\lambda_{\\min}(\\hat{M}_{\\mathrm{tail}})$")
    ax2.set_xlabel("Central scalar amplitude $\\sigma_0 = \\varepsilon$")
    ax2.grid(True, which="both", alpha=0.22, lw=0.5)
    ax2.annotate(
        "Newtonian slab $[0, 0.004]$:\n$\\lambda_{\\min}(\\hat{M}_{\\mathrm{tail}}) \\geq 0.00391$",
        xy=(0.002, 0.00391), xytext=(0.025, 0.22),
        arrowprops=dict(arrowstyle="->", color="#1e3a8a", lw=0.9, shrinkA=0, shrinkB=4),
        fontsize=8.0, color="#1e3a8a",
        bbox=dict(boxstyle="round,pad=0.22", fc="#eff6ff", ec="#3b82f6", lw=0.6)
    )
    ax2.annotate(
        "Kaup window min $\\geq 0.00187$",
        xy=(0.271058, 0.00187), xytext=(0.255, 0.24),
        arrowprops=dict(arrowstyle="->", color="#92400e", lw=0.9, shrinkA=0, shrinkB=4),
        fontsize=8.0, color="#78350f", ha="center",
        bbox=dict(boxstyle="round,pad=0.22", fc="#fffbeb", ec="#d97706", lw=0.6)
    )

    ax2.set_xlim(-0.005, 0.405)
    fig.tight_layout()
    out = FIG_DIR / "fig2_branch_margins.pdf"
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    print("Wrote", out)


def make_fig3(pts):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.4, 4.1))

    s_L, s_R = 0.271038, 0.271078
    # Left panel: Spectral isolation strip [-0.002, +0.002] across [0, 40] x 1e-6 offset
    ax1.add_patch(Rectangle((0.0, -0.0029), 40.0, 0.0009, fc="#0d9488", alpha=0.18, ec="none", zorder=1))
    ax1.add_patch(Rectangle((0.0, 0.0020), 40.0, 0.0009, fc="#d97706", alpha=0.18, ec="none", zorder=1))

    ax1.axhline(-0.002, color="#0f766e", lw=1.6, ls="-", label="Certified $\\Lambda = -1/500$: $N_{<-1/500} = 0$", zorder=3)
    ax1.axhline(+0.002, color="#b45309", lw=1.6, ls="-", label="Certified $\\Lambda = +1/500$: $N_{<+1/500} = 1$", zorder=3)
    ax1.axhline(0.0, color="#6b7280", lw=0.9, ls="--", zorder=2)

    d_grid = np.linspace(0.0, 40.0, 100)
    dc_est = (0.2710584 - s_L) * 1e6
    om2_ill = -18.0 * (d_grid - dc_est) * 1e-6
    ax1.plot(d_grid, om2_ill, color="#1d4ed8", lw=2.0, label="Unique simple $\\Omega_0^2(\\sigma_0)$ (illustration)", zorder=4)
    ax1.scatter([dc_est], [0.0], color="#dc2626", edgecolor="white", s=55, zorder=5)
    ax1.annotate(
        "Transverse zero\n$\\sigma_c \\in (\\sigma_L, \\sigma_R)$",
        xy=(dc_est, 0.0), xytext=(24.5, 0.00095),
        arrowprops=dict(arrowstyle="->", color="#991b1b", lw=0.9, shrinkA=0, shrinkB=4),
        fontsize=8.2, color="#991b1b",
        bbox=dict(boxstyle="round,pad=0.2", fc="#fef2f2", ec="#ef4444", lw=0.6)
    )
    ax1.text(20.0, 0.00242, "Higher spectrum $\\Omega_1^2 > +1/500$", ha="center", va="center", fontsize=8.3, color="#92400e")
    ax1.text(20.0, -0.00245, "Certified empty below $-1/500$", ha="center", va="center", fontsize=8.3, color="#115e59")

    ax1.set_xlim(0.0, 40.0)
    ax1.set_xticks([0, 10, 20, 30, 40])
    ax1.set_ylim(-0.0029, 0.0029)
    ax1.set_xlabel("$(\\sigma_0 - \\sigma_L) \\times 10^6$ across $[0.271038, 0.271078]$")
    ax1.set_ylabel("Spectral parameter $\\Lambda$ / $\\Omega_0^2$")
    ax1.set_title("(a) 40-slice spectral isolation ($\\Omega_0^2 \\in (-1/500, +1/500)$)")
    ax1.ticklabel_format(axis="both", style="plain", useOffset=False)
    ax1.grid(True, alpha=0.25, lw=0.6)
    ax1.legend(loc="lower left", bbox_to_anchor=(0.01, 0.16), frameon=True, framealpha=0.94, fontsize=7.6)

    # Right panel: Certified conjugate points r_z vs sigma_0
    sup = [p for p in pts if p["rz"] is not None]
    xs_sup = [p["sigma0"] for p in sup]
    ys_mid = [0.5 * (p["rz"][0] + p["rz"][1]) for p in sup]
    ys_err = [0.5 * (p["rz"][1] - p["rz"][0]) for p in sup]

    ax2.errorbar(xs_sup, ys_mid, yerr=ys_err, fmt="s", color="#b91c1c", ecolor="#7f1d1d",
                 capsize=4, markersize=6, label="Certified $\\Lambda=0$ conjugate point $r_z(\\sigma_0)$", zorder=4)
    ax2.axvspan(0.271038, 0.271078, color="#d97706", alpha=0.22, zorder=2)
    ax2.errorbar([0.271058], [9.640625], yerr=[[9.640625 - 9.5625], [9.71875 - 9.640625]],
                 fmt="o", color="#b45309", ecolor="#b45309", capsize=4, markersize=4.5, zorder=3,
                 label="Kaup window $\\Lambda=+1/500$ ($r_z \\in [9.5625, 9.71875]$)")
    ax2.axvline(0.271058, color="#059669", lw=1.1, ls="--", label="Kaup turning point $\\sigma_c$", zorder=2)

    for p in sup:
        xm = p["sigma0"]
        ym = 0.5 * (p["rz"][0] + p["rz"][1])
        if xm > 0.33:
            ax2.text(xm - 0.002, ym + 0.55, f"$r_z \\approx {ym:.2f}$", fontsize=8.0, color="#7f1d1d", ha="right")
        elif abs(xm - 0.272) < 1e-4:
            ax2.annotate(
                f"First super-Kaup check\n$r_z(0.272) \\approx {ym:.2f}$",
                xy=(xm, ym), xytext=(0.285, 13.0),
                arrowprops=dict(arrowstyle="->", color="#7f1d1d", lw=0.9, shrinkA=0, shrinkB=5),
                fontsize=8.0, color="#7f1d1d",
                bbox=dict(boxstyle="round,pad=0.2", fc="#fef2f2", ec="#fca5a5", lw=0.6)
            )
        else:
            ax2.text(xm + 0.0025, ym + 0.40, f"$r_z \\approx {ym:.2f}$", fontsize=8.0, color="#7f1d1d", ha="left")

    ax2.set_xlim(0.264, 0.362)
    ax2.set_ylim(5.5, 17.5)
    ax2.set_xlabel("Central scalar amplitude $\\sigma_0$")
    ax2.set_ylabel("Conjugate point radius $r_z$")
    ax2.set_title("(b) Super-Kaup conjugate point emergence")
    ax2.grid(True, alpha=0.25, lw=0.6)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=7.6)

    fig.tight_layout()
    out = FIG_DIR / "fig3_spectral_crossing.pdf"
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    print("Wrote", out)


def main():
    branch_rows = parse_branch_results(RESULTS / "results_branch_cert.txt")
    pts = parse_kaup_point_checks(RESULTS / "results_cert.txt")
    assert len(branch_rows) == 112, f"Expected 112 branch tasks, got {len(branch_rows)}"
    assert len(pts) == 7, f"Expected 7 point checks, got {len(pts)}"
    make_fig1(pts)
    make_fig2(branch_rows)
    make_fig3(pts)


if __name__ == "__main__":
    main()
