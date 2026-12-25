#!/usr/bin/env python3
"""Generate warm companion figure intro/figures/fig1_cloud_tipping.pdf."""

from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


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


def solve_profile_float(sigma0):
    """Fast rescaled floating-point ground-state shooting solver for warm illustration."""
    eps = sigma0

    def shoot(gam, x_end=9.0):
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

        sol = solve_ivp(rhs, (x0, x_end), y0, events=[ev_zero, ev_turn], rtol=1e-9, atol=1e-11, max_step=0.15)
        if len(sol.t_events[0]) > 0:
            return +1, sol
        if len(sol.t_events[1]) > 0:
            return -1, sol
        return (1 if sol.y[3, -1] < -2.0 * sol.y[2, -1] else -1), sol

    lo, hi = 0.5, 4.0
    for _ in range(42):
        mid = 0.5 * (lo + hi)
        if shoot(mid)[0] > 0:
            hi = mid
        else:
            lo = mid
    gam_star = 0.5 * (lo + hi)
    _, sol = shoot(gam_star, x_end=9.0)
    x_last = sol.t[-1]
    a_last = sol.y[0, -1]
    M_adm = 0.5 * np.sqrt(eps) * x_last * a_last / (1.0 + eps * a_last)
    return M_adm, sol.t / np.sqrt(eps), eps * sol.y[2]


def main():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.0))

    # Left: three radial scalar field profiles
    for s0, col, ls, lbl in [
        (0.08, "#2563eb", "-", "Diffuse stable star ($\\sigma_0 = 0.08$)"),
        (0.271, "#d97706", "--", "Critical Kaup star ($\\sigma_0 \\approx 0.271$)"),
        (0.38, "#dc2626", "-.", "Over-compressed star ($\\sigma_0 = 0.38$)"),
    ]:
        _, rs, phis = solve_profile_float(s0)
        # Append asymptotic tail extension out to r=18 for clean visual comparison
        if rs[-1] < 18.0:
            r_ext = np.linspace(rs[-1], 18.0, 20)
            k_approx = np.sqrt(max(0.02, 1.0 - (1.0 + 0.5 * s0) * 0.85))
            phi_ext = phis[-1] * np.exp(-k_approx * (r_ext - rs[-1]))
            rs = np.concatenate([rs, r_ext[1:]])
            phis = np.concatenate([phis, phi_ext[1:]])
        mask = rs <= 18.0
        ax1.plot(rs[mask], phis[mask], color=col, ls=ls, lw=1.8, label=lbl)

    ax1.set_xlim(0.0, 18.0)
    ax1.set_ylim(-0.01, 0.41)
    ax1.set_xlabel("Radius $r$")
    ax1.set_ylabel("Field amplitude $\\sigma(r)$")
    ax1.set_title("(a) Squeezing the quantum cloud inward")
    ax1.grid(True, alpha=0.25, lw=0.6)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.94)

    # Right: mass hill and tipping point
    sigmas = np.linspace(0.02, 0.40, 45)
    Ms = np.array([solve_profile_float(s)[0] for s in sigmas])
    ax2.axvspan(0.0, 0.271058, color="#2563eb", alpha=0.08, zorder=1)
    ax2.axvspan(0.271058, 0.405, color="#dc2626", alpha=0.08, zorder=1)
    ax2.plot(sigmas, Ms, color="#1f2937", lw=2.0, zorder=3)
    ax2.scatter([0.271058], [0.63300086], color="#d97706", edgecolor="black", s=65, zorder=5)
    ax2.axvline(0.271058, color="#b45309", lw=1.1, ls=":", zorder=2)

    ax2.text(0.135, 0.30, "Sub-Kaup branch\n0 growing linear modes\n(oscillatory)", color="#1e40af",
             ha="center", fontsize=8.0, bbox=dict(boxstyle="round,pad=0.22", fc="#eff6ff", ec="#93c5fd", lw=0.7))
    ax2.text(0.336, 0.34, "Super-Kaup branch\n1 growing linear mode\n($\\sigma_c < \\sigma_0 \\leq 0.400$)", color="#991b1b",
             ha="center", fontsize=7.6, bbox=dict(boxstyle="round,pad=0.20", fc="#fef2f2", ec="#fca5a5", lw=0.7))
    ax2.annotate(
        "Kaup mass\n$M_{\\max} \\approx 0.633$",
        xy=(0.271058, 0.633), xytext=(0.165, 0.50),
        arrowprops=dict(arrowstyle="->", color="#92400e", lw=0.9, shrinkA=0, shrinkB=5),
        fontsize=8.4, color="#78350f",
        bbox=dict(boxstyle="round,pad=0.2", fc="#fffbeb", ec="#d97706", lw=0.7)
    )

    ax2.set_xlim(0.0, 0.405)
    ax2.set_ylim(0.22, 0.68)
    ax2.set_xlabel("Central amplitude $\\sigma_0$")
    ax2.set_ylabel("Total mass $M(\\sigma_0)$")
    ax2.set_title("(b) Tipping over the Kaup mass crest")
    ax2.grid(True, alpha=0.25, lw=0.6)

    fig.tight_layout()
    out = FIG_DIR / "fig1_cloud_tipping.pdf"
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    print("Wrote", out)


if __name__ == "__main__":
    main()
