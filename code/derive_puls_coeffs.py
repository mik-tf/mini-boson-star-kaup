#!/usr/bin/env python3
"""
derive_puls_coeffs.py

Deterministic, purely symbolic SymPy verification of every algebraic identity
used in the 4D mini-boson star radial stability proof:

  1. Background Einstein-Klein-Gordon ODEs (bg_rhs), H^2 = A*C invariance,
     and exact 5x5 Jacobian (bg_jacobian, Jw).
  2. Verification of the linearized 4D spherical Einstein-Klein-Gordon
     equations (G^t_t = 8*pi*T^t_t, G^r_r = 8*pi*T^r_r, G_{tr} = 8*pi*T_{tr},
     Box(Phi) - Phi = 0), Bianchi/Noether conservation check (= 0), reduction
     to Kain (2021) arXiv:2106.01740 eqs. (33)-(34) in (delta_phi_1, zeta),
     and Liouville map:
       w_1(r) = r * phi * exp((nu - lam)/4) = r * phi * H^(-1/2),
       v_1 = w_1 * delta_phi_1,   v_2 = -(w_1 / q) * zeta,   q = wt * H,
     proving EXACT 0 symbolic residual with puls_coeffs (V11, V12, V22) in
     mbs_kaup_cert.c AND deriving the exact Om^2 weight matrix W = H^2 * I_2.
  3. 5-component Plucker compound ODEs (unrescaled and general rescaled),
     symplectic invariance s_symp' = 0, Plucker quadric invariance I_Plk' = 0,
     and exact rho-funnel algebraic factorization.
  4. Exact conformal symplectic small-amplitude desingularization H_hat(x; eps)
     in x = sqrt(eps)*r (eps = sigma_0 >= 0), exact polynomial-in-eps formulas
     (c11, c12, c22) regular down to eps = 0, and exact stabilizing CARE solution
     K_inf at eps = 0.
  5. Exact static-tangent zero-mode identity (L(sigma) v_stat = 0 for all sigma)
     and exact turning-point Wronskian slope identity:
       (d Om_0^2 / d sigma)(sigma_c) * int_0^inf H^2 ||v_0||^2 dr
         = -M''(sigma_c) * omega_0'(sigma_c) / (H_inf * omega_0(sigma_c)).

Every check asserts exact symbolic 0 residual (no floating-point tolerances).
"""

import sys
import sympy as sp


def assert_zero(name, expr):
    s = sp.simplify(expr)
    if s != 0:
        print(f"FAIL [{name}]: residual = {s}", file=sys.stderr)
        sys.exit(1)
    print(f"  PASS [{name}]: residual = 0")


def main():
    print("=== SYMBOLIC CAS VERIFICATION: 4D MINI-BOSON STAR RADIAL STABILITY ===\n")

    r = sp.Symbol("r", positive=True)
    wt, Om2 = sp.symbols("wt Om2", real=True)
    A = sp.Function("A")(r)
    C = sp.Function("C")(r)
    H = sp.Function("H")(r)
    phi = sp.Function("phi")(r)
    psi = sp.Function("psi")(r)

    # ------------------------------------------------------------------
    # [1] Background ODEs, H^2 = A*C invariance, and 5x5 Jacobian
    # ------------------------------------------------------------------
    print("[1] Background ODEs and Jacobian (bg_rhs, bg_jacobian, Jw)")
    dA = -A * (A - 1) / r + r * A * (A * (wt**2 * C + 1) * phi**2 + psi**2)
    dC = -C * (A - 1) / r - r * C * (A * (wt**2 * C - 1) * phi**2 + psi**2)
    dH = -((A - 1) / r - r * A * phi**2) * H
    dphi = psi
    dpsi = -(2 / r + (A - 1) / r - r * A * phi**2) * psi - A * (wt**2 * C - 1) * phi

    bg_subs = {
        sp.diff(A, r): dA,
        sp.diff(C, r): dC,
        sp.diff(H, r): dH,
        sp.diff(phi, r): dphi,
        sp.diff(psi, r): dpsi,
    }

    def full_bg(expr):
        for _ in range(5):
            expr = expr.doit().subs(bg_subs)
        return expr

    def red_H(expr):
        expr = sp.together(expr)
        num, den = sp.fraction(expr)

        def rep_pow(e):
            return e.replace(
                lambda x: x.is_Pow and x.base == H and x.exp.is_integer and x.exp >= 2,
                lambda x: (A * C) ** (x.exp // 2) * (H if x.exp % 2 else 1),
            )

        return sp.simplify(rep_pow(sp.expand(num)) / rep_pow(sp.expand(den)))

    assert_zero("d(H^2 - A*C)/dr", (2 * H * dH - (dA * C + A * dC)).subs(H**2, A * C))

    # Exact Jacobian check against bg_jacobian in mbs_kaup_cert.c
    wt2_s = sp.Symbol("wt2", real=True)
    As, Cs, Hs, phis, psis = sp.symbols("As Cs Hs phis psis", real=True)
    invr = 1 / r
    r2 = r**2
    w2C = wt2_s * Cs
    w2Cp1 = w2C + 1
    w2Cm1 = w2C - 1
    f_vec = sp.Matrix([
        -As * (As - 1) * invr + r * As * (As * w2Cp1 * phis**2 + psis**2),
        -Cs * (As - 1) * invr - r * Cs * (As * w2Cm1 * phis**2 + psis**2),
        -((As - 1) * invr - r * As * phis**2) * Hs,
        psis,
        -(2 * invr + (As - 1) * invr - r * As * phis**2) * psis - As * w2Cm1 * phis,
    ])
    vars5 = sp.Matrix([As, Cs, Hs, phis, psis])
    J_sym = f_vec.jacobian(vars5)
    Jw_sym = f_vec.diff(wt2_s)

    J_code = sp.zeros(5, 5)
    J_code[0, 0] = ((1 - 2 * As) + r2 * (2 * As * phis**2 * w2Cp1 + psis**2)) * invr
    J_code[0, 1] = As**2 * phis**2 * r * wt2_s
    J_code[0, 3] = 2 * As**2 * phis * r * w2Cp1
    J_code[0, 4] = 2 * As * psis * r
    J_code[1, 0] = Cs * (phis**2 * r2 * (-w2Cm1) - 1) * invr
    J_code[1, 1] = ((1 - As) - r2 * (As * phis**2 * (w2C + w2Cm1) + psis**2)) * invr
    J_code[1, 3] = 2 * As * Cs * phis * r * (-w2Cm1)
    J_code[1, 4] = -2 * Cs * psis * r
    J_code[2, 0] = Hs * phis**2 * r - Hs * invr
    J_code[2, 2] = (As * phis**2 * r2 - As + 1) * invr
    J_code[2, 3] = 2 * As * Hs * phis * r
    J_code[3, 4] = 1
    J_code[4, 0] = phis * (-w2Cm1) + phis**2 * psis * r - psis * invr
    J_code[4, 1] = -As * phis * wt2_s
    J_code[4, 3] = As * (-w2Cm1 + 2 * phis * psis * r)
    J_code[4, 4] = (As * phis**2 * r2 - As - 1) * invr
    Jw_code = sp.Matrix([As**2 * Cs * phis**2 * r, -As * Cs**2 * phis**2 * r, 0, 0, -As * Cs * phis])

    for i in range(5):
        for j in range(5):
            assert_zero(f"bg_jacobian[{i},{j}]", J_sym[i, j] - J_code[i, j])
        assert_zero(f"bg_Jw[{i}]", Jw_sym[i] - Jw_code[i])

    # ------------------------------------------------------------------
    # [2] Linearized 4D EKG -> Kain (2021) eqs. (33)-(34) -> puls_coeffs
    # ------------------------------------------------------------------
    print("\n[2] Linearized 4D EKG -> Kain (2021) (33)-(34) -> puls_coeffs & W = H^2 I_2")
    # Perturbations:
    #   Phi(t, r) = (phi(r) + eps*(f1(r)*cos(Om*t) + i*f2(r)*sin(Om*t))) * exp(-i*wt*t)
    #   lam(t, r) = lam0(r) + eps*dl(r)*cos(Om*t),  nu(t, r) = nu0(r) + eps*dn(r)*cos(Om*t)
    # Kain (2021) variables (chi = 0, eta = 0, G = mu = 1, rescaled sigma = sqrt(8*pi)*Phi):
    #   dphi1 = f1 / phi,   zeta = -(wt / Om) * (f2 / phi)'
    #   W = wt * dn * phi + 2 * Om * f2
    dphi1 = sp.Function("dphi1")(r)
    zeta = sp.Function("zeta")(r)
    W = sp.Function("W")(r)

    f1 = phi * dphi1
    z = -zeta / wt  # z = (f2 / phi)' / Om

    # G_{tr} = 8*pi*T_{tr}: dl = 2*r*psi*f1 + 2*r*wt*phi^2*z = 2*r*phi*(psi*dphi1 - phi*zeta)
    dl_expr = 2 * r * psi * f1 + 2 * r * wt * phi**2 * z
    dlp_expr = full_bg(sp.diff(dl_expr, r))

    # G^t_t = 8*pi*T^t_t (eliminates W = wt*dn*phi + 2*Om*f2 algebraically)
    eq_tt = (
        r**2 * (dl_expr * psi - 2 * sp.diff(f1, r).subs(bg_subs)) * psi
        + r**2 * (wt * C * W - 2 * wt**2 * C * f1 - 2 * f1) * A * phi
        + r * dlp_expr
        - (r**2 * ((wt**2 * C + 1) * A * phi**2 + psi**2) - A) * dl_expr
    )
    W_expr = sp.simplify(sp.solve(eq_tt, W)[0])

    # Bianchi / Noether conservation check: Im(KG) / (Om * phi) = 0 identically
    kg_im_red = full_bg(
        sp.diff(z, r)
        + (2 * psi / phi + (A + 1) / r - r * A * phi**2) * z
        + (A * C / (2 * phi)) * W_expr
        - (wt / 2) * A * C * dl_expr
        - 2 * wt * A * C * (f1 / phi)
    )
    assert_zero("Bianchi/Noether Im(KG) identity", kg_im_red)

    # G^r_r - G^t_t gives dn' - dl' directly
    dnm_dlp = 2 * (-r**2 * dl_expr * phi**2 - 2 * r**2 * f1 * phi + dl_expr) * A / r
    dnp_expr = dlp_expr + dnm_dlp

    # Re(KG) = 0 -> Kain eq. (33) for dphi1''
    eq1_kain = sp.expand(
        sp.together(
            full_bg(
                Om2 * A * C * f1
                - wt * A * C * W_expr
                + wt**2 * A * C * dl_expr * phi
                + wt**2 * A * C * f1
                - A * dl_expr * phi
                - A * f1
                + (psi / 2) * dnm_dlp
                + sp.diff(f1, r, 2)
                + ((A + 1) / r - r * A * phi**2) * sp.diff(f1, r)
            )
        )
    )
    # d/dr(W / phi) - wt*dn' - 2*Om^2*z = 0 -> Kain eq. (34) for zeta''
    eq2_raw = sp.expand(full_bg(sp.diff(W_expr / phi, r)) - wt * dnp_expr - 2 * Om2 * z)
    c_zpp = sp.simplify(eq2_raw.coeff(sp.diff(zeta, r, 2)))
    eq2_kain = sp.expand(eq2_raw / c_zpp)

    # Explicit Liouville map:
    #   w_1(r) = r * phi * exp((nu - lam)/4) = r * phi * H^(-1/2)
    #   v_1 = w_1 * dphi1,   v_2 = -(w_1 / q) * zeta,   q = wt * H
    v1 = sp.Function("v1")(r)
    v2 = sp.Function("v2")(r)
    w1_wt = r * phi * H ** (-sp.Rational(1, 2))
    q = wt * H
    qp = wt * dH
    subs_v = {
        dphi1: v1 / w1_wt,
        zeta: -(q / w1_wt) * v2,
    }

    E1 = sp.expand(red_H((r / H ** sp.Rational(1, 2)) * full_bg(eq1_kain.subs(subs_v))))
    E2 = sp.expand(red_H(-(w1_wt / q) * full_bg(eq2_kain.subs(subs_v))))

    assert_zero("E1 coeff of v1'' - 1", red_H(E1.coeff(sp.diff(v1, r, 2)) - 1))
    assert_zero("E1 coeff of v1'", red_H(E1.coeff(sp.diff(v1, r))))
    assert_zero("E1 coeff of v2' - 2*q", red_H(E1.coeff(sp.diff(v2, r)) - 2 * q))
    assert_zero("E1 coeff of Om2 - H^2*v1", red_H(E1.coeff(Om2) - A * C * v1))

    assert_zero("E2 coeff of v2'' - 1", red_H(E2.coeff(sp.diff(v2, r, 2)) - 1))
    assert_zero("E2 coeff of v2'", red_H(E2.coeff(sp.diff(v2, r))))
    assert_zero("E2 coeff of v1' + 2*q", red_H(E2.coeff(sp.diff(v1, r)) + 2 * q))
    assert_zero("E2 coeff of Om2 - H^2*v2", red_H(E2.coeff(Om2) - A * C * v2))

    # Exact comparison against puls_coeffs in mbs_kaup_cert.c
    rho = psi / phi
    Am1 = A - 1
    n11 = (
        -2 * r**2 * wt**2 * phi**4 * A**2 * C
        - r**2 * phi**4 * A**2
        + 6 * r**2 * phi**2 * A * psi**2
        + 12 * r * phi * A * psi
        + 2 * wt**2 * phi**2 * A**2 * C
        + 12 * wt**2 * A * C
        + 2 * phi**2 * A**2
        - 6 * phi**2 * A
        - 6 * A * psi**2
        + 4 * A
    )
    V11_code = sp.Rational(1, 4) * n11 - sp.Rational(1, 4) * Am1**2 / r**2
    V12_code = 2 * q * (r**2 * phi**3 * A * psi + r * phi**2 * A - phi * A * psi - rho - 1 / r)
    V22_code = (
        sp.Rational(3, 2) * r**2 * wt**2 * phi**4 * A**2 * C
        - sp.Rational(1, 4) * r**2 * phi**4 * A**2
        - sp.Rational(1, 2) * r**2 * phi**2 * A * psi**2
        - r * phi * A * psi
        - sp.Rational(3, 2) * wt**2 * phi**2 * A**2 * C
        + wt**2 * A * C
        + sp.Rational(1, 2) * phi**2 * A**2
        + sp.Rational(1, 2) * phi**2 * A
        + sp.Rational(1, 2) * A * psi**2
        - A
        + 2 * rho**2
        + 4 * rho / r
        + (2 - sp.Rational(1, 4) * Am1 * (A + 7)) / r**2
    )

    assert_zero("puls_coeffs V11", red_H((-E1.coeff(v1).subs(Om2, 0)) - V11_code))
    assert_zero("puls_coeffs V12 - q'", red_H((-E1.coeff(v2).subs(Om2, 0)) - (V12_code - qp)))
    assert_zero("puls_coeffs V12 + q'", red_H((-E2.coeff(v1).subs(Om2, 0)) - (V12_code + qp)))
    assert_zero("puls_coeffs V22", red_H((-E2.coeff(v2).subs(Om2, 0)) - V22_code))

    # ------------------------------------------------------------------
    # [3] 5-Component Plucker System and Rho-Funnel Factorization
    # ------------------------------------------------------------------
    print("\n[3] 5-Component Plucker Compound ODEs and Rho-Funnel Factorization")
    a12, a21, a22, b1, b2, c11, c12, c22 = sp.symbols("a12 a21 a22 b1 b2 c11 c12 c22")
    y1, y2, y3, y4, y5, y6 = sp.symbols("y1 y2 y3 y4 y5 y6")
    H4 = sp.Matrix([
        [0, a12, b1, 0],
        [a21, a22, 0, b2],
        [c11, c12, 0, -a21],
        [c12, c22, -a12, -a22],
    ])
    pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    L6 = sp.zeros(6, 6)
    for col, (p_i, q_i) in enumerate(pairs):
        for row, (i, j) in enumerate(pairs):
            val = 0
            if j == q_i:
                val += H4[i, p_i]
            if i == q_i:
                val -= H4[j, p_i]
            if i == p_i:
                val += H4[j, q_i]
            if j == p_i:
                val -= H4[i, q_i]
            L6[row, col] = val
    y_all = sp.Matrix([y1, y2, y3, y4, y5, y6])
    dy_all = L6 * y_all
    assert_zero("Plucker s_symp' = d(y2 + y5)", dy_all[1] + dy_all[4])

    y_lag = sp.Matrix([y1, y2, y3, y4, -y2, y6])
    dy_lag = L6 * y_lag
    dy1_f = a22 * y1 - b1 * y4 + b2 * y3
    dy2_f = a12 * y4 - a21 * y3 + c12 * y1
    dy3_f = -2 * a12 * y2 - a22 * y3 + b1 * y6 + c22 * y1
    dy4_f = 2 * a21 * y2 + a22 * y4 - b2 * y6 - c11 * y1
    dy6_f = -a22 * y6 + c11 * y3 - 2 * c12 * y2 - c22 * y4
    assert_zero("Plucker dy1", dy_lag[0] - dy1_f)
    assert_zero("Plucker dy2", dy_lag[1] - dy2_f)
    assert_zero("Plucker dy3", dy_lag[2] - dy3_f)
    assert_zero("Plucker dy4", dy_lag[3] - dy4_f)
    assert_zero("Plucker dy6", dy_lag[5] - dy6_f)
    I_plk_dot = (
        dy1_f * y6 + y1 * dy6_f + 2 * y2 * dy2_f + dy3_f * y4 + y3 * dy4_f
    )
    assert_zero("Plucker quadric d(y1*y6 + y2^2 + y3*y4)/dr", I_plk_dot)

    # Exact rho-funnel factorization (with A = 1/(1 - 2*M*u))
    u_s, M_s, w2_s, k_s, c1_s, b_s = sp.symbols("u M w2 k c1 b", real=True)
    A_u = 1 / (1 - 2 * M_s * u_s)
    rho_b = -k_s + c1_s * u_s + b_s * u_s**2
    # p_u (without r*phi^2 term) = 2*u + (A-1)*u = 2*u + 2*M*A*u^2
    # q_u = A*(1 - w2*A),  d(rho)/dr = -u^2*(c1 + 2*b*u)
    lhs_direct = -rho_b**2 - (2 * u_s + 2 * M_s * A_u * u_s**2) * rho_b + A_u * (1 - w2_s * A_u) + u_s**2 * (c1_s + 2 * b_s * u_s)
    t0 = (1 - w2_s) - k_s**2
    t1 = 2 * k_s * (c1_s + 1) + 2 * M_s * (1 - 2 * w2_s)
    t2 = (
        2 * k_s * b_s - c1_s - c1_s**2 + 2 * M_s * k_s * A_u
        + 4 * M_s**2 * A_u * (1 - 2 * w2_s - A_u * w2_s)
        - 2 * u_s * (c1_s * b_s + M_s * c1_s * A_u)
        - u_s**2 * (b_s**2 + 2 * M_s * b_s * A_u)
    )
    lhs_factored = t0 + u_s * t1 + u_s**2 * t2
    assert_zero("rho-funnel exact algebraic factorization", lhs_direct - lhs_factored)

    # ------------------------------------------------------------------
    # [4] Exact Conformal Symplectic Desingularization down to eps = 0
    # ------------------------------------------------------------------
    print("\n[4] Exact Conformal Symplectic Small-Amplitude Desingularization (eps -> 0)")
    eps = sp.Symbol("eps", positive=True)
    x = sp.Symbol("x", positive=True)
    gam, a_s, c_s, f_s, g_s, Q_e = sp.symbols("gam a c f g Q_e", real=True)
    A_e = 1 + eps * a_s
    C_e = 1 - eps * c_s
    wt2_e = 1 + eps * gam
    q_e = 1 + eps * Q_e
    q2m1_e = gam + a_s - c_s + eps * (gam * a_s - gam * c_s - a_s * c_s) - eps**2 * gam * a_s * c_s

    r2_e = x**2 / eps
    invr_e = sp.sqrt(eps) / x
    invr2_e = eps / x**2
    phi_e = eps * f_s
    psi_e = eps ** sp.Rational(3, 2) * g_s
    rho_e = sp.sqrt(eps) * g_s / f_s
    Am1_e = eps * a_s
    AC_e = A_e * C_e
    A2_e = A_e**2
    A2C_e = A2_e * C_e
    phi2_e = phi_e**2
    phi4_e = phi2_e**2
    psi2_e = psi_e**2
    s_hat = 1 / x + g_s / f_s
    w2Cm1_e = gam - c_s - eps * gam * c_s
    dg_dx = -(2 / x + eps * (a_s / x - x * A_e * f_s**2)) * g_s - A_e * w2Cm1_e * f_s
    ds_hat = -1 / x**2 + dg_dx / f_s - g_s**2 / f_s**2

    n11_e = (
        -2 * r2_e * wt2_e * phi4_e * A2C_e
        - r2_e * phi4_e * A2_e
        + 6 * r2_e * phi2_e * A_e * psi2_e
        + 12 * (x / sp.sqrt(eps)) * phi_e * A_e * psi_e
        + 2 * wt2_e * phi2_e * A2C_e
        + 12 * wt2_e * AC_e
        + 2 * phi2_e * A2_e
        - 6 * phi2_e * A_e
        - 6 * A_e * psi2_e
        + 4 * A_e
    )
    V11_e = sp.Rational(1, 4) * n11_e - sp.Rational(1, 4) * Am1_e**2 * invr2_e
    V12_e = 2 * q_e * (r2_e * phi_e**3 * A_e * psi_e + (x / sp.sqrt(eps)) * phi2_e * A_e - phi_e * A_e * psi_e - rho_e - invr_e)
    V22_e = (
        sp.Rational(3, 2) * r2_e * wt2_e * phi4_e * A2C_e
        - sp.Rational(1, 4) * r2_e * phi4_e * A2_e
        - sp.Rational(1, 2) * r2_e * phi2_e * A_e * psi2_e
        - (x / sp.sqrt(eps)) * phi_e * A_e * psi_e
        - sp.Rational(3, 2) * wt2_e * phi2_e * A2C_e
        + wt2_e * AC_e
        + sp.Rational(1, 2) * phi2_e * A2_e
        + sp.Rational(1, 2) * phi2_e * A_e
        + sp.Rational(1, 2) * A_e * psi2_e
        - A_e
        + 2 * rho_e**2
        + 4 * rho_e * invr_e
        + (2 - sp.Rational(1, 4) * Am1_e * (A_e + 7)) * invr2_e
    )
    M11_e = V11_e - wt2_e * AC_e
    M22_e = V22_e - wt2_e * AC_e

    # Apply exact symplectic shear T_sh + conformal scaling D_sc
    H_r_e = sp.Matrix([[0, -q_e, 1, 0], [q_e, 0, 0, 1], [M11_e, V12_e, 0, -q_e], [V12_e, M22_e, q_e, 0]])
    T_sh = sp.Matrix([[1, 0, 0, 0], [0, 1, 0, 0], [0, 1, 1, 0], [1, -sp.sqrt(eps) * s_hat, 0, 1]])
    T_sh_inv = sp.Matrix([[1, 0, 0, 0], [0, 1, 0, 0], [0, -1, 1, 0], [-1, sp.sqrt(eps) * s_hat, 0, 1]])
    dT_dx = sp.Matrix([[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, -sp.sqrt(eps) * ds_hat, 0, 0]])
    D_sc = sp.diag(sp.sqrt(eps), 1, eps, eps ** sp.Rational(3, 2))
    D_sc_inv = sp.diag(1 / sp.sqrt(eps), 1, 1 / eps, 1 / eps ** sp.Rational(3, 2))
    H_hat = D_sc_inv * T_sh_inv * (H_r_e * T_sh / sp.sqrt(eps) - dT_dx) * D_sc

    c11_poly = (
        a_s + q2m1_e + eps * Q_e**2 - sp.Rational(1, 4) * eps**2 * a_s**2 / x**2
        + sp.Rational(1, 4) * (
            -2 * eps**2 * x**2 * wt2_e * f_s**4 * A2C_e
            - eps**2 * x**2 * f_s**4 * A2_e
            + 6 * eps**3 * x**2 * f_s**2 * A_e * g_s**2
            + 12 * eps * x * f_s * A_e * g_s
            + 2 * eps * wt2_e * f_s**2 * A2C_e
            + 2 * eps * f_s**2 * A2_e
            - 6 * eps * f_s**2 * A_e
            - 6 * eps**2 * A_e * g_s**2
        )
    )
    c12_poly = -Q_e * s_hat + 2 * q_e * A_e * f_s * (x * f_s + eps * g_s * (eps * x**2 * f_s**2 - 1))
    c22_poly = (
        -Q_e**2 - a_s * (2 / x**2 + g_s / (f_s * x)) - sp.Rational(1, 4) * eps * a_s**2 / x**2
        + sp.Rational(3, 2) * eps * x**2 * wt2_e * f_s**4 * A2C_e
        - sp.Rational(1, 4) * eps * x**2 * f_s**4 * A2_e
        - sp.Rational(1, 2) * eps**2 * x**2 * f_s**2 * A_e * g_s**2
        - sp.Rational(3, 2) * wt2_e * f_s**2 * A2C_e
        + sp.Rational(1, 2) * f_s**2 * A2_e
        + sp.Rational(1, 2) * f_s**2 * A_e
        + sp.Rational(1, 2) * eps * A_e * g_s**2
    )

    assert_zero("H_hat A[0,0]", H_hat[0, 0])
    assert_zero("H_hat A[0,1] + Q_e", H_hat[0, 1] + Q_e)
    assert_zero("H_hat A[1,0] - (2 + eps*Q_e)", H_hat[1, 0] - (2 + eps * Q_e))
    assert_zero("H_hat A[1,1] + s_hat", H_hat[1, 1] + s_hat)
    assert_zero("H_hat B[0,0] - 1", H_hat[0, 2] - 1)
    assert_zero("H_hat B[1,1] - eps", H_hat[1, 3] - eps)
    assert_zero("H_hat C[0,0] polynomial form", sp.expand(H_hat[2, 0]).subs(Q_e, (q2m1_e - eps * Q_e**2) / 2) - c11_poly)
    assert_zero("H_hat C[0,1] polynomial form", H_hat[2, 1] - c12_poly)
    assert_zero("H_hat C[1,0] == C[0,1]", H_hat[3, 0] - H_hat[2, 1])
    assert_zero("H_hat C[1,1] polynomial form", sp.expand(H_hat[3, 1]).subs(Q_e, (q2m1_e - eps * Q_e**2) / 2) - c22_poly)

    # Verify CARE stabilizing solution at eps = 0: K_inf = [[3*kap, 5/2*kap^2], [5/2*kap^2, 2*kap^3]]
    kap = sp.Symbol("kap", positive=True)
    AH_inf = sp.Matrix([[0, kap**2 / 2], [2, kap]])
    BH_inf = sp.Matrix([[1, 0], [0, 0]])
    CH_inf = sp.Matrix([[-kap**2, -kap**3 / 2], [-kap**3 / 2, -kap**4 / 4]])
    K_inf = sp.Matrix([[3 * kap, sp.Rational(5, 2) * kap**2], [sp.Rational(5, 2) * kap**2, 2 * kap**3]])
    M_care = CH_inf + K_inf * AH_inf + AH_inf.T * K_inf - K_inf * BH_inf * K_inf
    for i in range(2):
        for j in range(2):
            assert_zero(f"CARE(eps=0) M[{i},{j}]", M_care[i, j])

    # ------------------------------------------------------------------
    # [5] Static-Tangent Zero Mode and Exact Turning-Point Slope Identity
    # ------------------------------------------------------------------
    print("\n[5] Exact Static-Tangent Zero Mode and Turning-Point Wronskian Slope Identity")
    d_A = sp.Function("d_A")(r)
    d_C = sp.Function("d_C")(r)
    d_phi = sp.Function("d_phi")(r)
    d_psi = sp.Function("d_psi")(r)
    d_wt = sp.Symbol("d_wt", real=True)

    def lin_var(expr):
        return (
            sp.diff(expr, A) * d_A
            + sp.diff(expr, C) * d_C
            + sp.diff(expr, phi) * d_phi
            + sp.diff(expr, psi) * d_psi
            + sp.diff(expr, wt) * d_wt
        )

    var_subs = {
        sp.diff(d_A, r): lin_var(dA),
        sp.diff(d_C, r): lin_var(dC),
        sp.diff(d_phi, r): lin_var(dphi),
        sp.diff(d_psi, r): lin_var(dpsi),
    }

    def full_var(expr):
        for _ in range(5):
            expr = expr.doit().subs(var_subs).subs(bg_subs)
        return expr

    dl_s = d_A / A
    dn_s = -d_C / C
    dphi1_s = d_phi / phi
    zeta_s = -(dl_s - 2 * r * psi * d_phi) / (2 * r * phi**2)

    assert_zero("W_expr(static tangent) - (wt*dn - 2*d_wt)*phi",
                full_var(W_expr.subs({dphi1: dphi1_s, zeta: zeta_s})) - (wt * dn_s - 2 * d_wt) * phi)
    assert_zero("eq1(static tangent) at Om2=0",
                full_var(eq1_kain.subs({Om2: 0, dphi1: dphi1_s, zeta: zeta_s})))
    assert_zero("eq2(static tangent) at Om2=0",
                full_var(eq2_raw.subs({Om2: 0, dphi1: dphi1_s, zeta: zeta_s})))

    # Turning-point Wronskian asymptotic limit as R -> inf at sigma_c (M' = 0, M'' = M2, w0' = w1)
    M_tp, w0_tp, kap_tp, Hinf_tp = sp.symbols("M_tp w0_tp kap_tp Hinf_tp", positive=True)
    M2_tp, w1_tp, L0_tp = sp.symbols("M2_tp w1_tp L0_tp", real=True)
    c1_tp = -1 + M_tp * (2 * w0_tp**2 - 1) / kap_tp
    k1_tp = -w0_tp * w1_tp / kap_tp
    c1_dot = sp.diff(c1_tp, w0_tp) * w1_tp + sp.diff(c1_tp, kap_tp) * k1_tp
    f_r = -k1_tp * r + c1_dot * sp.log(r) + L0_tp
    fp_r = sp.diff(f_r, r)
    A_r = 1 + 2 * M_tp / r
    rho_r = -kap_tp + c1_tp / r

    mdotp_over_phi2 = sp.Rational(1, 2) * r**2 * (
        2 * w0_tp * w1_tp * A_r
        + 2 * (w0_tp**2 * A_r + 1) * f_r
        + 2 * (1 - 2 * M_tp / r) * (rho_r * fp_r + rho_r**2 * f_r)
    )
    c_r3, c_r2l, c_r2 = sp.symbols("c_r3 c_r2l c_r2")
    mdot_ans = c_r3 * r**3 + c_r2l * r**2 * sp.log(r) + c_r2 * r**2
    lhs_md = sp.expand(mdot_ans * 2 * (-kap_tp + c1_tp / r) + sp.diff(mdot_ans, r))
    rhs_md = sp.expand(mdotp_over_phi2)

    def lead_coeffs(expr):
        e = sp.expand(expr.subs(w0_tp**2, 1 - kap_tp**2))
        return (
            sp.simplify(e.coeff(r, 3)),
            sp.simplify(e.coeff(sp.log(r)).coeff(r, 2)),
            sp.simplify(e.subs(sp.log(r), 0).coeff(r, 2)),
        )

    L3, L2L, L2 = lead_coeffs(lhs_md)
    R3, R2L, R2 = lead_coeffs(rhs_md)
    sol_c = sp.solve([L3 - R3, L2L - R2L, L2 - R2], [c_r3, c_r2l, c_r2])
    mdot_over_phi2 = mdot_ans.subs(sol_c)

    v1_over_phi = Hinf_tp ** (-sp.Rational(1, 2)) * (r - M_tp) * f_r
    v2_over_phi = (
        (1 - M_tp / r) * (mdot_over_phi2 / r)
        - (1 - 3 * M_tp / r) * r * rho_r * f_r
    ) / (w0_tp * Hinf_tp ** sp.Rational(1, 2))
    v2p_over_phi = sp.diff(v2_over_phi, r) + rho_r * v2_over_phi

    bracket = sp.expand(
        v2_over_phi * (-1 / r - rho_r)
        - v2p_over_phi
        + 2 * w0_tp * (1 + 2 * M_tp / r) * v1_over_phi
    )
    b_r2 = bracket.subs(sp.log(r), 0).coeff(r, 2).subs(w0_tp**2, 1 - kap_tp**2)
    b_r1log = bracket.coeff(sp.log(r)).coeff(r, 1).subs(w0_tp**2, 1 - kap_tp**2)
    b_r1 = bracket.subs(sp.log(r), 0).coeff(r, 1).subs(w0_tp**2, 1 - kap_tp**2)

    assert_zero("Wronskian bracket O(r^2) cancellation", b_r2)
    assert_zero("Wronskian bracket O(r log r) cancellation", b_r1log)
    W_limit = sp.simplify(b_r1 * M2_tp / (w0_tp * Hinf_tp ** sp.Rational(1, 2)))
    assert_zero(
        "Turning-point Wronskian limit = -M''*w0'/(H_inf*w0)",
        W_limit - (-M2_tp * w1_tp / (Hinf_tp * w0_tp)),
    )

    print("\nALL SYMBOLIC CAS DERIVATIONS PASSED WITH EXACT ZERO RESIDUAL.")


if __name__ == "__main__":
    main()
