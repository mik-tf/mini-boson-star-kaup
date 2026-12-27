#!/usr/bin/env python3
"""
derive_puls_coeffs.py

Deterministic, purely symbolic SymPy verification of every algebraic identity
used in the 4D mini-boson star radial stability proof, starting directly from
the 4D spherically symmetric Einstein-Klein-Gordon metric and covariant tensors:

  1. First-principles 4D metric g_{mu nu} = diag(-e^nu, e^lam, r^2, r^2 sin^2 th),
     Christoffel symbols, Ricci tensor, Einstein tensor G_{mu nu}, complex scalar
     stress-energy tensor T_{mu nu}, and covariant Klein-Gordon equation Box(Phi)-Phi=0.
     Extracts O(eps^0) background equations (bg_rhs), H^2 = A*C invariance,
     and exact 5x5 Jacobian (bg_jacobian, Jw).
  2. Extracts O(eps^1) linearized field equations directly from G_{mu nu} = 8*pi*T_{mu nu}
     and Box(Phi) - Phi = 0 in (delta_phi_1, delta_phi_2, delta_lam, delta_nu),
     with W = (wt * delta_nu + 2 * Om * delta_phi_2) * phi = wt * delta_nu * phi + 2 * Om * f2
     (f2 = phi * delta_phi_2), verifies Bianchi/Noether conservation Im(KG) = 0,
     derives Kain (2021) reduced equations in (delta_phi_1, zeta), applies the
     explicit Liouville map:
       w_1(r) = r * phi * exp((nu - lam)/4) = r * phi * H^(-1/2),
       v_1 = w_1 * delta_phi_1,   v_2 = -(w_1 / q) * zeta,   q = wt * H,
     proving EXACT 0 symbolic residual with puls_coeffs (V11, V12, V22) in
     mbs_kaup_cert.c, deriving W = H^2 * I_2, verifying the exact Green bracket
       u^T (L w) - (L u)^T w = -d/dr (u^T p_w - p_u^T w)
                             = -d/dr (u^T w' - u'^T w + 2 u^T Q w),
     and verifying the asymptotic Omega = i*gamma dispersion relation.
  3. 5-component Plucker compound ODEs (unrescaled and general rescaled),
     symplectic invariance s_symp' = 0, Plucker quadric invariance I_Plk' = 0,
     and exact rho-funnel algebraic factorization (unrescaled and rescaled).
  4. Exact conformal symplectic small-amplitude desingularization H_hat(x; eps)
     in x = sqrt(eps)*r (eps = sigma_0 >= 0), exact polynomial-in-eps formulas
     (c11, c12, c22) regular down to eps = 0, and exact stabilizing CARE solution
     K_inf at eps = 0.
  5. Exact static-tangent zero-mode identity (L(sigma) v_stat = 0 for all sigma)
     and exact turning-point Wronskian slope identity with explicit +2 u^T Q w
     coupling and leading-term/remainder structure:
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


def derive_4d_ekg_tensors(r):
    """Compute exact 4D spherical Einstein tensor, stress-energy tensor, and KG operator
    directly from the metric g_{mu nu} = diag(-e^nu, e^lam, r^2, r^2 sin^2 th)."""
    t, th, ph = sp.symbols("t th ph", real=True)
    coords = [t, r, th, ph]
    nu = sp.Function("nu")(t, r)
    lam = sp.Function("lam")(t, r)
    Pr = sp.Function("Pr")(t, r)  # Re(sqrt(8*pi)*Phi)
    Pi = sp.Function("Pi")(t, r)  # Im(sqrt(8*pi)*Phi)

    g = sp.diag(-sp.exp(nu), sp.exp(lam), r**2, r**2 * sp.sin(th) ** 2)
    ginv = sp.diag(-sp.exp(-nu), sp.exp(-lam), 1 / r**2, 1 / (r**2 * sp.sin(th) ** 2))

    # Christoffel symbols Gamma^a_{bc}
    Gam = [[[sp.Integer(0) for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for a in range(4):
        for b in range(4):
            for c in range(b, 4):
                s = sp.Integer(0)
                for d in range(4):
                    if ginv[a, d] != 0:
                        term = (
                            sp.diff(g[d, b], coords[c])
                            + sp.diff(g[d, c], coords[b])
                            - sp.diff(g[b, c], coords[d])
                        )
                        if term != 0:
                            s += sp.Rational(1, 2) * ginv[a, d] * term
                s = sp.simplify(s)
                Gam[a][b][c] = s
                Gam[a][c][b] = s

    # Ricci tensor R_{ab}
    Ric = sp.zeros(4, 4)
    for a in range(4):
        for b in range(a, 4):
            s = sp.Integer(0)
            for c in range(4):
                s += sp.diff(Gam[c][a][b], coords[c]) - sp.diff(Gam[c][a][c], coords[b])
                for d in range(4):
                    s += Gam[c][c][d] * Gam[d][a][b] - Gam[c][b][d] * Gam[d][a][c]
            s = sp.simplify(s)
            Ric[a, b] = s
            Ric[b, a] = s

    # Ricci scalar R and Einstein tensor G_{ab}
    R_scal = sp.simplify(sum(ginv[a, a] * Ric[a, a] for a in range(4)))
    G_dn = sp.zeros(4, 4)
    for a in range(4):
        for b in range(4):
            G_dn[a, b] = sp.simplify(Ric[a, b] - sp.Rational(1, 2) * g[a, b] * R_scal)

    # Stress-energy 8*pi*T_{ab} for rescaled sigma = sqrt(8*pi)*Phi = Pr + i*Pi:
    # 8*pi*T_{ab} = 2*(d_a Pr d_b Pr + d_a Pi d_b Pi)
    #               - g_{ab}*(g^{cd}(d_c Pr d_d Pr + d_c Pi d_d Pi) + Pr^2 + Pi^2)
    grad2 = (
        ginv[0, 0] * (sp.diff(Pr, t) ** 2 + sp.diff(Pi, t) ** 2)
        + ginv[1, 1] * (sp.diff(Pr, r) ** 2 + sp.diff(Pi, r) ** 2)
        + Pr**2
        + Pi**2
    )
    T8_dn = sp.zeros(4, 4)
    for a in range(2):
        for b in range(2):
            T8_dn[a, b] = sp.simplify(
                2 * (sp.diff(Pr, coords[a]) * sp.diff(Pr, coords[b])
                     + sp.diff(Pi, coords[a]) * sp.diff(Pi, coords[b]))
                - g[a, b] * grad2
            )

    # Mixed field equations E^t_t = G^t_t - 8*pi*T^t_t, E^r_r = G^r_r - 8*pi*T^r_r, E_{tr} = G_{tr} - 8*pi*T_{tr}
    E_tt_up = sp.simplify(ginv[0, 0] * (G_dn[0, 0] - T8_dn[0, 0]))
    E_rr_up = sp.simplify(ginv[1, 1] * (G_dn[1, 1] - T8_dn[1, 1]))
    E_tr_dn = sp.simplify(G_dn[0, 1] - T8_dn[0, 1])

    # Covariant Klein-Gordon: Box(sigma) - sigma = (1/sqrt(-g)) d_a (sqrt(-g) g^{ab} d_b sigma) - sigma
    sqrt_mg = sp.exp((nu + lam) / 2) * r**2 * sp.sin(th)
    def box_minus_1(F):
        res = (
            sp.diff(sqrt_mg * ginv[0, 0] * sp.diff(F, t), t)
            + sp.diff(sqrt_mg * ginv[1, 1] * sp.diff(F, r), r)
        ) / sqrt_mg - F
        return sp.simplify(res)

    KG_r = box_minus_1(Pr)
    KG_i = box_minus_1(Pi)
    return (t, r, nu, lam, Pr, Pi), (E_tt_up, E_rr_up, E_tr_dn, KG_r, KG_i)


def main():
    print("=== SYMBOLIC CAS VERIFICATION: 4D MINI-BOSON STAR RADIAL STABILITY ===\n")

    # ------------------------------------------------------------------
    # [1] First-Principles 4D EKG Tensors -> Background ODEs & Jacobian
    # ------------------------------------------------------------------
    print("[1] First-Principles 4D EKG Tensors, Background ODEs, and Jacobian")
    r = sp.Symbol("r", positive=True)
    (t, _, nu_f, lam_f, Pr_f, Pi_f), (E_tt_up, E_rr_up, E_tr_dn, KG_r, KG_i) = derive_4d_ekg_tensors(r)

    wt, Om, Om2, eps_p = sp.symbols("wt Om Om2 eps_p", real=True)
    A = sp.Function("A")(r)
    C = sp.Function("C")(r)
    H = sp.Function("H")(r)
    phi = sp.Function("phi")(r)
    psi = sp.Function("psi")(r)
    lam0 = sp.Function("lam0")(r)
    nu0 = sp.Function("nu0")(r)
    dl = sp.Function("dl")(r)
    dn = sp.Function("dn")(r)
    dphi1 = sp.Function("dphi1")(r)
    dphi2 = sp.Function("dphi2")(r)

    # Harmonic perturbation ansatz around static equilibrium:
    #   lam(t,r) = lam0(r) + eps_p * dl(r) * cos(Om*t)
    #   nu(t,r)  = nu0(r)  + eps_p * dn(r) * cos(Om*t)
    #   sqrt(8*pi)*Phi(t,r) = exp(-i*wt*t) * phi(r) * (1 + eps_p*(dphi1*cos(Om*t) + i*dphi2*sin(Om*t)))
    c_wt = sp.cos(wt * t)
    s_wt = sp.sin(wt * t)
    c_Om = sp.cos(Om * t)
    s_Om = sp.sin(Om * t)
    re_amp = phi * (1 + eps_p * dphi1 * c_Om)
    im_amp = eps_p * phi * dphi2 * s_Om
    Pr_ans = re_amp * c_wt + im_amp * s_wt
    Pi_ans = im_amp * c_wt - re_amp * s_wt

    ans_subs = {
        nu_f: nu0 + eps_p * dn * c_Om,
        lam_f: lam0 + eps_p * dl * c_Om,
        Pr_f: Pr_ans,
        Pi_f: Pi_ans,
    }

    def fast_trig(expr):
        e = sp.expand(expr)
        e = e.subs(c_wt**2, 1 - s_wt**2)
        e = sp.expand(e)
        return e

    def expand_eps(expr):
        e = expr.subs(ans_subs).doit()
        e0 = fast_trig(e.subs(eps_p, 0))
        e1 = fast_trig(sp.diff(e, eps_p).subs(eps_p, 0))
        return e0, e1

    tt0, tt1 = expand_eps(E_tt_up)
    rr0, rr1 = expand_eps(E_rr_up)
    tr0, tr1 = expand_eps(E_tr_dn)
    kgr0, kgr1 = expand_eps(KG_r)
    kgi0, kgi1 = expand_eps(KG_i)

    # Rotate KG to the co-rotating frame e^{+i*wt*t}:
    #   KG_re_rot =  cos(wt*t)*KG_r - sin(wt*t)*KG_i
    #   KG_im_rot =  sin(wt*t)*KG_r + cos(wt*t)*KG_i
    kg_re_0 = fast_trig(c_wt * kgr0 - s_wt * kgi0)
    kg_im_0 = fast_trig(s_wt * kgr0 + c_wt * kgi0)
    kg_re_1 = fast_trig(c_wt * kgr1 - s_wt * kgi1)
    kg_im_1 = fast_trig(s_wt * kgr1 + c_wt * kgi1)

    # Background equations in rational variables A = e^lam0, C = e^{-nu0}, phi, psi = phi'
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

    # Map exp(lam0) -> A, exp(nu0) -> 1/C, lam0' -> dA/A, nu0' -> -dC/C
    metric_bg_subs = {
        sp.diff(lam0, r): dA / A,
        sp.diff(nu0, r): -dC / C,
        sp.diff(phi, r, 2): dpsi,
        sp.diff(phi, r): psi,
        sp.exp(lam0): A,
        sp.exp(-lam0): 1 / A,
        sp.exp(nu0): 1 / C,
        sp.exp(-nu0): C,
        sp.exp(lam0 - nu0): A * C,
        sp.exp(-lam0 + nu0): 1 / (A * C),
        sp.exp(lam0 + nu0): A / C,
        sp.exp(-lam0 - nu0): C / A,
    }

    def to_rational_bg(expr):
        e = sp.expand(expr)
        # First rewrite exp(a*lam0 + b*nu0) cleanly using explicit substitutions
        e = e.subs({
            sp.diff(lam0, r, 2): sp.diff(dA / A, r),
            sp.diff(nu0, r, 2): sp.diff(-dC / C, r),
            sp.diff(lam0, r): dA / A,
            sp.diff(nu0, r): -dC / C,
            sp.diff(phi, r, 2): dpsi,
            sp.diff(phi, r): psi,
        }).doit()
        for _ in range(5):
            e = e.subs(bg_subs)
        e = sp.expand_power_exp(e).subs({
            sp.exp(lam0): A,
            sp.exp(-lam0): 1 / A,
            sp.exp(nu0): 1 / C,
            sp.exp(-nu0): C,
        })
        # Catch any remaining fractional/composite exp(k*lam0 + m*nu0)
        e = e.replace(
            lambda x: x.func == sp.exp and (x.args[0].has(lam0) or x.args[0].has(nu0)),
            lambda x: A ** (sp.expand(x.args[0]).coeff(lam0))
            * C ** (-sp.expand(x.args[0]).coeff(nu0)),
        )
        return sp.simplify(e)

    assert_zero("O(eps^0) G^t_t - 8*pi*T^t_t", to_rational_bg(tt0))
    assert_zero("O(eps^0) G^r_r - 8*pi*T^r_r", to_rational_bg(rr0))
    assert_zero("O(eps^0) G_{tr} - 8*pi*T_{tr}", to_rational_bg(tr0))
    assert_zero("O(eps^0) Re(KG)", to_rational_bg(kg_re_0))
    assert_zero("O(eps^0) Im(KG)", to_rational_bg(kg_im_0))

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
    # [2] O(eps^1) Linearized 4D EKG -> Kain (2021) -> puls_coeffs & Green Bracket
    # ------------------------------------------------------------------
    print("\n[2] First-Principles Linearized 4D EKG -> Kain (2021) -> puls_coeffs & W = H^2 I_2")
    # Strip cos(Om*t) / sin(Om*t) harmonic factors from O(eps^1) field equations:
    #   E_tt_1, E_rr_1, KG_re_1 are proportional to cos(Om*t)
    #   E_tr_1, KG_im_1 are proportional to sin(Om*t)
    E_tt_1 = to_rational_bg(sp.simplify(tt1 / c_Om))
    E_rr_1 = to_rational_bg(sp.simplify(rr1 / c_Om))
    E_tr_1 = to_rational_bg(sp.simplify(tr1 / s_Om))
    KG_re_1 = to_rational_bg(sp.simplify(kg_re_1 / c_Om))
    KG_im_1 = to_rational_bg(sp.simplify(kg_im_1 / s_Om))

    # Introduce Kain's reduced variables:
    #   zeta = -(wt / Om) * dphi2'  (so dphi2' = -(Om / wt) * zeta, z = -zeta/wt = dphi2'/Om)
    #   W = (wt * dn + 2 * Om * dphi2) * phi = wt * dn * phi + 2 * Om * f2  (f2 = phi * dphi2)
    zeta = sp.Function("zeta")(r)
    W = sp.Function("W")(r)
    z = -zeta / wt

    # Solve momentum constraint E_tr_1 = 0 directly for dl!
    dl_from_tr = sp.simplify(sp.solve(E_tr_1.subs(sp.diff(dphi2, r), -(Om / wt) * zeta), dl)[0])
    dl_expected = 2 * r * phi * (psi * dphi1 - phi * zeta)
    assert_zero("G_{tr}=8*pi*T_{tr} -> dl = 2*r*phi*(psi*dphi1 - phi*zeta)", dl_from_tr - dl_expected)

    # Substitute dl = dl_from_tr and dn = (W/phi - 2*Om*dphi2)/wt into Hamiltonian constraint E_tt_1 = 0
    # and solve directly for W!
    dn_from_W = (W / phi - 2 * Om * dphi2) / wt
    E_tt_sub = full_bg(E_tt_1.subs({dl: dl_from_tr, dn: dn_from_W}).doit())
    W_expr = sp.simplify(sp.solve(E_tt_sub, W)[0])
    assert_zero("W_expr independent of dphi2", sp.diff(W_expr, dphi2))

    # Verify Bianchi / Noether conservation directly from first-principles Im(KG) = 0!
    KG_im_sub = full_bg(
        KG_im_1.subs({
            dl: dl_from_tr,
            dn: dn_from_W.subs(W, W_expr),
            sp.diff(dphi2, r, 2): sp.diff(-(Om / wt) * zeta, r),
            sp.diff(dphi2, r): -(Om / wt) * zeta,
        }).doit()
    )
    assert_zero("First-principles Bianchi/Noether Im(KG) identity", KG_im_sub)

    # Derive dn' - dl' directly from first-principles (G^r_r + G^t_t) - 8*pi*(T^r_r + T^t_t) = 0!
    dnp_sym = sp.Symbol("dnp_sym")
    E_rr_p_tt = full_bg((E_rr_1 + E_tt_1).subs({sp.diff(dn, r): dnp_sym, dl: dl_from_tr}).doit())
    dnp_expr = sp.simplify(sp.solve(E_rr_p_tt, dnp_sym)[0])
    dlp_expr = full_bg(sp.diff(dl_from_tr, r))

    # First reduced equation directly from first-principles Re(KG) = 0!
    KG_re_sub = full_bg(
        KG_re_1.subs({
            sp.diff(dn, r): dnp_expr,
            dl: dl_from_tr,
            dn: dn_from_W.subs(W, W_expr),
        }).doit()
    )
    eq1_kain = sp.expand(sp.together((A * KG_re_sub).subs(Om**2, Om2)))

    # Second reduced equation directly from d/dr(W/phi) - wt*dn' - 2*Om^2*z = 0
    # (identity obtained by differentiating W/phi = wt*dn + 2*Om*dphi2 and substituting dphi2' = Om*z)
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

    # Exact Green bracket identity for L u = -(u' + Q u)' + Q^T (u' + Q u) + (V - Q^T Q) u:
    #   u^T (L w) - (L u)^T w = -d/dr (u^T p_w - p_u^T w)
    #                         = -d/dr (u^T w' - u'^T w + 2 u^T Q w)
    u1_g, u2_g = sp.Function("u1_g")(r), sp.Function("u2_g")(r)
    w1_g, w2_g = sp.Function("w1_g")(r), sp.Function("w2_g")(r)
    qg = sp.Function("qg")(r)
    v11g, v12g, v22g = sp.Function("v11g")(r), sp.Function("v12g")(r), sp.Function("v22g")(r)
    Q_g = sp.Matrix([[0, qg], [-qg, 0]])
    V_g = sp.Matrix([[v11g, v12g], [v12g, v22g]])
    u_g = sp.Matrix([u1_g, u2_g])
    w_g = sp.Matrix([w1_g, w2_g])
    pu_g = sp.diff(u_g, r) + Q_g * u_g
    pw_g = sp.diff(w_g, r) + Q_g * w_g
    Lu_g = -sp.diff(pu_g, r) + Q_g.T * pu_g + (V_g - Q_g.T * Q_g) * u_g
    Lw_g = -sp.diff(pw_g, r) + Q_g.T * pw_g + (V_g - Q_g.T * Q_g) * w_g
    br_mom = (u_g.T * pw_g - pu_g.T * w_g)[0, 0]
    br_der = (u_g.T * sp.diff(w_g, r) - sp.diff(u_g, r).T * w_g + 2 * u_g.T * Q_g * w_g)[0, 0]
    assert_zero("Green bracket momentum vs derivative+2u^TQw", br_mom - br_der)
    assert_zero("Green identity u^T Lw - (Lu)^T w + d/dr(bracket)", (u_g.T * Lw_g - Lu_g.T * w_g)[0, 0] + sp.diff(br_der, r))

    # Asymptotic coordinate Omega = i*gamma dispersion relation (confirms Re(mu) > sqrt(kap^2 + (gamma*H_inf)^2) > kappa)
    mu_d, w0_d, gam_d, Hinf_d, kap_d = sp.symbols("mu_d w0_d gam_d Hinf_d kap_d", positive=True)
    # Asymptotic system (r -> inf, H -> H_inf, q -> w0 = wt*H_inf, coordinate Omega = i*gam_d -> -Om^2 H_inf^2 = (gam_d*H_inf)^2):
    #   v'' + 2 Q_0 v' - V_0 v = (gam_d * H_inf)^2 v, where Q_0 = [[0, w0],[-w0, 0]],
    #   V_0 = [[1 + 3*w0^2, 2*w0*kap], [2*w0*kap, 1 - w0^2]]
    gam_phys = gam_d * Hinf_d
    M_disp = sp.Matrix([
        [mu_d**2 - (1 + 3 * w0_d**2) - gam_phys**2, -2 * w0_d * mu_d - 2 * w0_d * kap_d],
        [2 * w0_d * mu_d - 2 * w0_d * kap_d, mu_d**2 - (1 - w0_d**2) - gam_phys**2],
    ])
    disp_det = sp.expand(M_disp.det().subs(kap_d**2, 1 - w0_d**2))
    disp_kg = sp.expand(
        (mu_d**2 - (1 - (w0_d + sp.I * gam_phys) ** 2))
        * (mu_d**2 - (1 - (w0_d - sp.I * gam_phys) ** 2))
    )
    assert_zero("Asymptotic Om=i*gam dispersion == KG factors (with H_inf)", disp_det - disp_kg)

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
    # Using the exact Green bracket u^T w' - u'^T w + 2 u^T Q w (with u = v_0, w = dot{v}^{stat}),
    # where m1'/phi^2 and m1/phi^2 are matched through r^3, r^2*log(r), r^2 with O(r*log(r)) remainder,
    # giving O(log(r)) remainder in v2/phi and ODE-derived v2'/phi after dividing by r,
    # and O(R^{-1} log R) remainder after multiplying by dot{v}_2 * phi = M2 / (w0 * sqrt(H_inf) * R) * (1 + O(1/R)).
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
    # Compute v2'/phi directly via ODE identities (m1' = mdotp, phi' = rho*phi, rho' = -c1/r^2 + O(r^-3)):
    mdot_p_lead = sp.expand(mdotp_over_phi2)
    v2p_from_ode = (
        (1 - M_tp / r) * (mdot_p_lead / r - (1 / r + rho_r) * mdot_over_phi2 / r)
        - (1 - 3 * M_tp / r) * (rho_r * f_r + r * (-c1_tp / r**2) * f_r + r * rho_r * (fp_r + rho_r * f_r))
    ) / (w0_tp * Hinf_tp ** sp.Rational(1, 2))
    # Verify ODE-derived v2'/phi agrees with formal differentiation through O(r) (remainder O(log r))
    v2p_formal = sp.diff(v2_over_phi, r) + rho_r * v2_over_phi
    v2p_diff = sp.expand(v2p_from_ode - v2p_formal)
    assert_zero("ODE v2'/phi vs formal O(r^2) diff", v2p_diff.subs(sp.log(r), 0).coeff(r, 2).subs(w0_tp**2, 1 - kap_tp**2))
    assert_zero("ODE v2'/phi vs formal O(r log r) diff", v2p_diff.coeff(sp.log(r)).coeff(r, 1).subs(w0_tp**2, 1 - kap_tp**2))
    assert_zero("ODE v2'/phi vs formal O(r) diff", v2p_diff.subs(sp.log(r), 0).coeff(r, 1).subs(w0_tp**2, 1 - kap_tp**2))

    bracket = sp.expand(
        v2_over_phi * (-1 / r - rho_r)
        - v2p_from_ode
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
