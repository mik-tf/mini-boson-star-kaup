/* mbs_kaup_cert.c
 *
 * Standalone zero-libm, zero-FMA, zero-hwsqrt, zero-x87 directed-rounding C99
 * interval certifier for the radial linear stability of ground-state mini-boson
 * stars across the Kaup turning point sigma_c ~ 0.27105845 (M_max ~ 0.63300086).
 *
 * Units: G = c = hbar = mu = 1, rescaled scalar field sigma = sqrt(8 pi) Phi
 * for L = -g^{ab} d_a Phi^* d_b Phi - |Phi|^2,
 * metric ds^2 = -e^nu dt^2 + e^lam dr^2 + r^2 dOmega^2.
 * State variables (purely rational + polynomial, zero transcendentals):
 *   A = e^lam,  C = e^{-nu},  H = e^{(lam-nu)/2} = sqrt(A C),  phi,  psi = phi'.
 * Unshifted gauge at origin: A(0) = C(0) = H(0) = 1, phi(0) = sigma_0, psi(0) = 0,
 * origin-gauge coordinate frequency w_tilde > 1, related to the physical asymptotic
 * frequency by omega_0 = w_tilde * sqrt(C_inf) = w_tilde * e^{-nu(inf)/2} in (0, 1).
 *
 * Linearized radial pulsation system at Omega^2 = 0 (exact self-adjoint Liouville form
 * derived from the coupled Einstein-Klein-Gordon system with u1 = delta_phi_1,
 * u2 = delta_lam - 2 r phi' delta_phi_1, Liouville rescaled v = D u):
 *   v' = p - Q v,   p' = Q^T p + (V - Q^T Q) v,
 * where Q = [[0, q], [-q, 0]], q = w_tilde H, V = V^T is symmetric.
 *
 * Certification sections:
 *   [1] Ground-state background + exponential exterior funnel + exact radial mode
 *       count (0 modes below sigma_c, 1 mode above sigma_c via Jacobi factorization,
 *       Courant-Fischer min-max, and O(1/r^2) Riccati tail trap) at 7 central
 *       amplitudes straddling sigma_c: 0.20, 0.25, 0.270, 0.271, 0.272, 0.30, 0.35.
 *   [2] Kaup turning point sigma_c certified as a unique simple zero of dM/dsigma_0
 *       with d^2 M / dsigma_0^2 < 0 on [0.271038, 0.271078] via 2-variable Jet2
 *       variational ODEs + exponential-barrier maximum-principle tail derivative bounds.
 *   [3] Seven sabotage tests verifying rejection of wrong mode counts, corrupted
 *       Riccati tail witnesses, shifted frequency brackets, broken self-adjointness,
 *       and a shifted Kaup turning-point bracket.
 *
 * Arithmetic: IEEE-754 binary64 with x86_64 MXCSR directed rounding (RC = +inf).
 * Intervals stored as [-n, h]. Zero libm, zero FMA, zero hwsqrt, zero x87.
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <stdarg.h>
#include <string.h>

/* ==================== MXCSR Directed Rounding (Zero-libm) ==================== */

static unsigned int get_mxcsr(void) {
    unsigned int m = 0;
    __asm__ volatile ("stmxcsr %0" : "=m"(m));
    return m;
}

static void set_mxcsr(unsigned int m) {
    __asm__ volatile ("ldmxcsr %0" : : "m"(m));
}

static __attribute__((noinline)) void set_round_up(void) {
    unsigned int m = get_mxcsr();
    /* Clear RC (bits 13-14), FTZ (bit 15, 0x8000), DAZ (bit 6, 0x0040); set RC = +inf */
    m = (m & ~0xE040u) | 0x4000u;
    set_mxcsr(m);
}

static __attribute__((noinline)) void set_round_near(void) {
    unsigned int m = get_mxcsr();
    m = (m & ~0xE040u); /* nearest-even, FTZ=0, DAZ=0 */
    set_mxcsr(m);
}

static int g_bad = 0;

/* ==================== Directed-Rounding Interval Arithmetic ==================== */

typedef struct { double n, h; } I; /* represents [-n, h] under RC = +inf */

static double dmax(double a, double b) { return a > b ? a : b; }
static double dmin(double a, double b) { return a < b ? a : b; }
static double dabs(double a) { return a < 0.0 ? -a : a; }

static I ipt(double x) {
    I r; r.n = -x; r.h = x;
    if (!(x <= 1e300 && x >= -1e300)) g_bad = 1;
    return r;
}

static I iiv(double a, double b) {
    I r; r.n = -a; r.h = b;
    if (!(a <= b && a >= -1e300 && b <= 1e300)) g_bad = 1;
    return r;
}

static double ilo(I a) { return -a.n; }
static double ihi(I a) { return a.h; }
static double imag(I a) { return dmax(dabs(a.n), dabs(a.h)); }
static double iwid(I a) { return a.h + a.n; }

static __attribute__((noinline)) double imid(I a) {
    double m;
    set_round_near();
    m = 0.5 * (a.h - a.n);
    set_round_up();
    return m;
}

static I iadd(I a, I b) {
    I r; r.n = a.n + b.n; r.h = a.h + b.h;
    if (!(r.n <= 1e300 && r.h <= 1e300)) g_bad = 1;
    return r;
}

static I ineg(I a) { I r; r.n = a.h; r.h = a.n; return r; }
static I isub(I a, I b) { return iadd(a, ineg(b)); }

static I imul(I a, I b) {
    I r;
    double an = a.n, ah = a.h, bn = b.n, bh = b.h;
    r.h = dmax(dmax(an * bn, ah * bh), dmax((-an) * bh, ah * (-bn)));
    r.n = dmax(dmax(an * (-bn), (-ah) * bh), dmax(an * bh, ah * bn));
    if (!(r.n <= 1e300 && r.h <= 1e300)) g_bad = 1;
    return r;
}

static I isq(I a) {
    I r;
    double l = -a.n, h = a.h;
    double m = dmax(dabs(l), dabs(h));
    double s = dmin(dabs(l), dabs(h));
    r.h = m * m;
    r.n = (l <= 0.0 && h >= 0.0) ? 0.0 : ((-s) * s);
    if (!(r.h <= 1e300)) g_bad = 1;
    return r;
}

static I iinv(I a) {
    I r;
    if (!(-a.n > 0.0 || a.h < 0.0)) {
        g_bad = 1; r.n = r.h = 1e300; return r;
    }
    r.h = 1.0 / (-a.n);
    r.n = (-1.0) / a.h;
    if (!(r.n <= 1e300 && r.h <= 1e300)) g_bad = 1;
    return r;
}

static I idiv(I a, I b) { return imul(a, iinv(b)); }
static I irat(int64_t p, int64_t q) { return idiv(ipt((double)p), ipt((double)q)); }
static I iscale(I a, double c) { return imul(a, ipt(c)); }
static I ihull(I a, I b) { I r; r.n = dmax(a.n, b.n); r.h = dmax(a.h, b.h); return r; }
static I isym(double r) { return iiv(-r, r); }
static int ipos(I a) { return (-a.n) > 0.0; }
static int ineg_s(I a) { return a.h < 0.0; }
static int iin0(I a) { return (-a.n <= 0.0) && (a.h >= 0.0); }
static int isubset(I a, I b) { return (-a.n >= -b.n) && (a.h <= b.h); }

/* Software sqrt (zero hardware sqrt, zero libm), rigorously outward-rounded */
static __attribute__((noinline)) double nsqrt_guess(double x) {
    double y;
    int k;
    set_round_near();
    if (!(x > 0.0)) { set_round_up(); return 0.0; }
    y = x > 1.0 ? x : 1.0;
    for (k = 0; k < 80; k++) {
        double z = 0.5 * (y + x / y);
        if (dabs(z - y) <= 1e-15 * z) { y = z; break; }
        y = z;
    }
    set_round_up();
    return y;
}

static I isqrt(I a) {
    I r;
    double xlo = -a.n, xhi = a.h, y, e;
    if (!(xlo >= 0.0 && xhi < 1e300)) { g_bad = 1; return ipt(0.0); }
    if (xhi == 0.0) return ipt(0.0);
    /* Upper bound: rd(y*y) = -((-y)*y) >= xhi under RC=+inf */
    y = nsqrt_guess(xhi);
    if (y <= 0.0) y = 1e-150;
    e = 1e-15 * y;
    if (e == 0.0) e = 1e-300;
    for (;;) {
        double s = -((-y) * y);
        if (s >= xhi) break;
        y = y + e;
        e = e * 2.0;
    }
    r.h = y;
    if (xlo == 0.0) { r.n = 0.0; return r; }
    /* Lower bound: ru(y*y) <= xlo */
    y = nsqrt_guess(xlo);
    e = 1e-15 * y;
    if (e == 0.0) e = 1e-300;
    for (;;) {
        if (y <= 0.0) { y = 0.0; break; }
        if (y * y <= xlo) break;
        y = -((-y) + e);
        e = e * 2.0;
    }
    r.n = -y;
    return r;
}

/* ==================== Exact Zero-libm Directed Decimal Formatter ==================== */
/* Converts binary64 x to decimal with exact outward directed rounding using multi-limb
 * integer arithmetic, with zero reliance on libc printf honoring MXCSR rounding modes. */

#define BLIMBS 72
typedef struct { uint32_t d[BLIMBS]; } BigU;

static void bu_zero(BigU *b) { int i; for (i = 0; i < BLIMBS; i++) b->d[i] = 0; }
static int bu_is_zero(const BigU *b) {
    int i; for (i = 0; i < BLIMBS; i++) if (b->d[i]) return 0;
    return 1;
}
static void bu_set_u64(BigU *b, uint64_t v) {
    bu_zero(b);
    b->d[0] = (uint32_t)(v & 0xFFFFFFFFu);
    b->d[1] = (uint32_t)(v >> 32);
}
static void bu_add_u32(BigU *b, uint32_t v) {
    uint64_t c = v;
    int i;
    for (i = 0; i < BLIMBS && c; i++) {
        uint64_t s = (uint64_t)b->d[i] + c;
        b->d[i] = (uint32_t)(s & 0xFFFFFFFFu);
        c = s >> 32;
    }
}
static void bu_mul_u32(BigU *b, uint32_t m) {
    uint64_t c = 0;
    int i;
    for (i = 0; i < BLIMBS; i++) {
        uint64_t p = (uint64_t)b->d[i] * (uint64_t)m + c;
        b->d[i] = (uint32_t)(p & 0xFFFFFFFFu);
        c = p >> 32;
    }
}
static uint32_t bu_div_u32(BigU *b, uint32_t d) {
    uint64_t rem = 0;
    int i;
    for (i = BLIMBS - 1; i >= 0; i--) {
        uint64_t cur = (rem << 32) | (uint64_t)b->d[i];
        b->d[i] = (uint32_t)(cur / (uint64_t)d);
        rem = cur % (uint64_t)d;
    }
    return (uint32_t)rem;
}
static void bu_shl(BigU *b, int bits) {
    int w = bits / 32, r = bits % 32, i;
    if (bits <= 0) return;
    if (w >= BLIMBS) { bu_zero(b); return; }
    if (w > 0) {
        for (i = BLIMBS - 1; i >= w; i--) b->d[i] = b->d[i - w];
        for (i = w - 1; i >= 0; i--) b->d[i] = 0;
    }
    if (r > 0) {
        uint32_t carry = 0;
        for (i = 0; i < BLIMBS; i++) {
            uint32_t nv = (b->d[i] << r) | carry;
            carry = b->d[i] >> (32 - r);
            b->d[i] = nv;
        }
    }
}
static int bu_shr(BigU *b, int bits) {
    int w = bits / 32, r = bits % 32, i, lost = 0;
    if (bits <= 0) return 0;
    if (w >= BLIMBS) {
        lost = !bu_is_zero(b);
        bu_zero(b);
        return lost;
    }
    for (i = 0; i < w; i++) if (b->d[i]) lost = 1;
    if (r > 0 && (b->d[w] & ((1u << r) - 1u))) lost = 1;
    if (w > 0) {
        for (i = 0; i < BLIMBS - w; i++) b->d[i] = b->d[i + w];
        for (i = BLIMBS - w; i < BLIMBS; i++) b->d[i] = 0;
    }
    if (r > 0) {
        uint32_t carry = 0;
        for (i = BLIMBS - 1; i >= 0; i--) {
            uint32_t nv = (b->d[i] >> r) | carry;
            carry = b->d[i] << (32 - r);
            b->d[i] = nv;
        }
    }
    return lost;
}
static int bu_cmp(const BigU *a, const BigU *b) {
    int i;
    for (i = BLIMBS - 1; i >= 0; i--) {
        if (a->d[i] < b->d[i]) return -1;
        if (a->d[i] > b->d[i]) return 1;
    }
    return 0;
}

static __attribute__((noinline)) void print_dec_dir(double x, int prec, int sci, int show_plus, int round_up) {
    uint64_t u = 0, mant, M;
    int neg, ebits, e, mag_up, k;
    char digs[256];
    int nd = 0;
    memcpy(&u, &x, sizeof(u));
    neg = (int)(u >> 63);
    ebits = (int)((u >> 52) & 0x7FFu);
    mant = u & ((1ULL << 52) - 1ULL);
    if (ebits == 0x7FF) { printf("NAN"); return; }
    if (ebits == 0 && mant == 0) {
        if (show_plus) putchar('+');
        putchar('0');
        if (prec > 0) {
            putchar('.');
            for (k = 0; k < prec; k++) putchar('0');
        }
        if (sci) printf("e+00");
        return;
    }
    if (ebits > 0) { M = (1ULL << 52) | mant; e = ebits - 1023 - 52; }
    else { M = mant; e = -1022 - 52; }
    mag_up = neg ? !round_up : round_up;

    if (!sci) {
        BigU B;
        int lost = 0, all_zero = 1, i;
        bu_set_u64(&B, M);
        for (k = 0; k < prec; k++) bu_mul_u32(&B, 10u);
        if (e >= 0) bu_shl(&B, e);
        else lost = bu_shr(&B, -e);
        if (mag_up && lost) bu_add_u32(&B, 1u);
        while (!bu_is_zero(&B) || nd < prec + 1) {
            digs[nd++] = (char)('0' + bu_div_u32(&B, 10u));
        }
        for (i = 0; i < nd; i++) if (digs[i] != '0') all_zero = 0;
        if (neg && !all_zero) putchar('-');
        else if (show_plus) putchar('+');
        for (i = nd - 1; i >= prec; i--) putchar(digs[i]);
        if (prec > 0) {
            putchar('.');
            for (i = prec - 1; i >= 0; i--) putchar(digs[i]);
        }
    } else {
        BigU lhs, rhs, rhs10, B;
        int exp10 = 0, shift, lost = 0, i;
        bu_set_u64(&lhs, M);
        bu_set_u64(&rhs, 1ULL);
        if (e >= 0) bu_shl(&lhs, e);
        else bu_shl(&rhs, -e);
        while (bu_cmp(&lhs, &rhs) < 0) { bu_mul_u32(&lhs, 10u); exp10--; }
        rhs10 = rhs;
        bu_mul_u32(&rhs10, 10u);
        while (bu_cmp(&lhs, &rhs10) >= 0) { rhs = rhs10; bu_mul_u32(&rhs10, 10u); exp10++; }

        shift = prec - exp10;
        bu_set_u64(&B, M);
        if (shift >= 0) {
            for (k = 0; k < shift; k++) bu_mul_u32(&B, 10u);
            if (e >= 0) bu_shl(&B, e);
            else lost = bu_shr(&B, -e);
        } else {
            if (e >= 0) bu_shl(&B, e);
            else lost = bu_shr(&B, -e);
            for (k = 0; k < -shift; k++) if (bu_div_u32(&B, 10u) != 0) lost = 1;
        }
        if (mag_up && lost) bu_add_u32(&B, 1u);
        while (!bu_is_zero(&B) || nd < prec + 1) {
            digs[nd++] = (char)('0' + bu_div_u32(&B, 10u));
        }
        if (nd > prec + 1) {
            for (i = 0; i < nd - 1; i++) digs[i] = digs[i + 1];
            nd--;
            exp10++;
        }
        if (neg) putchar('-');
        else if (show_plus) putchar('+');
        putchar(digs[nd - 1]);
        if (prec > 0) {
            putchar('.');
            for (i = nd - 2; i >= 0; i--) putchar(digs[i]);
        }
        printf("e%c%02d", exp10 >= 0 ? '+' : '-', exp10 >= 0 ? exp10 : -exp10);
    }
}

static __attribute__((noinline)) void print_iv_dir(int prec, int sci, int show_plus, I a) {
    printf("[");
    print_dec_dir(-a.n, prec, sci, show_plus, 0);
    printf(", ");
    print_dec_dir(a.h, prec, sci, show_plus, 1);
    printf("]");
}

static __attribute__((noinline)) void print_iv_hex(I a) {
    printf("[%a, %a]", -a.n, a.h);
}

/* Deterministic dyadic quantization (2^-24) for heuristic witnesses so O0 == O2 */
static __attribute__((noinline)) double to_dyadic24(double x) {
    double s = 16777216.0; /* 2^24 */
    int64_t k;
    set_round_near();
    if (x > 1e8) x = 1e8;
    if (x < -1e8) x = -1e8;
    k = (int64_t)(x * s + (x >= 0.0 ? 0.5 : -0.5));
    x = (double)k / s;
    set_round_up();
    return x;
}

/* ==================== Taylor Arithmetic (Degree P = 10) ==================== */

#define PDEG 10
#define NBG 5
#define NFULL 11 /* 5 background (A,C,H,phi,psi) + 5 Plucker (y1,y2,y3,y4,y6) + 1 symp (y2+y5) */

typedef struct { I c[PDEG + 1]; } T;

static T tzero(void) {
    T r; int k;
    for (k = 0; k <= PDEG; k++) r.c[k] = ipt(0.0);
    return r;
}

static I tmul_k(const T *a, const T *b, int k) {
    I s = ipt(0.0);
    int j;
    for (j = 0; j <= k; j++) s = iadd(s, imul(a->c[j], b->c[k - j]));
    return s;
}

static I tsq_k(const T *a, int k) {
    I s = ipt(0.0);
    int j;
    for (j = 0; j < k - j; j++) {
        I p = imul(a->c[j], a->c[k - j]);
        s = iadd(s, iadd(p, p));
    }
    if ((k & 1) == 0) s = iadd(s, isq(a->c[k >> 1]));
    return s;
}

static I tdiv_k(const T *a, const T *b, const T *q, int k) {
    I s = a->c[k];
    int j;
    for (j = 0; j < k; j++) s = isub(s, imul(q->c[j], b->c[k - j]));
    return idiv(s, b->c[0]);
}

static I teval(const T *a, int deg, I x) {
    I s = a->c[deg];
    int k;
    for (k = deg - 1; k >= 0; k--) s = iadd(imul(s, x), a->c[k]);
    return s;
}

/* ==================== 2x2 Symmetric Matrix Helpers ==================== */

typedef struct { I a, b, d; } Sym2;

static int sym2_posdef(Sym2 M, double *lam_min_lo) {
    I det = isub(imul(M.a, M.d), isq(M.b));
    I tr  = iadd(M.a, M.d);
    I diff = isub(M.a, M.d);
    I disc = iadd(isq(diff), iscale(isq(M.b), 4.0));
    I sd, lmin;
    if (!ipos(M.a) || !ipos(det)) {
        if (lam_min_lo) *lam_min_lo = -1.0;
        return 0;
    }
    sd = isqrt(disc);
    lmin = idiv(iscale(det, 2.0), iadd(tr, sd));
    if (lam_min_lo) *lam_min_lo = ilo(lmin);
    return ipos(lmin);
}

/* ==================== Background & Pulsation ODEs + Taylor Recurrences ==================== */

static void bg_rhs(I r, I wt2, const I y[NBG], I dy[NBG]) {
    I A = y[0], C = y[1], H = y[2], phi = y[3], psi = y[4];
    I invr = iinv(r);
    I phi2 = isq(phi), psi2 = isq(psi);
    I w2C = imul(wt2, C);
    I one = ipt(1.0);
    I Am1 = isub(A, one);
    I t_A = iadd(imul(A, imul(iadd(w2C, one), phi2)), psi2);
    I t_C = iadd(imul(A, imul(isub(w2C, one), phi2)), psi2);
    I hd  = isub(imul(Am1, invr), imul(r, imul(A, phi2)));

    dy[0] = iadd(imul(imul(A, ineg(Am1)), invr), imul(r, imul(A, t_A)));
    dy[1] = isub(ineg(imul(imul(C, Am1), invr)), imul(r, imul(C, t_C)));
    dy[2] = imul(ineg(hd), H);
    dy[3] = psi;
    dy[4] = isub(ineg(imul(iadd(iscale(invr, 2.0), hd), psi)),
                 imul(imul(A, isub(w2C, one)), phi));
}

static int izero_exact(I a) { return (a.n == 0.0) && (a.h == 0.0); }

static void puls_coeffs_sh(I r, I wt, const I bg[NBG], I lam_shift,
                           I *q_out, I *m11_out, I *v12_out, I *m22_out) {
    I A = bg[0], C = bg[1], H = bg[2], phi = bg[3], psi = bg[4];
    I wt2 = isq(wt);
    I r2 = isq(r), invr = iinv(r), invr2 = isq(invr);
    I A2 = isq(A), phi2 = isq(phi), phi4 = isq(phi2), psi2 = isq(psi);
    I A2C = imul(A2, C), AC = imul(A, C);
    I q = imul(wt, H);
    I q2 = isq(q);
    I lamH2 = izero_exact(lam_shift) ? ipt(0.0) : imul(lam_shift, isq(H));
    I rphi = imul(r, phi);
    I rho = idiv(psi, phi);
    I rho2 = isq(rho);
    I Am1 = isub(A, ipt(1.0));

    I n11 = ipt(0.0);
    n11 = iadd(n11, iscale(imul(r2, imul(wt2, imul(phi4, A2C))), -2.0));
    n11 = isub(n11, imul(r2, imul(phi4, A2)));
    n11 = iadd(n11, iscale(imul(r2, imul(phi2, imul(A, psi2))), 6.0));
    n11 = iadd(n11, iscale(imul(rphi, imul(A, psi)), 12.0));
    n11 = iadd(n11, iscale(imul(wt2, imul(phi2, A2C)), 2.0));
    n11 = iadd(n11, iscale(imul(wt2, AC), 12.0));
    n11 = iadd(n11, iscale(imul(phi2, A2), 2.0));
    n11 = iadd(n11, iscale(imul(phi2, A), -6.0));
    n11 = iadd(n11, iscale(imul(A, psi2), -6.0));
    n11 = iadd(n11, iscale(A, 4.0));
    I V11 = isub(iscale(n11, 0.25), iscale(imul(isq(Am1), invr2), 0.25));

    I n12 = imul(r2, imul(imul(phi2, phi), imul(A, psi)));
    n12 = iadd(n12, imul(r, imul(phi2, A)));
    n12 = isub(n12, imul(phi, imul(A, psi)));
    n12 = isub(n12, rho);
    n12 = isub(n12, invr);
    I V12 = imul(iscale(q, 2.0), n12);

    I V22 = iscale(imul(r2, imul(wt2, imul(phi4, A2C))), 1.5);
    V22 = iadd(V22, iscale(imul(r2, imul(phi4, A2)), -0.25));
    V22 = iadd(V22, iscale(imul(r2, imul(phi2, imul(A, psi2))), -0.5));
    V22 = isub(V22, imul(rphi, imul(A, psi)));
    V22 = iadd(V22, iscale(imul(wt2, imul(phi2, A2C)), -1.5));
    V22 = iadd(V22, imul(wt2, AC));
    V22 = iadd(V22, iscale(imul(phi2, A2), 0.5));
    V22 = iadd(V22, iscale(imul(phi2, A), 0.5));
    V22 = iadd(V22, iscale(imul(A, psi2), 0.5));
    V22 = isub(V22, A);
    V22 = iadd(V22, iscale(rho2, 2.0));
    V22 = iadd(V22, iscale(imul(rho, invr), 4.0));
    I cent = isub(ipt(2.0), iscale(imul(Am1, iadd(A, ipt(7.0))), 0.25));
    V22 = iadd(V22, imul(cent, invr2));

    *q_out   = q;
    *m11_out = isub(isub(V11, q2), lamH2);
    *v12_out = V12;
    *m22_out = isub(isub(V22, q2), lamH2);
}

/* Full 11-var RHS: 5 background + 5 Plucker compound coords (y1=detU, y2=R12*detU,
 * y3=R22*detU, y4=-R11*detU, y6=detP) + 1 symplectic defect s_symp = y2 + y5.
 * For true self-adjoint system (sab_v12_scale == 1.0), s_symp' = 0 identically! */
static void full_rhs(I r, I wt, const I y[NFULL], I dy[NFULL],
                     double sab_v12_scale, I lam_shift) {
    I wt2 = isq(wt);
    I q, m11, v12, m22, v12_2;
    I y1 = y[5], y2 = y[6], y3 = y[7], y4 = y[8], y6 = y[9];
    bg_rhs(r, wt2, y, dy);
    puls_coeffs_sh(r, wt, y, lam_shift, &q, &m11, &v12, &m22);
    v12_2 = iscale(v12, sab_v12_scale);
    /* y1' = y3 - y4
     * y2' = v12*y1 - q*(y3 + y4)
     * y3' = m22*y1 + 2*q*y2 + y6
     * y4' = -m11*y1 + 2*q*y2 - y6
     * y6' = -(v12 + v12_2)*y2 + m11*y3 - m22*y4
     * s_symp' = (v12 - v12_2)*y1 */
    dy[5]  = isub(y3, y4);
    dy[6]  = isub(imul(v12, y1), imul(q, iadd(y3, y4)));
    dy[7]  = iadd(imul(m22, y1), iadd(iscale(imul(q, y2), 2.0), y6));
    dy[8]  = isub(iadd(ineg(imul(m11, y1)), iscale(imul(q, y2), 2.0)), y6);
    dy[9]  = isub(iadd(ineg(imul(iadd(v12, v12_2), y2)), imul(m11, y3)), imul(m22, y4));
    dy[10] = imul(isub(v12, v12_2), y1);
}

static __attribute__((noinline)) void bg_taylor(I r0, I wt2, const I y0[NBG], T y[NBG]) {
    T tr, tinvr, tphi2, tpsi2, tw2C, tAm1, t_w2Cp1_p2, t_w2Cm1_p2;
    T t_tA, t_tC, t_rA, t_rC, t_hd, t_A_Am1, t_C_Am1, t_2invr_hd, t_Aw2Cm1;
    int k;
    I one = ipt(1.0);

    for (k = 0; k < NBG; k++) { y[k] = tzero(); y[k].c[0] = y0[k]; }
    tr = tzero(); tr.c[0] = r0; tr.c[1] = one;
    tinvr = tzero(); tinvr.c[0] = iinv(r0);
    for (k = 1; k <= PDEG; k++) tinvr.c[k] = ineg(imul(tinvr.c[k - 1], tinvr.c[0]));

    tphi2 = tpsi2 = tw2C = tAm1 = t_w2Cp1_p2 = t_w2Cm1_p2 = tzero();
    t_tA = t_tC = t_rA = t_rC = t_hd = t_A_Am1 = t_C_Am1 = t_2invr_hd = t_Aw2Cm1 = tzero();

    for (k = 0; k < PDEG; k++) {
        I inv_kp1 = irat(1, k + 1);
        tphi2.c[k] = tsq_k(&y[3], k);
        tpsi2.c[k] = tsq_k(&y[4], k);
        tw2C.c[k]  = imul(wt2, y[1].c[k]);
        tAm1.c[k]  = (k == 0) ? isub(y[0].c[0], one) : y[0].c[k];
        {
            T tp1 = tw2C, tm1 = tw2C;
            tp1.c[0] = iadd(tp1.c[0], one);
            tm1.c[0] = isub(tm1.c[0], one);
            t_w2Cp1_p2.c[k] = tmul_k(&tp1, &tphi2, k);
            t_w2Cm1_p2.c[k] = tmul_k(&tm1, &tphi2, k);
            t_Aw2Cm1.c[k]   = tmul_k(&y[0], &tm1, k);
        }
        t_tA.c[k] = iadd(tmul_k(&y[0], &t_w2Cp1_p2, k), tpsi2.c[k]);
        t_tC.c[k] = iadd(tmul_k(&y[0], &t_w2Cm1_p2, k), tpsi2.c[k]);
        t_rA.c[k] = tmul_k(&tr, &y[0], k);
        t_rC.c[k] = tmul_k(&tr, &y[1], k);
        t_hd.c[k] = isub(tmul_k(&tAm1, &tinvr, k), tmul_k(&t_rA, &tphi2, k));
        t_A_Am1.c[k] = tmul_k(&y[0], &tAm1, k);
        t_C_Am1.c[k] = tmul_k(&y[1], &tAm1, k);
        t_2invr_hd.c[k] = iadd(iscale(tinvr.c[k], 2.0), t_hd.c[k]);

        {
            I dA   = iadd(ineg(tmul_k(&t_A_Am1, &tinvr, k)), tmul_k(&t_rA, &t_tA, k));
            I dC   = isub(ineg(tmul_k(&t_C_Am1, &tinvr, k)), tmul_k(&t_rC, &t_tC, k));
            I dH   = ineg(tmul_k(&t_hd, &y[2], k));
            I dphi = y[4].c[k];
            I dpsi = isub(ineg(tmul_k(&t_2invr_hd, &y[4], k)), tmul_k(&t_Aw2Cm1, &y[3], k));
            y[0].c[k + 1] = imul(dA, inv_kp1);
            y[1].c[k + 1] = imul(dC, inv_kp1);
            y[2].c[k + 1] = imul(dH, inv_kp1);
            y[3].c[k + 1] = imul(dphi, inv_kp1);
            y[4].c[k + 1] = imul(dpsi, inv_kp1);
        }
    }
}

static __attribute__((noinline)) void full_taylor_ext(I r0, I wt, const I y0[NFULL], T y[NFULL],
                                                      double sab_v12_scale, I lam_shift, T L_out[5]) {
    I wt2 = isq(wt), one = ipt(1.0);
    T tr, tr2, tinvr, tinvr2;
    T tA2, tAC, tA2C, tphi2, tphi3, tphi4, tpsi2, trho, trho2;
    T tAm1, tAm1sq, tAp7, tcent;
    T t_rphi, t_Apsi, t_r2p4, t_r2p2, t_r2p2A, t_p2A, t_p2A2, t_p3A, t_r2p3A, t_n12;
    T tq, tq2, tH2, tV11, tm11, tV12, tV12_2, tV22, tm22;
    int k;

    bg_taylor(r0, wt2, y0, y);
    for (k = 5; k < NFULL; k++) { y[k] = tzero(); y[k].c[0] = y0[k]; }

    tr = tzero(); tr.c[0] = r0; tr.c[1] = one;
    tr2 = tzero(); tr2.c[0] = isq(r0); tr2.c[1] = iscale(r0, 2.0); tr2.c[2] = one;
    tinvr = tzero(); tinvr.c[0] = iinv(r0);
    for (k = 1; k <= PDEG; k++) tinvr.c[k] = ineg(imul(tinvr.c[k - 1], tinvr.c[0]));
    tinvr2 = tzero();
    for (k = 0; k <= PDEG; k++) tinvr2.c[k] = tsq_k(&tinvr, k);

    tA2 = tAC = tA2C = tphi2 = tphi3 = tphi4 = tpsi2 = trho = trho2 = tzero();
    tAm1 = tAm1sq = tAp7 = tcent = tzero();
    t_rphi = t_Apsi = t_r2p4 = t_r2p2 = t_r2p2A = t_p2A = t_p2A2 = t_p3A = t_r2p3A = t_n12 = tzero();
    tq = tq2 = tH2 = tV11 = tm11 = tV12 = tV12_2 = tV22 = tm22 = tzero();

    for (k = 0; k < PDEG; k++) {
        I inv_kp1 = irat(1, k + 1);
        tA2.c[k]   = tsq_k(&y[0], k);
        tAC.c[k]   = tmul_k(&y[0], &y[1], k);
        tA2C.c[k]  = tmul_k(&tA2, &y[1], k);
        tphi2.c[k] = tsq_k(&y[3], k);
        tphi3.c[k] = tmul_k(&tphi2, &y[3], k);
        tphi4.c[k] = tsq_k(&tphi2, k);
        tpsi2.c[k] = tsq_k(&y[4], k);
        trho.c[k]  = tdiv_k(&y[4], &y[3], &trho, k);
        trho2.c[k] = tsq_k(&trho, k);

        tAm1.c[k]   = (k == 0) ? isub(y[0].c[0], one) : y[0].c[k];
        tAm1sq.c[k] = tsq_k(&tAm1, k);
        tAp7.c[k]   = (k == 0) ? iadd(y[0].c[0], ipt(7.0)) : y[0].c[k];
        tcent.c[k]  = isub((k == 0 ? ipt(2.0) : ipt(0.0)), iscale(tmul_k(&tAm1, &tAp7, k), 0.25));

        t_rphi.c[k]  = tmul_k(&tr, &y[3], k);
        t_Apsi.c[k]  = tmul_k(&y[0], &y[4], k);
        t_r2p4.c[k]  = tmul_k(&tr2, &tphi4, k);
        t_r2p2.c[k]  = tmul_k(&tr2, &tphi2, k);
        t_r2p2A.c[k] = tmul_k(&t_r2p2, &y[0], k);
        t_p2A.c[k]   = tmul_k(&tphi2, &y[0], k);
        t_p2A2.c[k]  = tmul_k(&tphi2, &tA2, k);
        t_p3A.c[k]   = tmul_k(&tphi3, &y[0], k);
        t_r2p3A.c[k] = tmul_k(&tr2, &t_p3A, k);

        tq.c[k]  = imul(wt, y[2].c[k]);
        tq2.c[k] = tsq_k(&tq, k);
        tH2.c[k] = izero_exact(lam_shift) ? ipt(0.0) : imul(lam_shift, tsq_k(&y[2], k));

        {
            I s = iscale(imul(wt2, tmul_k(&t_r2p4, &tA2C, k)), -2.0);
            s = isub(s, tmul_k(&t_r2p4, &tA2, k));
            s = iadd(s, iscale(tmul_k(&t_r2p2A, &tpsi2, k), 6.0));
            s = iadd(s, iscale(tmul_k(&t_rphi, &t_Apsi, k), 12.0));
            s = iadd(s, iscale(imul(wt2, tmul_k(&tphi2, &tA2C, k)), 2.0));
            s = iadd(s, iscale(imul(wt2, tAC.c[k]), 12.0));
            s = iadd(s, iscale(t_p2A2.c[k], 2.0));
            s = iadd(s, iscale(t_p2A.c[k], -6.0));
            s = iadd(s, iscale(tmul_k(&y[0], &tpsi2, k), -6.0));
            s = iadd(s, iscale(y[0].c[k], 4.0));
            tV11.c[k] = isub(iscale(s, 0.25), iscale(tmul_k(&tAm1sq, &tinvr2, k), 0.25));
            tm11.c[k] = isub(isub(tV11.c[k], tq2.c[k]), tH2.c[k]);
        }

        {
            I s = tmul_k(&t_r2p3A, &y[4], k);
            s = iadd(s, tmul_k(&tr, &t_p2A, k));
            s = isub(s, tmul_k(&y[3], &t_Apsi, k));
            s = isub(s, trho.c[k]);
            s = isub(s, tinvr.c[k]);
            t_n12.c[k] = s;
            tV12.c[k] = iscale(tmul_k(&tq, &t_n12, k), 2.0);
            tV12_2.c[k] = iscale(tV12.c[k], sab_v12_scale);
        }

        {
            I s = iscale(imul(wt2, tmul_k(&t_r2p4, &tA2C, k)), 1.5);
            s = iadd(s, iscale(tmul_k(&t_r2p4, &tA2, k), -0.25));
            s = iadd(s, iscale(tmul_k(&t_r2p2A, &tpsi2, k), -0.5));
            s = isub(s, tmul_k(&t_rphi, &t_Apsi, k));
            s = iadd(s, iscale(imul(wt2, tmul_k(&tphi2, &tA2C, k)), -1.5));
            s = iadd(s, imul(wt2, tAC.c[k]));
            s = iadd(s, iscale(t_p2A2.c[k], 0.5));
            s = iadd(s, iscale(t_p2A.c[k], 0.5));
            s = iadd(s, iscale(tmul_k(&y[0], &tpsi2, k), 0.5));
            s = isub(s, y[0].c[k]);
            s = iadd(s, iscale(trho2.c[k], 2.0));
            s = iadd(s, iscale(tmul_k(&trho, &tinvr, k), 4.0));
            s = iadd(s, tmul_k(&tcent, &tinvr2, k));
            tV22.c[k] = s;
            tm22.c[k] = isub(isub(tV22.c[k], tq2.c[k]), tH2.c[k]);
        }

        /* Advance 5 Plucker coords + 1 symp defect to order k+1 */
        {
            I dy1 = isub(y[7].c[k], y[8].c[k]);
            I dy2 = isub(tmul_k(&tV12, &y[5], k), iadd(tmul_k(&tq, &y[7], k), tmul_k(&tq, &y[8], k)));
            I dy3 = iadd(tmul_k(&tm22, &y[5], k), iadd(iscale(tmul_k(&tq, &y[6], k), 2.0), y[9].c[k]));
            I dy4 = isub(iadd(ineg(tmul_k(&tm11, &y[5], k)), iscale(tmul_k(&tq, &y[6], k), 2.0)), y[9].c[k]);
            I dy6 = isub(iadd(ineg(iadd(tmul_k(&tV12, &y[6], k), tmul_k(&tV12_2, &y[6], k))),
                              tmul_k(&tm11, &y[7], k)), tmul_k(&tm22, &y[8], k));
            I dsy = isub(tmul_k(&tV12, &y[5], k), tmul_k(&tV12_2, &y[5], k));
            y[5].c[k + 1]  = imul(dy1, inv_kp1);
            y[6].c[k + 1]  = imul(dy2, inv_kp1);
            y[7].c[k + 1]  = imul(dy3, inv_kp1);
            y[8].c[k + 1]  = imul(dy4, inv_kp1);
            y[9].c[k + 1]  = imul(dy6, inv_kp1);
            y[10].c[k + 1] = imul(dsy, inv_kp1);
        }
    }
    if (L_out) {
        L_out[0] = tq; L_out[1] = tm11; L_out[2] = tV12; L_out[3] = tV12_2; L_out[4] = tm22;
    }
}

static void full_taylor(I r0, I wt, const I y0[NFULL], T y[NFULL],
                        double sab_v12_scale, I lam_shift) {
    full_taylor_ext(r0, wt, y0, y, sab_v12_scale, lam_shift, NULL);
}

/* ==================== Degree-4 Even Taylor Models TM4 (for Origin [0, r0]) ==================== */
/* Represents f(s) = sum_{k=0}^4 c[k] s^k + s^5 * rem for s in [0, s0]. */

typedef struct { I c[5]; I rem; } TM4;

static TM4 tm_zero(void) {
    TM4 r; int k;
    for (k = 0; k < 5; k++) r.c[k] = ipt(0.0);
    r.rem = ipt(0.0);
    return r;
}

static TM4 tm_const(I a) { TM4 r = tm_zero(); r.c[0] = a; return r; }

static TM4 tm_add(TM4 a, TM4 b) {
    TM4 r; int k;
    for (k = 0; k < 5; k++) r.c[k] = iadd(a.c[k], b.c[k]);
    r.rem = iadd(a.rem, b.rem);
    return r;
}

static TM4 tm_sub(TM4 a, TM4 b) {
    TM4 r; int k;
    for (k = 0; k < 5; k++) r.c[k] = isub(a.c[k], b.c[k]);
    r.rem = isub(a.rem, b.rem);
    return r;
}

static TM4 tm_neg(TM4 a) {
    TM4 r; int k;
    for (k = 0; k < 5; k++) r.c[k] = ineg(a.c[k]);
    r.rem = ineg(a.rem);
    return r;
}

static TM4 tm_scale(TM4 a, I s) {
    TM4 r; int k;
    for (k = 0; k < 5; k++) r.c[k] = imul(a.c[k], s);
    r.rem = imul(a.rem, s);
    return r;
}

static I tm_eval_poly(TM4 a, I s) {
    I v = a.c[4]; int k;
    for (k = 3; k >= 0; k--) v = iadd(imul(v, s), a.c[k]);
    return v;
}

static I tm_eval(TM4 a, I s) {
    I s2 = isq(s), s4 = isq(s2), s5 = imul(s4, s);
    return iadd(tm_eval_poly(a, s), imul(s5, a.rem));
}

/* Multiply two TM4s on s in [0, s0] */
static __attribute__((noinline)) TM4 tm_mul(TM4 a, TM4 b, I s0) {
    TM4 r;
    I sI = iiv(0.0, ihi(s0));
    I s2 = isq(sI), s4 = isq(s2), s5 = imul(s4, sI);
    I pa = tm_eval_poly(a, sI), pb = tm_eval_poly(b, sI);
    I tail = ipt(0.0);
    I spow = ipt(1.0);
    int k, j;
    for (k = 0; k <= 4; k++) {
        I s = ipt(0.0);
        for (j = 0; j <= k; j++) s = iadd(s, imul(a.c[j], b.c[k - j]));
        r.c[k] = s;
    }
    for (k = 5; k <= 8; k++) {
        I s = ipt(0.0);
        for (j = k - 4; j <= 4; j++) s = iadd(s, imul(a.c[j], b.c[k - j]));
        tail = iadd(tail, imul(s, spow));
        spow = imul(spow, sI);
    }
    r.rem = iadd(tail, iadd(imul(pa, b.rem), iadd(imul(pb, a.rem), imul(s5, imul(a.rem, b.rem)))));
    return r;
}

/* Multiply by s on [0, s0] */
static TM4 tm_mul_s(TM4 a, I s0) {
    TM4 r;
    I sI = iiv(0.0, ihi(s0));
    int k;
    r.c[0] = ipt(0.0);
    for (k = 1; k <= 4; k++) r.c[k] = a.c[k - 1];
    r.rem = iadd(a.c[4], imul(sI, a.rem));
    return r;
}

/* Inverse 1 / b on [0, s0] where 0 not in b([0, s0]) */
static __attribute__((noinline)) TM4 tm_inv(TM4 b, I s0) {
    TM4 q = tm_zero();
    I sI = iiv(0.0, ihi(s0));
    I b_box = tm_eval(b, sI);
    int k, j;
    q.c[0] = iinv(b.c[0]);
    for (k = 1; k <= 4; k++) {
        I s = ipt(0.0);
        for (j = 0; j < k; j++) s = iadd(s, imul(q.c[j], b.c[k - j]));
        q.c[k] = ineg(idiv(s, b.c[0]));
    }
    /* Compute exact defect 1 - P_q(s) * b(s) = -s^5 * R(s) */
    {
        TM4 qp = q; qp.rem = ipt(0.0);
        TM4 prod = tm_mul(qp, b, s0);
        /* prod.c[0] = 1 + tiny_round, prod.c[1..4] = 0 + tiny_round!
         * Note: since q.c[k] are intervals enclosing exact coefficients,
         * prod.c[0] - 1 and prod.c[1..4] contain 0; we only need exact algebraic
         * remainder: 1/b - P_q = (1 - P_q * b) / b.
         * Better: evaluate (1 - P_q*b) / b directly via exact TM4 remainder if c[0..4]
         * have zero width, OR fold rounding error of c[0..4] into c[k] safely!
         * WAIT: to be 100% rigorous even when b.c[k] are wide intervals:
         * P_q(s) * b(s) = 1 + sum_{k=0}^4 d_k s^k + s^5 * prod.rem where d_k = prod.c[k] - delta_{k,0}!
         * Since 0 in d_k, write 1/b(s) = P_q(s) + (1 - P_q(s)*b(s))/b(s).
         * Notice d_0 is NOT multiplied by s^5! So we must add -d_k / b_box into q.c[k] (or handle it cleanly).
         * Even simpler: divide by b[0] first so b0=1, and ONLY use tm_inv when d_k is absorbed:
         * Actually: 1 - P_q(s)*b(s) = -d_0 - d_1 s - d_2 s^2 - d_3 s^3 - d_4 s^4 - s^5 prod.rem.
         * Since |d_k| <= 1e-14 (or proportional to width of b.c), wait: if we absorb
         * -d_k / b_box directly into q.c[k], then:
         *   sum_{k=0}^4 (q.c[k] - d_k/b_box) s^k - s^5 * (prod.rem / b_box)
         *   contains P_q(s) + (1 - P_q(s)*b(s))/b(s) = 1/b(s) POINTWISE FOR EVERY s in [0, s0]!!
         * PROOF: For any s in [0, s0], 1/b(s) - P_q(s) = (-sum_{k=0}^4 d_k s^k - s^5 prod.rem) / b(s)
         *        = sum_{k=0}^4 (-d_k / b(s)) s^k + s^5 (-prod.rem / b(s))!
         * Since b(s) in b_box, -d_k/b(s) in -d_k/b_box for EVERY k! */
        I inv_bbox = iinv(b_box);
        for (k = 0; k <= 4; k++) {
            I dk = (k == 0) ? isub(prod.c[0], ipt(1.0)) : prod.c[k];
            q.c[k] = iadd(q.c[k], imul(ineg(dk), inv_bbox));
        }
        q.rem = imul(ineg(prod.rem), inv_bbox);
    }
    return q;
}

/* Integral operators on TM4:
 *   tm_int_s(f, c0) = c0 + int_0^r t f(t^2) dt = c0 + (1/2) int_0^s f(u) du
 *   tm_avg3(f)      = (1/r^3) int_0^r t^2 f(t^2) dt
 *   tm_avg6(f)      = (1/r^6) int_0^r t^5 f(t^2) dt
 */
static TM4 tm_int_s(TM4 f, I c0, I s0) {
    TM4 r;
    I sI = iiv(0.0, ihi(s0));
    int k;
    r.c[0] = c0;
    for (k = 1; k <= 4; k++) r.c[k] = idiv(f.c[k - 1], ipt((double)(2 * k)));
    r.rem = iadd(idiv(f.c[4], ipt(10.0)), imul(sI, idiv(f.rem, ipt(12.0))));
    return r;
}

static TM4 tm_avg3(TM4 f) {
    TM4 r; int k;
    for (k = 0; k <= 4; k++) r.c[k] = idiv(f.c[k], ipt((double)(2 * k + 3)));
    r.rem = idiv(f.rem, ipt(13.0));
    return r;
}

static TM4 tm_avg5(TM4 f) {
    TM4 r; int k;
    for (k = 0; k <= 4; k++) r.c[k] = idiv(f.c[k], ipt((double)(2 * k + 5)));
    r.rem = idiv(f.rem, ipt(15.0));
    return r;
}

/* ==================== Certified Origin Enclosure on [0, r0] ==================== */

typedef struct {
    TM4 md, A, C, H, ph, ps; /* background TM4s on [0, r0^2] */
} BgOrigin;

static int certify_bg_origin(I r0, I sigma0, I wt, BgOrigin *out, I y_end[NBG]) {
    I s0 = isq(r0), wt2 = isq(wt), one = ipt(1.0);
    TM4 md = tm_zero(), A = tm_const(one), C = tm_const(one), H = tm_const(one);
    TM4 ph = tm_const(sigma0), ps = tm_zero();
    int it, k;

    /* 6 iterations to converge exact polynomial part c[0..4] (with rem=0) */
    for (it = 0; it < 6; it++) {
        TM4 phi2 = tm_mul(ph, ph, s0);
        TM4 ps2  = tm_mul(ps, ps, s0);
        TM4 Ainv = tm_sub(tm_const(one), tm_mul_s(md, s0));
        TM4 w2C  = tm_scale(C, wt2);
        TM4 f_md = tm_add(tm_mul(tm_add(w2C, tm_const(one)), phi2, s0),
                          tm_mul_s(tm_mul(ps2, Ainv, s0), s0));
        TM4 md_n = tm_avg3(f_md);
        TM4 A_n  = tm_inv(tm_sub(tm_const(one), tm_mul_s(md_n, s0)), s0);
        TM4 bC   = tm_add(md_n, tm_add(tm_mul(tm_sub(w2C, tm_const(one)), phi2, s0),
                                       tm_mul_s(tm_mul(ps2, Ainv, s0), s0)));
        TM4 C_n  = tm_int_s(tm_neg(tm_mul(tm_mul(C, A_n, s0), bC, s0)), one, s0);
        TM4 H_n  = tm_int_s(tm_mul(tm_mul(H, A_n, s0), tm_sub(phi2, md_n), s0), one, s0);
        TM4 ph_n = tm_int_s(ps, sigma0, s0);
        TM4 f_ps = tm_add(tm_mul_s(tm_mul(tm_mul(A_n, tm_sub(md_n, phi2), s0), ps, s0), s0),
                          tm_mul(tm_mul(A_n, tm_sub(w2C, tm_const(one)), s0), ph_n, s0));
        TM4 ps_n = tm_neg(tm_avg3(f_ps));
        md = md_n; A = A_n; C = C_n; H = H_n; ph = ph_n; ps = ps_n;
        /* Keep rem = 0 during polynomial convergence; certify rem rigorously below! */
        md.rem = A.rem = C.rem = H.rem = ph.rem = ps.rem = ipt(0.0);
    }

    /* Rigorous Banach-Picard certification of the remainder on [0, s0]:
     * Fix polynomial parts md.c, A.c, C.c, H.c, ph.c, ps.c; find remainder box R
     * such that T(P + s^5 R) subset P + s^5 R (including any tiny rounding width in c[k]!).
     * To handle rounding width in c[k], fold c[k] diffs cleanly: we simply verify
     * full TM4 inclusion: for every k=0..4, isubset(new.c[k], old.c[k]) AND isubset(new.rem, old.rem)!
     */
    {
        double rad = 1e-14;
        for (k = 0; k < 5; k++) {
            md.c[k] = iadd(md.c[k], isym(rad));
            A.c[k]  = iadd(A.c[k],  isym(rad));
            C.c[k]  = iadd(C.c[k],  isym(rad));
            H.c[k]  = iadd(H.c[k],  isym(rad));
            ph.c[k] = iadd(ph.c[k], isym(rad));
            ps.c[k] = iadd(ps.c[k], isym(rad));
        }
        md.rem = A.rem = C.rem = H.rem = ph.rem = ps.rem = isym(100.0);
    }

    for (it = 0; it < 12; it++) {
        TM4 phi2 = tm_mul(ph, ph, s0);
        TM4 ps2  = tm_mul(ps, ps, s0);
        TM4 Ainv = tm_sub(tm_const(one), tm_mul_s(md, s0));
        TM4 w2C  = tm_scale(C, wt2);
        TM4 f_md = tm_add(tm_mul(tm_add(w2C, tm_const(one)), phi2, s0),
                          tm_mul_s(tm_mul(ps2, Ainv, s0), s0));
        TM4 md_n = tm_avg3(f_md);
        TM4 A_n  = tm_inv(tm_sub(tm_const(one), tm_mul_s(md, s0)), s0);
        TM4 bC   = tm_add(md, tm_add(tm_mul(tm_sub(w2C, tm_const(one)), phi2, s0),
                                     tm_mul_s(tm_mul(ps2, Ainv, s0), s0)));
        TM4 C_n  = tm_int_s(tm_neg(tm_mul(tm_mul(C, A, s0), bC, s0)), one, s0);
        TM4 H_n  = tm_int_s(tm_mul(tm_mul(H, A, s0), tm_sub(phi2, md), s0), one, s0);
        TM4 ph_n = tm_int_s(ps, sigma0, s0);
        TM4 f_ps = tm_add(tm_mul_s(tm_mul(tm_mul(A, tm_sub(md, phi2), s0), ps, s0), s0),
                          tm_mul(tm_mul(A, tm_sub(w2C, tm_const(one)), s0), ph, s0));
        TM4 ps_n = tm_neg(tm_avg3(f_ps));

        int ok = isubset(md_n.rem, md.rem) && isubset(A_n.rem, A.rem) &&
                 isubset(C_n.rem,  C.rem)  && isubset(H_n.rem, H.rem) &&
                 isubset(ph_n.rem, ph.rem) && isubset(ps_n.rem, ps.rem);
        for (k = 0; k < 5 && ok; k++) {
            ok = ok && isubset(md_n.c[k], md.c[k]) && isubset(A_n.c[k], A.c[k]) &&
                       isubset(C_n.c[k],  C.c[k])  && isubset(H_n.c[k], H.c[k]) &&
                       isubset(ph_n.c[k], ph.c[k]) && isubset(ps_n.c[k], ps.c[k]);
        }
        if (ok) {
            /* Contraction verified! Also certify phi > 0 on ALL of [0, r0]! */
            if (!ipos(tm_eval(ph_n, iiv(0.0, ihi(s0))))) return 0;
            out->md = md_n; out->A = A_n; out->C = C_n;
            out->H  = H_n;  out->ph = ph_n; out->ps = ps_n;
            y_end[0] = tm_eval(A_n, s0);
            y_end[1] = tm_eval(C_n, s0);
            y_end[2] = tm_eval(H_n, s0);
            y_end[3] = tm_eval(ph_n, s0);
            y_end[4] = imul(r0, tm_eval(ps_n, s0));
            return 1;
        }
        /* Widen slightly and retry */
        for (k = 0; k < 5; k++) {
            md.c[k] = ihull(md.c[k], iadd(md_n.c[k], isym(1e-13 + 0.5*iwid(md_n.c[k]))));
            A.c[k]  = ihull(A.c[k],  iadd(A_n.c[k],  isym(1e-13 + 0.5*iwid(A_n.c[k]))));
            C.c[k]  = ihull(C.c[k],  iadd(C_n.c[k],  isym(1e-13 + 0.5*iwid(C_n.c[k]))));
            H.c[k]  = ihull(H.c[k],  iadd(H_n.c[k],  isym(1e-13 + 0.5*iwid(H_n.c[k]))));
            ph.c[k] = ihull(ph.c[k], iadd(ph_n.c[k], isym(1e-13 + 0.5*iwid(ph_n.c[k]))));
            ps.c[k] = ihull(ps.c[k], iadd(ps_n.c[k], isym(1e-13 + 0.5*iwid(ps_n.c[k]))));
        }
        md.rem = ihull(md.rem, iscale(md_n.rem, 2.0));
        A.rem  = ihull(A.rem,  iscale(A_n.rem,  2.0));
        C.rem  = ihull(C.rem,  iscale(C_n.rem,  2.0));
        H.rem  = ihull(H.rem,  iscale(H_n.rem,  2.0));
        ph.rem = ihull(ph.rem, iscale(ph_n.rem, 2.0));
        ps.rem = ihull(ps.rem, iscale(ps_n.rem, 2.0));
    }
    return 0;
}

/* Certify Pulsation Modes 1 & 2 on [0, r0], convert to Plucker coords (y1,y2,y3,y4,y6,symp)
 * at r0, AND certify det(U(r))/r^3 > 0 on (0, r0]! */
static int certify_puls_origin(I r0, I wt, const BgOrigin *bg, I lam_shift, I y_end[NFULL]) {
    I u_col[2][4];
    I s0 = isq(r0), wt2 = isq(wt), sI = iiv(0.0, ihi(s0));
    TM4 A = bg->A, C = bg->C, H = bg->H, ph = bg->ph, ps = bg->ps, md = bg->md;
    TM4 A2 = tm_mul(A, A, s0);
    TM4 AC = tm_mul(A, C, s0);
    TM4 A2C = tm_mul(A2, C, s0);
    TM4 H2 = tm_mul(H, H, s0);
    TM4 lamH2 = izero_exact(lam_shift) ? tm_zero() : tm_scale(H2, lam_shift);
    TM4 ph2 = tm_mul(ph, ph, s0);
    TM4 ph3 = tm_mul(ph2, ph, s0);
    TM4 ph4 = tm_mul(ph2, ph2, s0);
    TM4 ps2 = tm_mul(ps, ps, s0);
    TM4 md2 = tm_mul(md, md, s0);
    TM4 ph_inv = tm_inv(ph, s0);
    TM4 ps_over_ph = tm_mul(ps, ph_inv, s0);

    TM4 q   = tm_scale(H, wt);
    TM4 q2  = tm_mul(q, q, s0);
    /* q'/r = wt * A * (phi^2 - md) * H */
    TM4 qtp = tm_scale(tm_mul(tm_mul(A, tm_sub(ph2, md), s0), H, s0), wt);

    /* V11(s) = (1/4)*(-2 s wt^2 ph^4 A^2 C - s ph^4 A^2 + 6 s^2 ph^2 A ps^2
     *          + 12 s ph A ps + 2 wt^2 ph^2 A^2 C + 12 wt^2 A C
     *          + 2 ph^2 A^2 - 6 ph^2 A - 6 s A ps^2 + 4 A) - (1/4) s A^2 md^2 */
    TM4 V11 = tm_zero();
    V11 = tm_add(V11, tm_scale(tm_mul_s(tm_mul(ph4, A2C, s0), s0), iscale(wt2, -2.0)));
    V11 = tm_sub(V11, tm_mul_s(tm_mul(ph4, A2, s0), s0));
    V11 = tm_add(V11, tm_scale(tm_mul_s(tm_mul_s(tm_mul(tm_mul(ph2, A, s0), ps2, s0), s0), s0), ipt(6.0)));
    V11 = tm_add(V11, tm_scale(tm_mul_s(tm_mul(tm_mul(ph, A, s0), ps, s0), s0), ipt(12.0)));
    V11 = tm_add(V11, tm_scale(tm_mul(ph2, A2C, s0), iscale(wt2, 2.0)));
    V11 = tm_add(V11, tm_scale(AC, iscale(wt2, 12.0)));
    V11 = tm_add(V11, tm_scale(tm_mul(ph2, A2, s0), ipt(2.0)));
    V11 = tm_add(V11, tm_scale(tm_mul(ph2, A, s0), ipt(-6.0)));
    V11 = tm_add(V11, tm_scale(tm_mul_s(tm_mul(A, ps2, s0), s0), ipt(-6.0)));
    V11 = tm_add(V11, tm_scale(A, ipt(4.0)));
    V11 = tm_sub(tm_scale(V11, ipt(0.25)), tm_scale(tm_mul_s(tm_mul(A2, md2, s0), s0), ipt(0.25)));
    V11 = tm_sub(V11, lamH2);

    /* V12_reg = 2 q * (s ph^3 A ps + ph^2 A - ph A ps - ps/ph) */
    TM4 V12r = tm_mul_s(tm_mul(tm_mul(ph3, A, s0), ps, s0), s0);
    V12r = tm_add(V12r, tm_mul(ph2, A, s0));
    V12r = tm_sub(V12r, tm_mul(tm_mul(ph, A, s0), ps, s0));
    V12r = tm_sub(V12r, ps_over_ph);
    V12r = tm_scale(tm_mul(q, V12r, s0), ipt(2.0));

    /* V22_reg = 1.5 s wt^2 ph^4 A^2 C - 0.25 s ph^4 A^2 - 0.5 s^2 ph^2 A ps^2
     *           - s ph A ps - 1.5 wt^2 ph^2 A^2 C + wt^2 A C + 0.5 ph^2 A^2
     *           + 0.5 ph^2 A + 0.5 s A ps^2 - A + 2 s (ps/ph)^2 + 4 ps/ph
     *           - 0.25 A md (A + 7) */
    TM4 V22r = tm_zero();
    V22r = tm_add(V22r, tm_scale(tm_mul_s(tm_mul(ph4, A2C, s0), s0), iscale(wt2, 1.5)));
    V22r = tm_add(V22r, tm_scale(tm_mul_s(tm_mul(ph4, A2, s0), s0), ipt(-0.25)));
    V22r = tm_add(V22r, tm_scale(tm_mul_s(tm_mul_s(tm_mul(tm_mul(ph2, A, s0), ps2, s0), s0), s0), ipt(-0.5)));
    V22r = tm_sub(V22r, tm_mul_s(tm_mul(tm_mul(ph, A, s0), ps, s0), s0));
    V22r = tm_add(V22r, tm_scale(tm_mul(ph2, A2C, s0), iscale(wt2, -1.5)));
    V22r = tm_add(V22r, tm_scale(AC, wt2));
    V22r = tm_add(V22r, tm_scale(tm_mul(ph2, A2, s0), ipt(0.5)));
    V22r = tm_add(V22r, tm_scale(tm_mul(ph2, A, s0), ipt(0.5)));
    V22r = tm_add(V22r, tm_scale(tm_mul_s(tm_mul(A, ps2, s0), s0), ipt(0.5)));
    V22r = tm_sub(V22r, A);
    V22r = tm_add(V22r, tm_scale(tm_mul_s(tm_mul(ps_over_ph, ps_over_ph, s0), s0), ipt(2.0)));
    V22r = tm_add(V22r, tm_scale(ps_over_ph, ipt(4.0)));
    V22r = tm_sub(V22r, tm_scale(tm_mul(tm_mul(A, md, s0), tm_add(A, tm_const(ipt(7.0))), s0), ipt(0.25)));
    V22r = tm_sub(V22r, lamH2);

    TM4 a_col[2], b_col[2];
    int col, it, k;
    for (col = 0; col < 2; col++) {
        I a0 = ipt(col == 0 ? 1.0 : 0.0);
        I b0 = ipt(col == 0 ? 0.0 : 1.0);
        TM4 a = tm_const(a0), b = tm_const(b0), gam = tm_zero(), del = tm_zero();
        int certified = 0;

        /* Converge polynomial parts c[0..4] */
        for (it = 0; it < 6; it++) {
            TM4 f_gam = tm_add(tm_sub(tm_mul(V11, a, s0), tm_scale(tm_mul(q, b, s0), ipt(3.0))),
                               tm_mul_s(tm_sub(tm_mul(V12r, b, s0), tm_mul(q, del, s0)), s0));
            TM4 gam_n = tm_avg3(f_gam);
            TM4 f_del = tm_add(tm_mul(tm_add(V12r, qtp), a, s0),
                               tm_add(tm_mul(tm_sub(V22r, tm_scale(q2, ipt(2.0))), b, s0),
                                      tm_scale(tm_mul(q, gam_n, s0), ipt(2.0))));
            TM4 del_n = tm_avg5(f_del);
            TM4 a_n   = tm_int_s(tm_sub(gam_n, tm_mul(q, b, s0)), a0, s0);
            TM4 b_n   = tm_int_s(del_n, b0, s0);
            a = a_n; b = b_n; gam = gam_n; del = del_n;
            a.rem = b.rem = gam.rem = del.rem = ipt(0.0);
        }

        /* Certify Banach-Picard contraction on TM4 */
        for (k = 0; k < 5; k++) {
            a.c[k]   = iadd(a.c[k],   isym(1e-14));
            b.c[k]   = iadd(b.c[k],   isym(1e-14));
            gam.c[k] = iadd(gam.c[k], isym(1e-14));
            del.c[k] = iadd(del.c[k], isym(1e-14));
        }
        a.rem = b.rem = gam.rem = del.rem = isym(1000.0);

        for (it = 0; it < 14; it++) {
            TM4 f_gam = tm_add(tm_sub(tm_mul(V11, a, s0), tm_scale(tm_mul(q, b, s0), ipt(3.0))),
                               tm_mul_s(tm_sub(tm_mul(V12r, b, s0), tm_mul(q, del, s0)), s0));
            TM4 gam_n = tm_avg3(f_gam);
            TM4 f_del = tm_add(tm_mul(tm_add(V12r, qtp), a, s0),
                               tm_add(tm_mul(tm_sub(V22r, tm_scale(q2, ipt(2.0))), b, s0),
                                      tm_scale(tm_mul(q, gam, s0), ipt(2.0))));
            TM4 del_n = tm_avg5(f_del);
            TM4 a_n   = tm_int_s(tm_sub(gam, tm_mul(q, b, s0)), a0, s0);
            TM4 b_n   = tm_int_s(del, b0, s0);

            int ok = isubset(a_n.rem, a.rem) && isubset(b_n.rem, b.rem) &&
                     isubset(gam_n.rem, gam.rem) && isubset(del_n.rem, del.rem);
            for (k = 0; k < 5 && ok; k++) {
                ok = ok && isubset(a_n.c[k], a.c[k]) && isubset(b_n.c[k], b.c[k]) &&
                           isubset(gam_n.c[k], gam.c[k]) && isubset(del_n.c[k], del.c[k]);
            }
            if (ok) {
                I av = tm_eval(a_n, s0), bv = tm_eval(b_n, s0);
                I gv = tm_eval(gam_n, s0), dv = tm_eval(del_n, s0);
                I qv = tm_eval(q, s0);
                /* v1 = r a, v2 = r^2 b, p1 = a + r^2 gam, p2 = r (2 b - q a + r^2 del) */
                u_col[col][0] = imul(r0, av);
                u_col[col][1] = imul(s0, bv);
                u_col[col][2] = iadd(av, imul(s0, gv));
                u_col[col][3] = imul(r0, iadd(isub(iscale(bv, 2.0), imul(qv, av)), imul(s0, dv)));
                a_col[col] = a_n;
                b_col[col] = b_n;
                certified = 1;
                break;
            }
            for (k = 0; k < 5; k++) {
                a.c[k]   = ihull(a.c[k],   iadd(a_n.c[k],   isym(1e-12 + 0.5*iwid(a_n.c[k]))));
                b.c[k]   = ihull(b.c[k],   iadd(b_n.c[k],   isym(1e-12 + 0.5*iwid(b_n.c[k]))));
                gam.c[k] = ihull(gam.c[k], iadd(gam_n.c[k], isym(1e-12 + 0.5*iwid(gam_n.c[k]))));
                del.c[k] = ihull(del.c[k], iadd(del_n.c[k], isym(1e-12 + 0.5*iwid(del_n.c[k]))));
            }
            a.rem   = ihull(a.rem,   iscale(a_n.rem,   2.0));
            b.rem   = ihull(b.rem,   iscale(b_n.rem,   2.0));
            gam.rem = ihull(gam.rem, iscale(gam_n.rem, 2.0));
            del.rem = ihull(del.rem, iscale(del_n.rem, 2.0));
        }
        if (!certified) return 0;
    }

    /* Certify det(U(r)) / r^3 = a0*b1 - b0*a1 > 0 on ALL of [0, r0]! */
    {
        TM4 det_scaled = tm_sub(tm_mul(a_col[0], b_col[1], s0), tm_mul(b_col[0], a_col[1], s0));
        I dbox = tm_eval(det_scaled, sI);
        if (!ipos(dbox)) return 0;
    }
    /* Compute initial 5 Plucker coordinates + symplectic defect at r0 */
    {
        I u11 = u_col[0][0], u21 = u_col[0][1], p11 = u_col[0][2], p21 = u_col[0][3];
        I u12 = u_col[1][0], u22 = u_col[1][1], p12 = u_col[1][2], p22 = u_col[1][3];
        I y2 = isub(imul(u11, p12), imul(p11, u12));
        I y5 = isub(imul(u21, p22), imul(p21, u22));
        y_end[5]  = isub(imul(u11, u22), imul(u21, u12)); /* y1 = det(U) */
        y_end[6]  = y2;                                   /* y2 = R12 * det(U) */
        y_end[7]  = isub(imul(u11, p22), imul(p21, u12)); /* y3 = R22 * det(U) */
        y_end[8]  = isub(imul(u21, p12), imul(p11, u22)); /* y4 = -R11 * det(U) */
        y_end[9]  = isub(imul(p11, p22), imul(p21, p12)); /* y6 = det(P) */
        y_end[10] = iadd(y2, y5);                         /* s_symp = y2 + y5 (0 in it!) */
        if (!iin0(y_end[10])) return 0;
    }
    return 1;
}

/* ==================== Mean-Value Difference Arithmetic Diff ==================== */
/* Represents a pair of values (x1, x2) with x1, x2 in v and (x1 - x2) in d.
 * Shared variables like r in rI have d = 0, eliminating all O(h) and 1/r^2 cancellation! */

typedef struct { I v, d; } D;

static D dpt(I v, I d) { D r; r.v = v; r.d = d; return r; }
static D dconst(I v)   { D r; r.v = v; r.d = ipt(0.0); return r; }
static D dadd(D a, D b) { D r; r.v = iadd(a.v, b.v); r.d = iadd(a.d, b.d); return r; }
static D dneg(D a) { D r; r.v = ineg(a.v); r.d = ineg(a.d); return r; }
static D dsub(D a, D b) { return dadd(a, dneg(b)); }
static D dscale(D a, double c) { D r; r.v = iscale(a.v, c); r.d = iscale(a.d, c); return r; }
static D dmul(D a, D b) {
    D r;
    r.v = imul(a.v, b.v);
    r.d = iadd(imul(a.d, b.v), imul(a.v, b.d));
    return r;
}
static D dsq(D a) { D r; r.v = isq(a.v); r.d = iscale(imul(a.v, a.d), 2.0); return r; }
static D dinv(D a) { D r; I iv = iinv(a.v); r.v = iv; r.d = ineg(imul(a.d, isq(iv))); return r; }
static D ddiv(D a, D b) { return dmul(a, dinv(b)); }

/* Exact MVT difference of (q, m11, V12, m22) between (bg_all, wt_iv) and (bg_pt, wt_pt) at shared rI! */
static void puls_coeffs_diff(I rI, I wt_iv, I wt_pt, const I bg_hull[NBG], const I bg_diff[NBG],
                             I lam_shift, I *dq, I *dm11, I *dv12, I *dm22) {
    D r = dconst(rI), r2 = dsq(r), invr = dinv(r), invr2 = dsq(invr);
    D wt = dpt(ihull(wt_iv, wt_pt), isub(wt_iv, wt_pt));
    D wt2 = dsq(wt);
    D A = dpt(bg_hull[0], bg_diff[0]), C = dpt(bg_hull[1], bg_diff[1]);
    D H = dpt(bg_hull[2], bg_diff[2]), phi = dpt(bg_hull[3], bg_diff[3]), psi = dpt(bg_hull[4], bg_diff[4]);
    D A2 = dsq(A), phi2 = dsq(phi), phi4 = dsq(phi2), psi2 = dsq(psi);
    D A2C = dmul(A2, C), AC = dmul(A, C);
    D q = dmul(wt, H), q2 = dsq(q);
    D lamH2 = izero_exact(lam_shift) ? dconst(ipt(0.0)) : dmul(dconst(lam_shift), dsq(H));
    D rphi = dmul(r, phi), rho = ddiv(psi, phi), rho2 = dsq(rho);
    D Am1 = dsub(A, dconst(ipt(1.0)));

    D n11 = dscale(dmul(r2, dmul(wt2, dmul(phi4, A2C))), -2.0);
    n11 = dsub(n11, dmul(r2, dmul(phi4, A2)));
    n11 = dadd(n11, dscale(dmul(r2, dmul(phi2, dmul(A, psi2))), 6.0));
    n11 = dadd(n11, dscale(dmul(rphi, dmul(A, psi)), 12.0));
    n11 = dadd(n11, dscale(dmul(wt2, dmul(phi2, A2C)), 2.0));
    n11 = dadd(n11, dscale(dmul(wt2, AC), 12.0));
    n11 = dadd(n11, dscale(dmul(phi2, A2), 2.0));
    n11 = dadd(n11, dscale(dmul(phi2, A), -6.0));
    n11 = dadd(n11, dscale(dmul(A, psi2), -6.0));
    n11 = dadd(n11, dscale(A, 4.0));
    D V11 = dsub(dscale(n11, 0.25), dscale(dmul(dsq(Am1), invr2), 0.25));

    D n12 = dmul(r2, dmul(dmul(phi2, phi), dmul(A, psi)));
    n12 = dadd(n12, dmul(r, dmul(phi2, A)));
    n12 = dsub(n12, dmul(phi, dmul(A, psi)));
    n12 = dsub(n12, rho);
    n12 = dsub(n12, invr);
    D V12 = dmul(dscale(q, 2.0), n12);

    D V22 = dscale(dmul(r2, dmul(wt2, dmul(phi4, A2C))), 1.5);
    V22 = dadd(V22, dscale(dmul(r2, dmul(phi4, A2)), -0.25));
    V22 = dadd(V22, dscale(dmul(r2, dmul(phi2, dmul(A, psi2))), -0.5));
    V22 = dsub(V22, dmul(rphi, dmul(A, psi)));
    V22 = dadd(V22, dscale(dmul(wt2, dmul(phi2, A2C)), -1.5));
    V22 = dadd(V22, dmul(wt2, AC));
    V22 = dadd(V22, dscale(dmul(phi2, A2), 0.5));
    V22 = dadd(V22, dscale(dmul(phi2, A), 0.5));
    V22 = dadd(V22, dscale(dmul(A, psi2), 0.5));
    V22 = dsub(V22, A);
    V22 = dadd(V22, dscale(rho2, 2.0));
    V22 = dadd(V22, dscale(dmul(rho, invr), 4.0));
    D cent = dsub(dconst(ipt(2.0)), dscale(dmul(Am1, dadd(A, dconst(ipt(7.0)))), 0.25));
    V22 = dadd(V22, dmul(cent, invr2));

    *dq   = q.d;
    *dm11 = dsub(dsub(V11, q2), lamH2).d;
    *dv12 = V12.d;
    *dm22 = dsub(dsub(V22, q2), lamH2).d;
}

/* ==================== Generic Lohner QR Parallelepiped (N <= 5) ==================== */
/* Represents y in mid + Q * z, where mid in R^N, Q in R^{N x N} (orthonormal dyadic), z in IR^N. */

#define MAXN 5
typedef struct {
    int n;
    double mid[MAXN];
    double Q[MAXN][MAXN];
    I z[MAXN];
} Aff;

static void aff_from_box(Aff *a, int n, const I box[]) {
    int i, j;
    a->n = n;
    for (i = 0; i < n; i++) {
        a->mid[i] = imid(box[i]);
        a->z[i] = isub(box[i], ipt(a->mid[i]));
        for (j = 0; j < n; j++) a->Q[i][j] = (i == j) ? 1.0 : 0.0;
    }
}

static void aff_to_box(const Aff *a, I box[]) {
    int i, j;
    for (i = 0; i < a->n; i++) {
        I s = ipt(a->mid[i]);
        for (j = 0; j < a->n; j++) s = iadd(s, imul(ipt(a->Q[i][j]), a->z[j]));
        box[i] = s;
    }
}

/* Rigorous interval Gauss-Jordan inversion of a well-conditioned point matrix Q (n x n) */
static int inv_mat_iv(int n, const double Q[MAXN][MAXN], I Qinv[MAXN][MAXN]) {
    I M[MAXN][2 * MAXN];
    int i, j, k;
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            M[i][j] = ipt(Q[i][j]);
            M[i][n + j] = ipt(i == j ? 1.0 : 0.0);
        }
    }
    for (i = 0; i < n; i++) {
        int piv = i;
        double best = dabs(imid(M[i][i]));
        for (k = i + 1; k < n; k++) {
            double v = dabs(imid(M[k][i]));
            if (v > best) { best = v; piv = k; }
        }
        if (!(best > 1e-12)) return 0;
        if (piv != i) {
            for (j = 0; j < 2 * n; j++) { I t = M[i][j]; M[i][j] = M[piv][j]; M[piv][j] = t; }
        }
        if (iin0(M[i][i])) return 0;
        {
            I invp = iinv(M[i][i]);
            for (j = i; j < 2 * n; j++) M[i][j] = imul(M[i][j], invp);
        }
        for (k = 0; k < n; k++) if (k != i) {
            I f = M[k][i];
            for (j = i; j < 2 * n; j++) M[k][j] = isub(M[k][j], imul(f, M[i][j]));
        }
    }
    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++)
            Qinv[i][j] = M[i][n + j];
    return !g_bad;
}

/* Compute exact dyadic orthonormal Q_new from columns of MQ ordered by descending ||col_j||*wid(z_j) */
static __attribute__((noinline)) void build_qr_basis(int n, const I MQ[MAXN][MAXN], const I z[MAXN],
                                                     double Q_new[MAXN][MAXN]) {
    double C[MAXN][MAXN], w[MAXN];
    int perm[MAXN], i, j, k;
    set_round_near();
    for (j = 0; j < n; j++) {
        double nrm2 = 0.0;
        for (i = 0; i < n; i++) {
            C[i][j] = 0.5 * (MQ[i][j].h - MQ[i][j].n);
            nrm2 += C[i][j] * C[i][j];
        }
        w[j] = nrm2 * (z[j].h + z[j].n) * (z[j].h + z[j].n);
        perm[j] = j;
    }
    /* Sort perm descending by w */
    for (i = 0; i < n; i++) {
        for (j = i + 1; j < n; j++) {
            if (w[perm[j]] > w[perm[i]]) { int t = perm[i]; perm[i] = perm[j]; perm[j] = t; }
        }
    }
    /* Modified Gram-Schmidt with fallback to standard basis vectors */
    for (k = 0; k < n; k++) {
        double v[MAXN];
        int col = perm[k];
        double nrm = 0.0;
        for (i = 0; i < n; i++) v[i] = C[i][col];
        for (j = 0; j < k; j++) {
            double dot = 0.0;
            for (i = 0; i < n; i++) dot += Q_new[i][j] * v[i];
            for (i = 0; i < n; i++) v[i] -= dot * Q_new[i][j];
        }
        for (i = 0; i < n; i++) nrm += v[i] * v[i];
        set_round_up();
        nrm = nsqrt_guess(nrm);
        set_round_near();
        if (!(nrm > 1e-12)) {
            /* Pick canonical basis vector most orthogonal to previous columns */
            int best_e = 0;
            double best_n = -1.0;
            int e;
            for (e = 0; e < n; e++) {
                double u[MAXN], un = 0.0;
                for (i = 0; i < n; i++) u[i] = (i == e) ? 1.0 : 0.0;
                for (j = 0; j < k; j++) {
                    double dot = 0.0;
                    for (i = 0; i < n; i++) dot += Q_new[i][j] * u[i];
                    for (i = 0; i < n; i++) u[i] -= dot * Q_new[i][j];
                }
                for (i = 0; i < n; i++) un += u[i] * u[i];
                if (un > best_n) { best_n = un; best_e = e; }
            }
            for (i = 0; i < n; i++) v[i] = (i == best_e) ? 1.0 : 0.0;
            for (j = 0; j < k; j++) {
                double dot = 0.0;
                for (i = 0; i < n; i++) dot += Q_new[i][j] * v[i];
                for (i = 0; i < n; i++) v[i] -= dot * Q_new[i][j];
            }
            nrm = 0.0; for (i = 0; i < n; i++) nrm += v[i] * v[i];
            set_round_up();
            nrm = nsqrt_guess(nrm);
            set_round_near();
        }
        for (i = 0; i < n; i++) Q_new[i][k] = v[i] / nrm;
    }
    set_round_up();
    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++)
            Q_new[i][j] = to_dyadic24(Q_new[i][j]);
}

/* Certify fundamental matrix M(h) for Delta' = A(t) Delta (A(t) in A_box) via Picard-2:
 *   M(h) in I + h * A_box + (h^2 / 2) * A_box * (A_box * M_box) */
static __attribute__((noinline)) int certify_fund_mat(int n, double h, const I A_box[MAXN][MAXN], I M_h[MAXN][MAXN]) {
    I hI = ipt(h), tI = iiv(0.0, h), half_h2 = ipt(0.5 * h * h);
    I Mb[MAXN][MAXN], Mn[MAXN][MAXN], AM[MAXN][MAXN];
    int i, j, k, it;

    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            I base = iadd(ipt(i == j ? 1.0 : 0.0), imul(tI, A_box[i][j]));
            Mb[i][j] = iadd(base, isym(0.25 * iwid(base) + 1e-4));
        }
    }
    for (it = 0; it < 10; it++) {
        int ok = 1;
        for (i = 0; i < n; i++) {
            for (j = 0; j < n; j++) {
                I s = ipt(0.0);
                for (k = 0; k < n; k++) s = iadd(s, imul(A_box[i][k], Mb[k][j]));
                Mn[i][j] = iadd(ipt(i == j ? 1.0 : 0.0), imul(tI, s));
                if (!isubset(Mn[i][j], Mb[i][j])) ok = 0;
            }
        }
        if (ok) break;
        for (i = 0; i < n; i++)
            for (j = 0; j < n; j++)
                Mb[i][j] = ihull(Mb[i][j], iadd(Mn[i][j], isym(0.5 * iwid(Mn[i][j]) + 1e-3)));
        if (it == 9) return 0;
    }
    /* Compute A_box * Mn, then M_h = I + h*A_box + (h^2/2)*A_box*(A_box*Mn) */
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            I s = ipt(0.0);
            for (k = 0; k < n; k++) s = iadd(s, imul(A_box[i][k], Mn[k][j]));
            AM[i][j] = s;
        }
    }
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            I s = ipt(0.0);
            for (k = 0; k < n; k++) s = iadd(s, imul(A_box[i][k], AM[k][j]));
            M_h[i][j] = iadd(ipt(i == j ? 1.0 : 0.0), iadd(imul(hI, A_box[i][j]), imul(half_h2, s)));
        }
    }
    return !g_bad;
}

/* Certify forced linear response v(h) for v' = A(t) v + f(t), v(0)=0 via Picard-2:
 *   v(h) in h * f_box + (h^2 / 2) * A_box * (A_box * v_box + f_box) */
static __attribute__((noinline)) int certify_forced_vec(int n, double h, const I A_box[MAXN][MAXN], const I f_box[MAXN],
                              I v_h[MAXN]) {
    I hI = ipt(h), tI = iiv(0.0, h), half_h2 = ipt(0.5 * h * h);
    I vb[MAXN], vn[MAXN], Avf[MAXN];
    int i, k, it;
    for (i = 0; i < n; i++) {
        I base = imul(tI, f_box[i]);
        vb[i] = iadd(base, isym(0.5 * iwid(base) + 1e-12 * (1.0 + imag(f_box[i]))));
    }
    for (it = 0; it < 10; it++) {
        int ok = 1;
        for (i = 0; i < n; i++) {
            I s = f_box[i];
            for (k = 0; k < n; k++) s = iadd(s, imul(A_box[i][k], vb[k]));
            vn[i] = imul(tI, s);
            if (!isubset(vn[i], vb[i])) ok = 0;
        }
        if (ok) break;
        for (i = 0; i < n; i++)
            vb[i] = ihull(vb[i], iadd(vn[i], isym(0.5 * iwid(vn[i]) + 1e-10 * (1.0 + imag(f_box[i])))));
        if (it == 9) return 0;
    }
    for (i = 0; i < n; i++) {
        I s = f_box[i];
        for (k = 0; k < n; k++) s = iadd(s, imul(A_box[i][k], vn[k]));
        Avf[i] = s;
    }
    for (i = 0; i < n; i++) {
        I s = ipt(0.0);
        for (k = 0; k < n; k++) s = iadd(s, imul(A_box[i][k], Avf[k]));
        v_h[i] = iadd(imul(hI, f_box[i]), imul(half_h2, s));
    }
    return !g_bad;
}

/* Update Aff: y_new in phi_pt + M_h * Q * z + rem_vec using Lohner QR */
static __attribute__((noinline)) int aff_update(Aff *a, const I phi_pt[MAXN], const I M_h[MAXN][MAXN], const I rem_vec[MAXN]) {
    int n = a->n, i, j, k;
    I MQ[MAXN][MAXN], Qinv[MAXN][MAXN], Rmat[MAXN][MAXN];
    double Q_new[MAXN][MAXN];
    I err[MAXN], z_new[MAXN];

    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            I s = ipt(0.0);
            for (k = 0; k < n; k++) s = iadd(s, imul(M_h[i][k], ipt(a->Q[k][j])));
            MQ[i][j] = s;
        }
    }
    build_qr_basis(n, MQ, a->z, Q_new);
    if (!inv_mat_iv(n, Q_new, Qinv)) return 0;

    for (i = 0; i < n; i++) {
        a->mid[i] = imid(phi_pt[i]);
        err[i] = iadd(isub(phi_pt[i], ipt(a->mid[i])), rem_vec[i]);
    }
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            I s = ipt(0.0);
            for (k = 0; k < n; k++) s = iadd(s, imul(Qinv[i][k], MQ[k][j]));
            Rmat[i][j] = s;
        }
    }
    for (i = 0; i < n; i++) {
        I s = ipt(0.0);
        for (j = 0; j < n; j++) {
            s = iadd(s, imul(Rmat[i][j], a->z[j]));
            s = iadd(s, imul(Qinv[i][j], err[j]));
        }
        z_new[i] = s;
    }
    for (i = 0; i < n; i++) {
        a->z[i] = z_new[i];
        for (j = 0; j < n; j++) a->Q[i][j] = Q_new[i][j];
    }
    return !g_bad;
}

/* Exact 5x5 Jacobian of bg_rhs w.r.t. (A, C, H, phi, psi) and d/d(wt^2) */
static void bg_jacobian(I r, I wt2, const I y[NBG], I J[MAXN][MAXN], I Jw[MAXN]) {
    I A = y[0], C = y[1], H = y[2], phi = y[3], psi = y[4];
    I invr = iinv(r), r2 = isq(r);
    I A2 = isq(A), C2 = isq(C), phi2 = isq(phi), psi2 = isq(psi);
    I w2C = imul(wt2, C), one = ipt(1.0);
    I w2Cp1 = iadd(w2C, one), w2Cm1 = isub(w2C, one);
    int i, j;
    for (i = 0; i < 5; i++) { Jw[i] = ipt(0.0); for (j = 0; j < 5; j++) J[i][j] = ipt(0.0); }

    J[0][0] = imul(iadd(isub(one, iscale(A, 2.0)), imul(r2, iadd(imul(iscale(A, 2.0), imul(phi2, w2Cp1)), psi2))), invr);
    J[0][1] = imul(A2, imul(phi2, imul(r, wt2)));
    J[0][3] = iscale(imul(A2, imul(phi, imul(r, w2Cp1))), 2.0);
    J[0][4] = iscale(imul(A, imul(psi, r)), 2.0);

    J[1][0] = imul(imul(C, isub(imul(imul(phi2, r2), ineg(w2Cm1)), one)), invr);
    J[1][1] = imul(isub(isub(one, A), imul(r2, iadd(imul(imul(A, phi2), iadd(w2C, w2Cm1)), psi2))), invr);
    J[1][3] = iscale(imul(imul(A, C), imul(imul(phi, r), ineg(w2Cm1))), 2.0);
    J[1][4] = iscale(imul(C, imul(psi, r)), -2.0);

    J[2][0] = isub(imul(H, imul(phi2, r)), imul(H, invr));
    J[2][2] = imul(iadd(isub(imul(A, imul(phi2, r2)), A), one), invr);
    J[2][3] = iscale(imul(imul(A, H), imul(phi, r)), 2.0);

    J[3][4] = one;

    J[4][0] = isub(iadd(imul(phi, ineg(w2Cm1)), imul(phi2, imul(psi, r))), imul(psi, invr));
    J[4][1] = ineg(imul(A, imul(phi, wt2)));
    J[4][3] = imul(A, iadd(ineg(w2Cm1), iscale(imul(phi, imul(psi, r)), 2.0)));
    J[4][4] = imul(isub(isub(imul(A, imul(phi2, r2)), A), one), invr);

    Jw[0] = imul(A2, imul(C, imul(phi2, r)));
    Jw[1] = ineg(imul(A, imul(C2, imul(phi2, r))));
    Jw[4] = ineg(imul(A, imul(C, phi)));
}

/* ==================== Validated Lohner Order-10 ODE Steppers ==================== */

/* Lohner QR Mean-Value Background Step [r, r+h]
 * Optional diff_out[NBG] returns tight bound on y(t; y_all, wt2_iv) - y(t; y_pt, wt2_pt) for t in [0, h]! */
static __attribute__((noinline)) int bg_step_aff_ex(I r, double h, I wt2_iv, Aff *bg,
                                                    I y_box[NBG], I diff_out[NBG]) {
    I hI = ipt(h), tI = iiv(0.0, h), rI = iadd(r, tI);
    double wt2_m = imid(wt2_iv);
    I wt2_pt = ipt(wt2_m), dwt2 = isub(wt2_iv, wt2_pt);
    I y_cur[NBG], y_pt[NBG], B_all[NBG], B_pt[NBG], dy[NBG], B_new[NBG];
    T yt_pt[NBG], yrem_pt[NBG];
    I phi_pt[MAXN], J[MAXN][MAXN], Jw[MAXN], M_h[MAXN][MAXN], v_h[MAXN], rem_vec[MAXN];
    int i, j, it;

    aff_to_box(bg, y_cur);
    for (i = 0; i < NBG; i++) y_pt[i] = ipt(bg->mid[i]);

    /* 1. Rough Picard box B_all for full (y_cur, wt2_iv) on [r, r+h] */
    bg_rhs(r, wt2_iv, y_cur, dy);
    for (i = 0; i < NBG; i++) {
        I lin = iadd(y_cur[i], imul(tI, dy[i]));
        B_all[i] = iadd(lin, isym(2.0 * iwid(lin) + 1e-6 * (1.0 + imag(y_cur[i]))));
    }
    for (it = 0; it < 12; it++) {
        int ok = 1;
        bg_rhs(rI, wt2_iv, B_all, dy);
        for (i = 0; i < NBG; i++) {
            B_new[i] = iadd(y_cur[i], imul(tI, dy[i]));
            if (!isubset(B_new[i], B_all[i])) ok = 0;
        }
        if (ok) { for (i = 0; i < NBG; i++) B_all[i] = B_new[i]; break; }
        for (i = 0; i < NBG; i++)
            B_all[i] = ihull(B_all[i], iadd(B_new[i], isym(1.5 * iwid(B_new[i]) + 1e-5 * (1.0 + imag(B_all[i])))));
        if (it == 11) return 0;
    }
    for (i = 0; i < NBG; i++) y_box[i] = B_all[i];

    /* 2. Order-10 Taylor step at the midpoint (y_pt, wt2_pt) */
    bg_taylor(r, wt2_pt, y_pt, yt_pt);
    bg_rhs(r, wt2_pt, y_pt, dy);
    for (i = 0; i < NBG; i++) {
        I lin = iadd(y_pt[i], imul(tI, dy[i]));
        B_pt[i] = iadd(lin, isym(2.0 * iwid(lin) + 1e-7 * (1.0 + imag(y_pt[i]))));
    }
    for (it = 0; it < 10; it++) {
        int ok = 1;
        bg_rhs(rI, wt2_pt, B_pt, dy);
        for (i = 0; i < NBG; i++) {
            B_new[i] = iadd(y_pt[i], imul(tI, dy[i]));
            if (!isubset(B_new[i], B_pt[i])) ok = 0;
        }
        if (ok) { for (i = 0; i < NBG; i++) B_pt[i] = B_new[i]; break; }
        for (i = 0; i < NBG; i++)
            B_pt[i] = ihull(B_pt[i], iadd(B_new[i], isym(1.5 * iwid(B_new[i]) + 1e-6 * (1.0 + imag(B_pt[i])))));
        if (it == 9) return 0;
    }
    bg_taylor(rI, wt2_pt, B_pt, yrem_pt);
    {
        I hp = ipt(1.0);
        for (i = 0; i < PDEG; i++) hp = imul(hp, hI);
        for (i = 0; i < NBG; i++)
            phi_pt[i] = iadd(teval(&yt_pt[i], PDEG - 1, hI), imul(yrem_pt[i].c[PDEG], hp));
    }

    /* 3. Mean-value Jacobian M_h and parameter sensitivity v_h on B_all */
    bg_jacobian(rI, wt2_iv, B_all, J, Jw);
    if (!certify_fund_mat(NBG, h, J, M_h)) return 0;
    if (!certify_forced_vec(NBG, h, J, Jw, v_h)) return 0;
    for (i = 0; i < NBG; i++) rem_vec[i] = imul(v_h[i], dwt2);

    if (diff_out) {
        /* Certified bound on Delta(t) = y(t; y_all, wt2_iv) - y(t; y_pt, wt2_pt) for ALL t in [0, h]!
         * Delta(0) in Q*z, Delta' = J * Delta + Jw * dwt2 => Picard box D_b satisfies
         *   Delta(0) + [0, h]*(J*D_b + Jw*dwt2) subset D_b! */
        I d0[NBG], Db[NBG], Dn[NBG];
        for (i = 0; i < NBG; i++) {
            d0[i] = isub(y_cur[i], y_pt[i]);
            Db[i] = iadd(d0[i], isym(iwid(d0[i]) + imag(rem_vec[i]) * 2.0 + 1e-13));
        }
        for (it = 0; it < 10; it++) {
            int ok = 1;
            for (i = 0; i < NBG; i++) {
                I s = imul(Jw[i], dwt2);
                for (j = 0; j < NBG; j++) s = iadd(s, imul(J[i][j], Db[j]));
                Dn[i] = iadd(d0[i], imul(tI, s));
                if (!isubset(Dn[i], Db[i])) ok = 0;
            }
            if (ok) { for (i = 0; i < NBG; i++) diff_out[i] = Dn[i]; break; }
            for (i = 0; i < NBG; i++) Db[i] = ihull(Db[i], iadd(Dn[i], isym(0.5 * iwid(Dn[i]) + 1e-12)));
            if (it == 9) return 0;
        }
    }

    return aff_update(bg, phi_pt, M_h, rem_vec);
}

static int bg_step_aff(I r, double h, I wt2_iv, Aff *bg, I y_box[NBG]) {
    return bg_step_aff_ex(r, h, wt2_iv, bg, y_box, NULL);
}

/* Lohner QR Mean-Value Full Step [r, r+h] for 5 background + 5 Plucker coords (y1,y2,y3,y4,y6)
 * + 1 symplectic defect s_symp = y2 + y5!
 * Uses order-6 Taylor fundamental matrix M5(h) for the 5x5 Plucker linear ODE! */
static __attribute__((noinline)) int full_step_aff(I r, double h, I wt_iv, Aff *bg, Aff *plk,
                                                   I *symp_io, I *det_box_out, I *ddet_box_out,
                                                   double sab_v12_scale, I lam_shift) {
    I hI = ipt(h), tI = iiv(0.0, h), rI = iadd(r, tI);
    double wt_m = imid(wt_iv);
    I wt_pt = ipt(wt_m), wt2_iv = isq(wt_iv);
    I y_pt[NFULL], B_pt[NFULL], B_all[NFULL], dy[NFULL], B_new[NFULL], y_box[NFULL];
    T yt_pt[NFULL], yrem_pt[NFULL];
    I bg_cur[NBG], bg_diff[NBG], plk_cur[5];
    int i, j, k, it;

    aff_to_box(bg, bg_cur);
    aff_to_box(plk, plk_cur);
    for (i = 0; i < NBG; i++) y_pt[i] = ipt(bg->mid[i]);
    for (i = 0; i < 5; i++) y_pt[5 + i] = ipt(plk->mid[i]);
    y_pt[10] = ipt(imid(*symp_io));

    /* 1. Advance background with Lohner QR (also yields tight y_box[0..4] and bg_diff on [0, h]!) */
    if (!bg_step_aff_ex(r, h, wt2_iv, bg, y_box, bg_diff)) return 0;

    /* 2. Rough Picard box B_pt for point trajectory of full 11-var system */
    full_rhs(r, wt_pt, y_pt, dy, sab_v12_scale, lam_shift);
    for (i = 0; i < NFULL; i++) {
        I lin = iadd(y_pt[i], imul(tI, dy[i]));
        B_pt[i] = iadd(lin, isym(2.0 * iwid(lin) + 1e-7 * (1.0 + imag(y_pt[i]))));
    }
    for (it = 0; it < 12; it++) {
        int ok = 1;
        full_rhs(rI, wt_pt, B_pt, dy, sab_v12_scale, lam_shift);
        for (i = 0; i < NFULL; i++) {
            B_new[i] = iadd(y_pt[i], imul(tI, dy[i]));
            if (!isubset(B_new[i], B_pt[i])) ok = 0;
        }
        if (ok) { for (i = 0; i < NFULL; i++) B_pt[i] = B_new[i]; break; }
        for (i = 0; i < NFULL; i++)
            B_pt[i] = ihull(B_pt[i], iadd(B_new[i], isym(1.5 * iwid(B_new[i]) + 1e-6 * (1.0 + imag(B_pt[i])))));
        if (it == 11) return 0;
    }

    full_taylor(r, wt_pt, y_pt, yt_pt, sab_v12_scale, lam_shift);
    full_taylor(rI, wt_pt, B_pt, yrem_pt, sab_v12_scale, lam_shift);

    /* 3. Rough Picard box B_all for Plucker coords */
    for (i = 0; i < NBG; i++) B_all[i] = y_box[i];
    for (i = 0; i < 5; i++) B_all[5 + i] = ihull(B_pt[5 + i], plk_cur[i]);
    B_all[10] = ihull(B_pt[10], *symp_io);
    for (it = 0; it < 12; it++) {
        int ok = 1;
        full_rhs(rI, wt_iv, B_all, dy, sab_v12_scale, lam_shift);
        for (i = 5; i < NFULL; i++) {
            I init_i = (i < 10) ? plk_cur[i - 5] : *symp_io;
            B_new[i] = iadd(init_i, imul(tI, dy[i]));
            if (!isubset(B_new[i], B_all[i])) ok = 0;
        }
        if (ok) { for (i = 5; i < NFULL; i++) B_all[i] = B_new[i]; break; }
        for (i = 5; i < NFULL; i++)
            B_all[i] = ihull(B_all[i], iadd(B_new[i], isym(1.5 * iwid(B_new[i]) + 1e-6 * (1.0 + imag(B_all[i])))));
        if (it == 11) return 0;
    }

    /* Update scalar symplectic defect s_symp (0 identically when sab_v12_scale == 1.0) */
    {
        I hp = ipt(1.0);
        for (i = 0; i < PDEG; i++) hp = imul(hp, hI);
        I qA, m11A, v12A, m22A;
        puls_coeffs_sh(rI, wt_iv, y_box, lam_shift, &qA, &m11A, &v12A, &m22A);
        I dv_sab = isub(v12A, iscale(v12A, sab_v12_scale));
        *symp_io = iadd(*symp_io, imul(hI, imul(dv_sab, B_all[5])));

        /* 4. Order-6 Taylor fundamental matrix M5(h) for the 5x5 Plucker linear ODE! */
        I L5[MAXN][MAXN], dL5[MAXN][MAXN], M5[MAXN][MAXN], Mbox[MAXN][MAXN];
        T yt_cur[NFULL], yt_rem[NFULL], L_cur[5], L_rem[5];
        I y_dummy[NFULL];
        I tIp = ipt(1.0);
        for (i = 0; i < PDEG; i++) tIp = imul(tIp, tI);

        for (i = 0; i < NBG; i++) y_dummy[i] = bg_cur[i];
        for (i = 5; i < NFULL; i++) y_dummy[i] = ipt(0.0);
        full_taylor_ext(r,  wt_iv, y_dummy, yt_cur, sab_v12_scale, lam_shift, L_cur);
        for (i = 0; i < NBG; i++) y_dummy[i] = y_box[i];
        full_taylor_ext(rI, wt_iv, y_dummy, yt_rem, sab_v12_scale, lam_shift, L_rem);

        /* 5x5 Plucker matrix L5 on (rI, y_box[0..4]):
         *   row 0 (y1'): 0,       0,               1,    -1,   0
         *   row 1 (y2'): v12,     0,              -q,    -q,   0
         *   row 2 (y3'): m22,    2q,               0,     0,   1
         *   row 3 (y4'): -m11,   2q,               0,     0,  -1
         *   row 4 (y6'): 0,  -(v12+v12_2),       m11,  -m22,   0 */
        for (i = 0; i < 5; i++) for (j = 0; j < 5; j++) L5[i][j] = dL5[i][j] = ipt(0.0);
        {
            I v12_2A = iscale(v12A, sab_v12_scale);
            L5[0][2] = ipt(1.0);  L5[0][3] = ipt(-1.0);
            L5[1][0] = v12A;      L5[1][2] = ineg(qA);  L5[1][3] = ineg(qA);
            L5[2][0] = m22A;      L5[2][1] = iscale(qA, 2.0); L5[2][4] = ipt(1.0);
            L5[3][0] = ineg(m11A); L5[3][1] = iscale(qA, 2.0); L5[3][4] = ipt(-1.0);
            L5[4][1] = ineg(iadd(v12A, v12_2A)); L5[4][2] = m11A; L5[4][3] = ineg(m22A);
        }

        /* Rough Picard box Mbox (5x5) for M' = L5 M on [0, h] */
        {
            I Mn[MAXN][MAXN];
            for (i = 0; i < 5; i++) for (j = 0; j < 5; j++) {
                I base = iadd(ipt(i == j ? 1.0 : 0.0), imul(tI, L5[i][j]));
                Mbox[i][j] = iadd(base, isym(0.25 * iwid(base) + 1e-4));
            }
            for (it = 0; it < 12; it++) {
                int ok = 1;
                for (i = 0; i < 5; i++) for (j = 0; j < 5; j++) {
                    I s = ipt(0.0);
                    for (k = 0; k < 5; k++) s = iadd(s, imul(L5[i][k], Mbox[k][j]));
                    Mn[i][j] = iadd(ipt(i == j ? 1.0 : 0.0), imul(tI, s));
                    if (!isubset(Mn[i][j], Mbox[i][j])) ok = 0;
                }
                if (ok) { for (i = 0; i < 5; i++) for (j = 0; j < 5; j++) Mbox[i][j] = Mn[i][j]; break; }
                for (i = 0; i < 5; i++) for (j = 0; j < 5; j++)
                    Mbox[i][j] = ihull(Mbox[i][j], iadd(Mn[i][j], isym(0.5 * iwid(Mn[i][j]) + 1e-3)));
                if (it == 11) return 0;
            }
        }

        /* Exact order-6 Taylor series of M5(t) at r + remainder on Mbox */
        {
            #define M5ORD 6
            I Mc[M5ORD + 1][5][5], Mb[M5ORD + 1][5][5];
            I h6 = ipt(1.0);
            int d, m;
            for (d = 0; d < M5ORD; d++) h6 = imul(h6, hI);
            for (i = 0; i < 5; i++) for (j = 0; j < 5; j++) {
                Mc[0][i][j] = ipt(i == j ? 1.0 : 0.0);
                Mb[0][i][j] = Mbox[i][j];
            }
            for (d = 0; d < M5ORD; d++) {
                I inv_dp1 = irat(1, d + 1);
                for (i = 0; i < 5; i++) for (j = 0; j < 5; j++) {
                    I sc = ipt(0.0), sb = ipt(0.0);
                    for (m = 0; m <= d; m++) {
                        I qc = L_cur[0].c[m], m11c = L_cur[1].c[m], v12c = L_cur[2].c[m], v12_2c = L_cur[3].c[m], m22c = L_cur[4].c[m];
                        I qr = L_rem[0].c[m], m11r = L_rem[1].c[m], v12r = L_rem[2].c[m], v12_2r = L_rem[3].c[m], m22r = L_rem[4].c[m];
                        int ri = d - m;
                        if (i == 0) {
                            if (m == 0) {
                                sc = iadd(sc, isub(Mc[ri][2][j], Mc[ri][3][j]));
                                sb = iadd(sb, isub(Mb[ri][2][j], Mb[ri][3][j]));
                            }
                        } else if (i == 1) {
                            sc = iadd(sc, isub(imul(v12c, Mc[ri][0][j]), imul(qc, iadd(Mc[ri][2][j], Mc[ri][3][j]))));
                            sb = iadd(sb, isub(imul(v12r, Mb[ri][0][j]), imul(qr, iadd(Mb[ri][2][j], Mb[ri][3][j]))));
                        } else if (i == 2) {
                            I t1c = iadd(imul(m22c, Mc[ri][0][j]), iscale(imul(qc, Mc[ri][1][j]), 2.0));
                            I t1b = iadd(imul(m22r, Mb[ri][0][j]), iscale(imul(qr, Mb[ri][1][j]), 2.0));
                            if (m == 0) { t1c = iadd(t1c, Mc[ri][4][j]); t1b = iadd(t1b, Mb[ri][4][j]); }
                            sc = iadd(sc, t1c); sb = iadd(sb, t1b);
                        } else if (i == 3) {
                            I t1c = iadd(ineg(imul(m11c, Mc[ri][0][j])), iscale(imul(qc, Mc[ri][1][j]), 2.0));
                            I t1b = iadd(ineg(imul(m11r, Mb[ri][0][j])), iscale(imul(qr, Mb[ri][1][j]), 2.0));
                            if (m == 0) { t1c = isub(t1c, Mc[ri][4][j]); t1b = isub(t1b, Mb[ri][4][j]); }
                            sc = iadd(sc, t1c); sb = iadd(sb, t1b);
                        } else {
                            sc = iadd(sc, isub(iadd(ineg(imul(iadd(v12c, v12_2c), Mc[ri][1][j])), imul(m11c, Mc[ri][2][j])), imul(m22c, Mc[ri][3][j])));
                            sb = iadd(sb, isub(iadd(ineg(imul(iadd(v12r, v12_2r), Mb[ri][1][j])), imul(m11r, Mb[ri][2][j])), imul(m22r, Mb[ri][3][j])));
                        }
                    }
                    Mc[d + 1][i][j] = imul(sc, inv_dp1);
                    Mb[d + 1][i][j] = imul(sb, inv_dp1);
                }
            }
            for (i = 0; i < 5; i++) for (j = 0; j < 5; j++) {
                I s = Mc[M5ORD - 1][i][j];
                for (d = M5ORD - 2; d >= 0; d--) s = iadd(imul(s, hI), Mc[d][i][j]);
                M5[i][j] = iadd(s, imul(Mb[M5ORD][i][j], h6));
            }
        }

        /* Exact MVT difference dL5 = L5(bg_all, wt_iv) - L5(bg_pt, wt_pt) with shared rI (d_r = 0) */
        {
            I bg_hull[NBG], dq, dm11, dv12, dm22, dv12_2;
            for (i = 0; i < NBG; i++) bg_hull[i] = ihull(y_box[i], B_pt[i]);
            puls_coeffs_diff(rI, wt_iv, wt_pt, bg_hull, bg_diff, lam_shift, &dq, &dm11, &dv12, &dm22);
            dv12_2 = iscale(dv12, sab_v12_scale);
            dL5[1][0] = dv12;       dL5[1][2] = ineg(dq);    dL5[1][3] = ineg(dq);
            dL5[2][0] = dm22;       dL5[2][1] = iscale(dq, 2.0);
            dL5[3][0] = ineg(dm11); dL5[3][1] = iscale(dq, 2.0);
            dL5[4][1] = ineg(iadd(dv12, dv12_2)); dL5[4][2] = dm11; dL5[4][3] = ineg(dm22);
        }

        /* Update 5-vector Plucker Aff & compute tight det_box = y1([0,h]), ddet_box = (y3-y4)([0,h])! */
        {
            I phi_pt[MAXN], f_box[MAXN], rem_vec[MAXN], dz_cur[5], step_box[5];
            for (i = 0; i < 5; i++) {
                phi_pt[i] = iadd(teval(&yt_pt[5 + i], PDEG - 1, hI), imul(yrem_pt[5 + i].c[PDEG], hp));
                dz_cur[i] = isub(plk_cur[i], ipt(plk->mid[i]));
                I s = ipt(0.0);
                for (j = 0; j < 5; j++) s = iadd(s, imul(dL5[i][j], B_pt[5 + j]));
                f_box[i] = s;
            }
            if (!certify_forced_vec(5, h, L5, f_box, rem_vec)) return 0;
            for (i = 0; i < 5; i++) {
                I pt_s = iadd(teval(&yt_pt[5 + i], PDEG - 1, tI), imul(yrem_pt[5 + i].c[PDEG], tIp));
                I dev = ihull(ipt(0.0), rem_vec[i]);
                for (j = 0; j < 5; j++) dev = iadd(dev, imul(Mbox[i][j], dz_cur[j]));
                step_box[i] = iadd(pt_s, dev);
            }
            if (det_box_out) *det_box_out = step_box[0];
            if (ddet_box_out) *ddet_box_out = isub(step_box[2], step_box[3]); /* y1' = y3 - y4! */
            if (!aff_update(plk, phi_pt, M5, rem_vec)) return 0;
        }
    }
    return !g_bad;
}

/* Exact power-of-2 rescaling of the 5-vector Plucker Aff when max|mid| > 4 (or < 0.25).
 * Exact in IEEE-754 binary64 (zero rounding!), preserves Q, sign of y1 = det(U), and R = P U^{-1}! */
static void scale_plucker_aff(Aff *plk, I *symp_io) {
    int i;
    for (;;) {
        double mx = 0.0;
        for (i = 0; i < 5; i++) { double a = dabs(plk->mid[i]); if (a > mx) mx = a; }
        if (mx > 4.0) {
            for (i = 0; i < 5; i++) {
                plk->mid[i] *= 0.5;
                plk->z[i] = iscale(plk->z[i], 0.5);
            }
            *symp_io = iscale(*symp_io, 0.5);
        } else if (mx > 0.0 && mx < 0.125) {
            for (i = 0; i < 5; i++) {
                plk->mid[i] *= 2.0;
                plk->z[i] = iscale(plk->z[i], 2.0);
            }
            *symp_io = iscale(*symp_io, 2.0);
        } else {
            break;
        }
    }
}

/* Exact dyadic step size keeping h/r <= 1/8 everywhere for order-10 Taylor convergence */
static double step_size_at(double r) {
    if (r < 0.0625) return 0.00390625; /* 1/256 */
    if (r < 0.25)   return 0.0078125;  /* 1/128 */
    if (r < 0.5)    return 0.015625;   /* 1/64 */
    return 0.03125;                    /* 1/32 */
}

/* ==================== Exterior Background Funnel & Tail Bounds ==================== */

typedef struct {
    I M_adm;      /* certified ADM mass M */
    I w0;         /* certified asymptotic frequency omega_0 */
    I kappa;      /* certified sqrt(1 - w0^2) */
    I c_inf;      /* certified C(inf) = e^{-nu_inf} = (w0/wt)^2 */
    double c1_f;  /* funnel 1/r coeff */
    double b_lo_f; /* funnel 1/r^2 lower coeff */
    double b_hi_f; /* funnel 1/r^2 upper coeff */
    double klo_f; /* kappa upper bound for rho_lo */
    double khi_f; /* kappa lower bound for rho_hi */
    double kdec;  /* certified exponential decay rate phi(r) <= phi_max * e^{-kdec*(r-R*)} */
    double rho_abs_max; /* certified upper bound |psi/phi| <= rho_abs_max on [R*, inf) */
    double phi_max;
    double delta_tail; /* upper bound on nu_inf - (nu(R*) + lam(R*)) */
    double R_star;
} TailCert;

/* Tight MVT/FTC enclosure of rho(r) = psi(r)/phi(r) on [r_cur, r_cur + h] using the exact
 * Riccati ODE rho' = -rho^2 - p*rho + q_bg (eliminates 1.6% exp(-k*h) wrapping in yb_psi/yb_phi!). */
static I enclose_rho_step(I r_cur_I, double h, I wt2_iv, I rho_cur,
                          I A_b, I C_b, I phi_b, I psi_b) {
    I tI = iiv(0.0, h);
    I rI = iadd(r_cur_I, tI);
    I invr = iinv(rI);
    I one = ipt(1.0);
    I p_b = isub(iadd(iscale(invr, 2.0), imul(isub(A_b, one), invr)),
                 imul(rI, imul(A_b, isq(phi_b))));
    I q_b = ineg(imul(A_b, isub(imul(wt2_iv, C_b), one)));
    I rho_st = idiv(psi_b, phi_b);
    int it;
    for (it = 0; it < 2; it++) {
        I drho = iadd(isub(ineg(isq(rho_st)), imul(p_b, rho_st)), q_b);
        I cand = iadd(rho_cur, imul(tI, drho));
        double lo = dmax(ilo(rho_st), ilo(cand));
        double hi = dmin(ihi(rho_st), ihi(cand));
        if (lo <= hi) rho_st = iiv(lo, hi);
        else rho_st = cand;
    }
    return rho_st;
}

static void eval_funnel_barriers(double klo_f, double khi_f, double c1_f,
                                 double b_lo_f, double b_hi_f, I r_iv,
                                 I *rlo_out, I *rhi_out) {
    I u_iv = iinv(r_iv);
    I u2_iv = isq(u_iv);
    I lin = imul(ipt(c1_f), u_iv);
    *rlo_out = iadd(ipt(-klo_f), iadd(lin, imul(ipt(b_lo_f), u2_iv)));
    *rhi_out = iadd(ipt(-khi_f), iadd(lin, imul(ipt(b_hi_f), u2_iv)));
}

/* Verify that target_F's exterior funnel boundaries (rho_hi, rho_lo) are strict egress on
 * [0, 1/R_check] for ANY trajectory satisfying source_tail's exterior bounds (M_adm, w0, delta_tail,
 * phi_max on [R_src, inf)), and that -kappa(source) lies strictly inside (-klo_f, -khi_f). */
static int verify_funnel_egress_with_tail(const TailCert *target_F, const TailCert *source_tail,
                                          double R_check) {
    int nu_sub = 32, j;
    double u_grid[33];
    I one_m_d = isub(ipt(1.0), ipt(source_tail->delta_tail));
    I exp_d, w2_iv, one_m_2w2, M2, rphi2_box;
    if (!(ilo(source_tail->kappa) > target_F->khi_f && ihi(source_tail->kappa) < target_F->klo_f)) return 0;
    if (!ipos(one_m_d)) return 0;
    if (!(R_check >= source_tail->R_star)) return 0;
    if (!(ilo(imul(ipt(2.0), imul(ipt(source_tail->kdec), ipt(source_tail->R_star)))) > 1.0)) return 0;
    exp_d = iiv(1.0, ihi(iinv(one_m_d)));
    w2_iv = imul(isq(source_tail->w0), exp_d);
    one_m_2w2 = isub(ipt(1.0), iscale(w2_iv, 2.0));
    M2 = isq(source_tail->M_adm);
    /* Since 2*kdec*R_src > 1, r*phi(r)^2 <= R_src * phi_max^2 for ALL r >= R_check >= R_src! */
    rphi2_box = iiv(0.0, ihi(imul(ipt(source_tail->R_star), isq(ipt(source_tail->phi_max)))));

    u_grid[0] = 0.0;
    for (j = 1; j < nu_sub; j++) {
        u_grid[j] = ilo(idiv(ipt((double)j), imul(ipt((double)nu_sub), ipt(R_check))));
        if (u_grid[j] < u_grid[j - 1]) u_grid[j] = u_grid[j - 1];
    }
    u_grid[nu_sub] = ihi(iinv(ipt(R_check)));

    for (j = 0; j < nu_sub; j++) {
        I uI = iiv(u_grid[j], u_grid[j + 1]);
        I u2 = isq(uI);
        I Ainv_u = isub(ipt(1.0), imul(iscale(source_tail->M_adm, 2.0), uI));
        I A_u;
        int bar;
        if (!ipos(Ainv_u)) return 0;
        A_u = iinv(Ainv_u);
        for (bar = 0; bar < 2; bar++) {
            I kI = ipt(bar == 0 ? target_F->khi_f : target_F->klo_f);
            I bI = ipt(bar == 0 ? target_F->b_hi_f : target_F->b_lo_f);
            I c1I = ipt(target_F->c1_f);
            I rho_b = iadd(ineg(kI), iadd(imul(c1I, uI), imul(bI, u2)));
            I t0 = isub(isub(ipt(1.0), w2_iv), isq(kI));
            I t1 = iadd(imul(iscale(kI, 2.0), iadd(c1I, ipt(1.0))),
                        imul(iscale(source_tail->M_adm, 2.0), one_m_2w2));
            I t2 = isub(isub(imul(iscale(kI, 2.0), bI), c1I), isq(c1I));
            t2 = iadd(t2, imul(iscale(source_tail->M_adm, 2.0), imul(kI, A_u)));
            t2 = iadd(t2, imul(iscale(M2, 4.0), imul(A_u, isub(one_m_2w2, imul(A_u, w2_iv)))));
            t2 = isub(t2, imul(uI, iscale(iadd(imul(c1I, bI), imul(source_tail->M_adm, imul(c1I, A_u))), 2.0)));
            t2 = isub(t2, imul(u2, iadd(isq(bI), imul(iscale(source_tail->M_adm, 2.0), imul(bI, A_u)))));
            I lhs = iadd(t0, iadd(imul(uI, t1), iadd(imul(u2, t2), imul(rphi2_box, imul(A_u, rho_b)))));
            if (bar == 0 && !ipos(lhs)) return 0;
            if (bar == 1 && !ineg_s(lhs)) return 0;
        }
    }
    return !g_bad;
}

/* Certify exterior background funnel on [R_star, inf) and compute M_adm, w0 bounds!
 * Also verifies FIRST-EXIT shooting of wt_lo (rho > rho_hi, ruling out earlier rho <= rho_lo)
 * and wt_hi (rho < rho_lo, ruling out earlier rho >= rho_hi). */
static int certify_background_and_tail(I sigma0, double wt_lo_d, double wt_hi_d,
                                       double R_star, TailCert *tc, I bg_at_R[NBG]) {
    double r_start = 0.0625; /* 1/16 */
    I r0 = ipt(r_start);
    I wt_iv = iiv(wt_lo_d, wt_hi_d);
    I wt2_iv = isq(wt_iv);
    BgOrigin orig;
    Aff bg_aff;
    I y[NBG], ybox[NBG];
    double r_cur;
    int i;

    memset(tc, 0, sizeof(*tc));
    for (i = 0; i < NBG; i++) bg_at_R[i] = ipt(0.0);

    /* 1. Integrate background over the full interval wt in [wt_lo, wt_hi] to R_star with Lohner QR */
    if (!certify_bg_origin(r0, sigma0, wt_iv, &orig, y)) return 0;
    aff_from_box(&bg_aff, NBG, y);
    for (r_cur = r_start; r_cur < R_star - 1e-12; ) {
        double h = step_size_at(r_cur);
        if (r_cur + h > R_star) h = R_star - r_cur;
        if (!bg_step_aff(ipt(r_cur), h, wt2_iv, &bg_aff, ybox)) return 0;
        if (!ipos(ybox[3])) return 0; /* phi > 0 on [0, R*] */
        r_cur += h;
    }
    aff_to_box(&bg_aff, y);
    for (i = 0; i < NBG; i++) bg_at_R[i] = y[i];

    /* 2. Compute bootstrap exterior bounds on [R_star, inf) */
    {
        I A_R = y[0], C_R = y[1], phi_R = y[3];
        I m_R = imul(ipt(0.5 * R_star), isub(ipt(1.0), iinv(A_R)));
        I c_R = idiv(C_R, A_R); /* e^{-(nu(R)+lam(R))} >= e^{-nu_inf} = c_inf */
        double phi_max = ihi(phi_R);
        /* Preliminary conservative bootstrap tolerances */
        double dm_boot = 1e-4;
        double dnu_boot = 1e-4;
        double rho_abs_max = 1.0;

        /* Refine bootstrap bounds in 3 passes */
        int pass;
        double M_lo = ilo(m_R), M_hi = ihi(m_R) + dm_boot;
        double delta_hi = dnu_boot;
        double kdec = 0.35;
        I M_iv = iiv(M_lo, M_hi);
        I c_inf_iv, w0_iv, kap_iv;
        double c1_f = 0.0, b_lo_f = 0.0, b_hi_f = 0.0, klo_f = 0.0, khi_f = 0.0;

        for (pass = 0; pass < 3; pass++) {
            /* exp(-delta_hi) >= 1 - delta_hi (computed via interval subtraction!) */
            I one_m_d = isub(ipt(1.0), ipt(delta_hi));
            if (!ipos(one_m_d)) return 0;
            I exp_m_d = iiv(ilo(one_m_d), 1.0);
            c_inf_iv = imul(c_R, exp_m_d);
            w0_iv = imul(wt_iv, isqrt(c_inf_iv));
            if (!(ihi(w0_iv) < 0.99 && ilo(w0_iv) > 0.1)) return 0;
            kap_iv = isqrt(isub(ipt(1.0), isq(w0_iv)));

            /* Choose exact dyadic funnel params:
             *   rho_lo(r) = -klo_f + c1_f/r - B_f/r^2
             *   rho_hi(r) = -khi_f + c1_f/r + B_f/r^2
             * Note c1 = -1 + M*(2 w0^2 - 1)/kappa. */
            {
                double wm = imid(w0_iv), km = imid(kap_iv), Mm = imid(M_iv);
                set_round_near();
                double c2_f, B2_f = 0.50;
                c1_f = -1.0 + Mm * (2.0 * wm * wm - 1.0) / km;
                c2_f = (c1_f*c1_f + c1_f - 2.0*Mm*km + 4.0*Mm*Mm*(3.0*wm*wm - 1.0)) / (2.0 * km);
                /* Slight safety margin on kappa endpoints so strict exit holds at u=0! */
                klo_f  = ihi(kap_iv) + 5e-5;
                khi_f  = ilo(kap_iv) - 5e-5;
                b_lo_f = c2_f - B2_f;
                b_hi_f = c2_f + B2_f;
                set_round_up();
                c1_f   = to_dyadic24(c1_f);
                klo_f  = to_dyadic24(klo_f);
                khi_f  = to_dyadic24(khi_f);
                b_lo_f = to_dyadic24(b_lo_f);
                b_hi_f = to_dyadic24(b_hi_f);
            }

            /* Verify funnel upper bound <= -kdec < 0 and |rho| <= rho_abs_max on [0, 1/R_star] using intervals */
            {
                I u_all = iiv(0.0, ihi(iinv(ipt(R_star))));
                I u2_all = isq(u_all);
                I rhi_all = iadd(ipt(-khi_f), iadd(imul(ipt(c1_f), u_all), imul(ipt(b_hi_f), u2_all)));
                I rlo_all = iadd(ipt(-klo_f), iadd(imul(ipt(c1_f), u_all), imul(ipt(b_lo_f), u2_all)));
                if (!(ihi(rhi_all) < -0.25)) return 0;
                kdec = ilo(ineg(rhi_all));
                if (!(ilo(imul(ipt(1.5), ipt(kdec))) > ihi(kap_iv) &&
                      ilo(imul(ipt(1.5), ipt(kdec))) > klo_f)) return 0;
                rho_abs_max = dmax(imag(rhi_all), imag(rlo_all));
            }

            /* Compute rigorous tail integrals using phi(r) <= phi_max * exp(-kdec*(r-R*))!
             * Integral: int_R^inf r^2 exp(-2 kdec (r - R)) dr = (R^2/(2k) + R/(2k^2) + 1/(4k^3))
             *           int_R^inf r   exp(-2 kdec (r - R)) dr = (R/(2k) + 1/(4k^2)) */
            {
                I kI = ipt(kdec), k2 = imul(kI, ipt(2.0));
                I R_I = ipt(R_star);
                I I1 = iadd(idiv(R_I, k2), iinv(isq(k2)));
                I I2 = iadd(idiv(isq(R_I), k2), iadd(idiv(iscale(R_I, 2.0), isq(k2)),
                                                     idiv(ipt(2.0), imul(k2, isq(k2)))));
                /* m'(r) = (1/2) r^2 ( (wt^2 C + 1) phi^2 + psi^2/A )
                 * On [R*, inf): C(r) <= C_R (since nu'>0!), 1/A <= 1, |psi| <= rho_abs_max * phi! */
                I C_max = ipt(ihi(C_R));
                I A_max = iinv(isub(ipt(1.0), idiv(ipt(2.0 * M_hi), R_I)));
                I coeff_m = iscale(iadd(iadd(imul(wt2_iv, C_max), ipt(1.0)), isq(ipt(rho_abs_max))), 0.5);
                I dm_new = imul(imul(coeff_m, isq(ipt(phi_max))), I2);
                /* (nu + lam)' = 2 r ( A wt^2 C phi^2 + psi^2 ) */
                I coeff_nu = iscale(iadd(imul(A_max, imul(wt2_iv, C_max)), isq(ipt(rho_abs_max))), 2.0);
                I dnu_new = imul(imul(coeff_nu, isq(ipt(phi_max))), I1);

                if (pass == 2) {
                    /* Final bootstrap check: new bounds must sit strictly inside assumed bounds! */
                    if (!(ihi(dm_new) <= dm_boot && ihi(dnu_new) <= delta_hi)) return 0;
                    M_iv = iiv(ilo(m_R), ihi(iadd(m_R, dm_new)));
                } else {
                    dm_boot  = ihi(dm_new) * 2.0 + 1e-12;
                    delta_hi = ihi(dnu_new) * 2.0 + 1e-12;
                    M_hi = ihi(m_R) + dm_boot;
                    M_iv = iiv(M_lo, M_hi);
                }
            }
        }

        /* 3. Verify strict exit of the rho-funnel AND nu' > 0 on ALL u in [0, 1/R_star]
         *    using 32 contiguous subintervals (and finite-resident-prefix conditions:
         *    kdec*R* > 1, 2*kdec*R* > 3, and 2*M_min/R*^2 > R**phi_max^2)! */
        {
            int nu_sub = 32, j;
            double u_grid[33];
            I one_m_d = isub(ipt(1.0), ipt(delta_hi));
            I exp_d;
            if (!ipos(one_m_d)) return 0;
            exp_d = iiv(1.0, ihi(iinv(one_m_d)));
            if (!(ilo(imul(ipt(kdec), ipt(R_star))) > 1.0)) return 0;
            if (!(ilo(imul(ipt(2.0), imul(ipt(kdec), ipt(R_star)))) > 3.0)) return 0;
            if (!(ilo(idiv(iscale(M_iv, 2.0), isq(ipt(R_star)))) >
                  ihi(imul(ipt(R_star), isq(ipt(phi_max)))))) return 0;

            u_grid[0] = 0.0;
            for (j = 1; j < nu_sub; j++) {
                u_grid[j] = ilo(idiv(ipt((double)j), imul(ipt((double)nu_sub), ipt(R_star))));
                if (u_grid[j] < u_grid[j - 1]) u_grid[j] = u_grid[j - 1];
            }
            u_grid[nu_sub] = ihi(iinv(ipt(R_star)));

            for (j = 0; j < nu_sub; j++) {
                I uI = iiv(u_grid[j], u_grid[j + 1]);
                /* e^{-lam} = 1 - 2 m u, A = 1 / (1 - 2 m u) */
                I Ainv_u = isub(ipt(1.0), imul(iscale(M_iv, 2.0), uI));
                if (!ipos(Ainv_u)) return 0;
                I A_u = iinv(Ainv_u);
                I w2_iv = imul(isq(w0_iv), exp_d);
                I one_m_2w2 = isub(ipt(1.0), iscale(w2_iv, 2.0));
                I M2 = isq(M_iv);
                I u2 = isq(uI);
                I rphi2_box = iiv(0.0, ihi(imul(ipt(R_star), isq(ipt(phi_max)))));

                int bar;
                for (bar = 0; bar < 2; bar++) {
                    I kI = ipt(bar == 0 ? khi_f : klo_f);
                    I bI = ipt(bar == 0 ? b_hi_f : b_lo_f);
                    I c1I = ipt(c1_f);
                    I rho_b = iadd(ineg(kI), iadd(imul(c1I, uI), imul(bI, u2)));
                    I t0 = isub(isub(ipt(1.0), w2_iv), isq(kI));
                    I t1 = iadd(imul(iscale(kI, 2.0), iadd(c1I, ipt(1.0))),
                                imul(iscale(M_iv, 2.0), one_m_2w2));
                    I t2 = isub(isub(imul(iscale(kI, 2.0), bI), c1I), isq(c1I));
                    t2 = iadd(t2, imul(iscale(M_iv, 2.0), imul(kI, A_u)));
                    t2 = iadd(t2, imul(iscale(M2, 4.0), imul(A_u, isub(one_m_2w2, imul(A_u, w2_iv)))));
                    t2 = isub(t2, imul(uI, iscale(iadd(imul(c1I, bI), imul(M_iv, imul(c1I, A_u))), 2.0)));
                    t2 = isub(t2, imul(u2, iadd(isq(bI), imul(iscale(M_iv, 2.0), imul(bI, A_u)))));
                    I lhs = iadd(t0, iadd(imul(uI, t1), iadd(imul(u2, t2), imul(rphi2_box, imul(A_u, rho_b)))));
                    if (bar == 0 && !ipos(lhs)) return 0;
                    if (bar == 1 && !ineg_s(lhs)) return 0;
                }
            }
        }

        /* 4. Rigorous FIRST-EXIT shooting verification at endpoints wt_lo and wt_hi!
         *    Requires phi > 0 on [0, R*], classifies FIRST exit from F on [R*, r_max_ext],
         *    and rules out any earlier opposite-side exit over every step enclosure [r_cur, r_next]! */
        {
            double r_max_ext = R_star + 45.0;
            int side;
            for (side = 0; side < 2; side++) {
                I ws = ipt(side == 0 ? wt_lo_d : wt_hi_d);
                I ws2 = isq(ws);
                BgOrigin o2;
                Aff bg_s;
                I ys[NBG], yb[NBG];
                int exited = 0;
                if (!certify_bg_origin(r0, sigma0, ws, &o2, ys)) return 0;
                aff_from_box(&bg_s, NBG, ys);
                /* Phase A: integrate strictly to R_star, certifying phi > 0 on every step */
                for (r_cur = r_start; r_cur < R_star - 1e-12; ) {
                    double h = step_size_at(r_cur);
                    if (r_cur + h > R_star) h = R_star - r_cur;
                    if (!bg_step_aff(ipt(r_cur), h, ws2, &bg_s, yb)) return 0;
                    if (!ipos(yb[3])) return 0;
                    r_cur += h;
                }
                aff_to_box(&bg_s, ys);
                if (!ipos(ys[3])) return 0;
                /* Check immediate first exit at r = R_star */
                {
                    I rlo_R, rhi_R, rho_R = idiv(ys[4], ys[3]);
                    eval_funnel_barriers(klo_f, khi_f, c1_f, b_lo_f, b_hi_f, ipt(R_star), &rlo_R, &rhi_R);
                    if (side == 0) {
                        if (ilo(rho_R) > ihi(rhi_R)) exited = 1;
                        else if (!(ilo(rho_R) > ihi(rlo_R))) return 0;
                    } else {
                        if (ihi(rho_R) < ilo(rlo_R)) exited = 1;
                        else if (!(ihi(rho_R) < ilo(rhi_R))) return 0;
                    }
                }
                /* Phase B: step outward past R_star until FIRST exit, ruling out opposite exit on every step */
                {
                    I rho_prev = idiv(ys[4], ys[3]);
                    for (r_cur = R_star; !exited && r_cur < r_max_ext; ) {
                        double h = step_size_at(r_cur);
                        double r_next = r_cur + h;
                        I rlo_st, rhi_st, rlo_en, rhi_en, rho_st, rho_en;
                        if (!bg_step_aff(ipt(r_cur), h, ws2, &bg_s, yb)) break;
                        if (!ipos(yb[3])) break;
                        rho_st = enclose_rho_step(ipt(r_cur), h, ws2, rho_prev, yb[0], yb[1], yb[3], yb[4]);
                        eval_funnel_barriers(klo_f, khi_f, c1_f, b_lo_f, b_hi_f, iiv(r_cur, r_next), &rlo_st, &rhi_st);
                        /* Rule out opposite earlier exit on the ENTIRE step [r_cur, r_next]! */
                        if (side == 0) {
                            if (!(ilo(rho_st) > ihi(rlo_st))) break;
                        } else {
                            if (!(ihi(rho_st) < ilo(rhi_st))) break;
                        }
                        aff_to_box(&bg_s, ys);
                        if (!ipos(ys[3])) break;
                        rho_en = idiv(ys[4], ys[3]);
                        eval_funnel_barriers(klo_f, khi_f, c1_f, b_lo_f, b_hi_f, ipt(r_next), &rlo_en, &rhi_en);
                        if (side == 0) {
                            if (ilo(rho_en) > ihi(rhi_en)) { exited = 1; break; }
                        } else {
                            if (ihi(rho_en) < ilo(rlo_en)) { exited = 1; break; }
                        }
                        rho_prev = rho_en;
                        r_cur = r_next;
                    }
                }
                if (!exited) return 0;
            }
        }

        tc->M_adm = M_iv;
        tc->w0 = w0_iv;
        tc->kappa = kap_iv;
        tc->c_inf = c_inf_iv;
        tc->c1_f = c1_f;
        tc->b_lo_f = b_lo_f;
        tc->b_hi_f = b_hi_f;
        tc->klo_f = klo_f;
        tc->khi_f = khi_f;
        tc->kdec = kdec;
        tc->rho_abs_max = rho_abs_max;
        tc->phi_max = phi_max;
        tc->delta_tail = delta_hi;
        tc->R_star = R_star;
    }
    return !g_bad;
}

/* ==================== Heuristic Riccati Witness (K0, K1, K2) Generator ==================== */
/* Generates exact dyadic 2x2 symmetric matrices K0, K1, K2 for M_tail(u) > 0.
 * Purely heuristic witness construction; ALL verification is done rigorously in interval arithmetic! */

static void solve3x3(double A[3][3], double b[3], double x[3]) {
    double M[3][4];
    int i, j, k;
    for (i = 0; i < 3; i++) {
        for (j = 0; j < 3; j++) M[i][j] = A[i][j];
        M[i][3] = b[i];
    }
    for (i = 0; i < 3; i++) {
        int piv = i;
        for (k = i + 1; k < 3; k++) if (dabs(M[k][i]) > dabs(M[piv][i])) piv = k;
        if (piv != i) for (j = i; j < 4; j++) { double t = M[i][j]; M[i][j] = M[piv][j]; M[piv][j] = t; }
        double d = M[i][i];
        for (j = i; j < 4; j++) M[i][j] /= d;
        for (k = 0; k < 3; k++) if (k != i) {
            double f = M[k][i];
            for (j = i; j < 4; j++) M[k][j] -= f * M[i][j];
        }
    }
    for (i = 0; i < 3; i++) x[i] = M[i][3];
}

/* Solve (Q0 + K0)^T X + X (Q0 + K0) = RHS for symmetric 2x2 X = [x0, x1; x1, x2] */
static void solve_lyap2(double w0, double K0[3], double R[3], double X[3]) {
    /* Let M = Q0 + K0 = [[K0[0], K0[1]+w0], [K0[1]-w0, K0[2]]].
     * (M^T X + X M) for symmetric X = [[a, b], [b, d]]:
     *   (0,0): 2 m00 a + 2 m10 b = R0
     *   (0,1): m01 a + (m00 + m11) b + m10 d = R1
     *   (1,1): 2 m01 b + 2 m11 d = R2 */
    double m00 = K0[0], m01 = K0[1] + w0, m10 = K0[1] - w0, m11 = K0[2];
    double A[3][3] = {
        { 2.0 * m00, 2.0 * m10, 0.0 },
        { m01,       m00 + m11, m10 },
        { 0.0,       2.0 * m01, 2.0 * m11 }
    };
    solve3x3(A, R, X);
}

static __attribute__((noinline)) void build_riccati_witness(double w0, double M, double lam_phys,
                                                            double K0[3], double K1[3], double K2[3]) {
    double k0, delta, c1, c2;
    int it, i;
    set_round_near();
    k0 = nsqrt_guess(1.0 - w0 * w0);
    set_round_near();
    delta = 0.75 * (1.0 - w0) * (1.0 - w0);
    if (lam_phys > 0.0 && delta > 0.5 * (1.0 - w0 * w0 - lam_phys))
        delta = 0.5 * (1.0 - w0 * w0 - lam_phys);

    /* Start Newton/Kleinman iteration for K0 from exact closed-form K_inf */
    K0[0] = k0 * (1.0 + 2.0 * w0 * w0);
    K0[1] = w0 * (1.0 - 2.0 * w0 * w0);
    K0[2] = k0 * (1.0 - 2.0 * w0 * w0);

    /* Target V0_0 - lam_phys*I - delta*I */
    {
        double V0[3] = { 1.0 + 2.0 * w0 * w0 - lam_phys - delta, 2.0 * w0 * k0,
                         1.0 - 2.0 * w0 * w0 - lam_phys - delta };
        for (it = 0; it < 20; it++) {
            double a = K0[0], b = K0[1], d = K0[2];
            double res[3] = {
                (a*a + b*b - 2.0*w0*b) - V0[0],
                (b*(a+d) + w0*(a-d))   - V0[1],
                (b*b + d*d + 2.0*w0*b) - V0[2]
            };
            double dK[3];
            double neg_res[3] = { -res[0], -res[1], -res[2] };
            solve_lyap2(w0, K0, neg_res, dK);
            for (i = 0; i < 3; i++) K0[i] += dK[i];
        }
    }

    c1 = -1.0 + M * (2.0 * w0 * w0 - 1.0) / k0;
    c2 = (c1*c1 + c1 - 2.0*M*k0 + 4.0*M*M*(3.0*w0*w0 - 1.0)) / (2.0 * k0);
    {
        double q1 = 2.0 * M * w0, q2 = 4.0 * M * M * w0;
        /* -lam_phys * A^2 = -lam_phys * (1 + 4 M u + 12 M^2 u^2 + ...) */
        double V1[3] = {
            2.0 * M * (1.0 + 4.0 * w0 * w0) - 4.0 * M * lam_phys,
            2.0 * M * w0 * (3.0 - 4.0 * w0 * w0) / k0,
            2.0 * M * (1.0 - 4.0 * w0 * w0) - 4.0 * M * lam_phys
        };
        double V2[3] = {
            4.0 * M * M * (6.0 * w0 * w0 + 1.0) - 12.0 * M * M * lam_phys,
            -2.0 * w0 * (c2 + 2.0 * M * (c1 + 1.0) - 4.0 * M * M * k0),
            -4.0 * M * M + 2.0 * (c1 * c1 - 2.0 * k0 * c2) + 4.0 * c1 + 2.0 - 12.0 * M * M * lam_phys
        };
        /* K0 Q1 - Q1 K0 = [[-2 q1 K0[1], q1(K0[0]-K0[2])], [..., 2 q1 K0[1]]] */
        double rhs1[3] = {
            V1[0] - (-2.0 * q1 * K0[1]),
            V1[1] - (q1 * (K0[0] - K0[2])),
            V1[2] - (2.0 * q1 * K0[1])
        };
        solve_lyap2(w0, K0, rhs1, K1);

        /* rhs2 = V2 - K1 - K1^2 - (K0 Q2 - Q2 K0) - (K1 Q1 - Q1 K1) */
        double k1a = K1[0], k1b = K1[1], k1d = K1[2];
        double rhs2[3] = {
            V2[0] - k1a - (k1a*k1a + k1b*k1b) - (-2.0*q2*K0[1]) - (-2.0*q1*k1b),
            V2[1] - k1b - (k1b*(k1a+k1d))     - (q2*(K0[0]-K0[2])) - (q1*(k1a-k1d)),
            V2[2] - k1d - (k1b*k1b + k1d*k1d) - (2.0*q2*K0[1]) - (2.0*q1*k1b)
        };
        solve_lyap2(w0, K0, rhs2, K2);
    }
    set_round_up();
    for (i = 0; i < 3; i++) {
        K0[i] = to_dyadic24(K0[i]);
        K1[i] = to_dyadic24(K1[i]);
        K2[i] = to_dyadic24(K2[i]);
    }
}

/* ==================== Certified Riccati Tail Trap Verification ==================== */
/* Verifies M_tail(u) = V0(u) + K'(r) - K(u)^2 - (K(u) Q(u) - Q(u) K(u)) > 0
 * for ALL u = 1/r in [0, 1/R_star] using ONLY certified exterior funnel bounds! */
static int certify_riccati_tail(const TailCert *tc, const double K0[3],
                                const double K1[3], const double K2[3],
                                I lam_shift, double *min_eig_out) {
    int nsub = 512, j;
    double u_grid[513];
    double min_eig = 1e100;
    double phi_max = tc->phi_max;
    double kdec = tc->kdec;
    double R_star = tc->R_star;
    I phi_box = iiv(0.0, phi_max);
    I phi2_box = isq(phi_box);
    I one_m_d = isub(ipt(1.0), ipt(tc->delta_tail));
    /* Bounds on r^k * phi^m on [R*, inf):
     *   r*phi(r)   <= R* * phi_max  (since kdec*R* > 1)
     *   r^2*phi^2  <= R*^2 * phi_max^2  (since kdec*R* > 1)
     *   r^2*phi^4  <= R*^2 * phi_max^4  (since 2*kdec*R* > 1) */
    if (!(ilo(imul(ipt(kdec), ipt(R_star))) > 1.0)) return 0;
    if (!ipos(one_m_d)) return 0;
    I rphi_box  = iiv(0.0, ihi(imul(ipt(R_star), ipt(phi_max))));
    I r2p2_box  = isq(rphi_box);
    I r2p4_box  = imul(r2p2_box, phi2_box);
    I exp_d = iiv(1.0, ihi(iinv(one_m_d)));

    u_grid[0] = 0.0;
    for (j = 1; j < nsub; j++) {
        u_grid[j] = ilo(idiv(ipt((double)j), imul(ipt((double)nsub), ipt(R_star))));
        if (u_grid[j] < u_grid[j - 1]) u_grid[j] = u_grid[j - 1];
    }
    u_grid[nsub] = ihi(iinv(ipt(R_star)));

    for (j = 0; j < nsub; j++) {
        I uI = iiv(u_grid[j], u_grid[j + 1]);
        I u2 = isq(uI), u3 = imul(u2, uI);
        I Ainv = isub(ipt(1.0), imul(iscale(tc->M_adm, 2.0), uI));
        if (!ipos(Ainv)) return 0;
        I A = iinv(Ainv);
        I A2 = isq(A);
        I w2C = imul(isq(tc->w0), imul(A, exp_d)); /* wt^2 C = w0^2 A e^{nu_inf-(nu+lam)} */
        I A2C_w2 = imul(A, w2C); /* A^2 * wt^2 C */
        I AC_w2  = imul(A, w2C); /* wait: wt^2 A C = A * w2C */
        I q = imul(tc->w0, imul(A, isqrt(exp_d))); /* wt H = w0 sqrt(A * A e^d) = w0 A sqrt(e^d) */
        I q2 = isq(q);
        /* H^2 = A * C = c_inf * A^2 * e^{nu_inf - (nu + lam)} */
        I lamH2 = izero_exact(lam_shift) ? ipt(0.0) : imul(lam_shift, imul(tc->c_inf, imul(A2, exp_d)));

        /* Certified rho(r) in [rho_lo(u), rho_hi(u)] on this u-subinterval! */
        I rlo = iadd(ipt(-tc->klo_f), iadd(imul(ipt(tc->c1_f), uI), imul(ipt(tc->b_lo_f), u2)));
        I rhi = iadd(ipt(-tc->khi_f), iadd(imul(ipt(tc->c1_f), uI), imul(ipt(tc->b_hi_f), u2)));
        I rho = ihull(rlo, rhi);
        I rho2 = isq(rho);
        I psi_box = imul(rho, phi_box);
        I psi2_box = isq(psi_box);
        I rphi_psi = imul(rphi_box, psi_box); /* r phi psi = (r phi) * (rho phi) */
        I r2p2_psi2 = imul(r2p2_box, psi2_box);

        /* m11 = V11 - q^2:
         * Exact formula:
         *   V11 - q^2 = 2 wt^2 A C + A - (A-1)^2/(4 r^2)
         *             + (1/4)*(-2 r^2 phi^4 A (wt^2 A C) - r^2 phi^4 A^2 + 6 r^2 phi^2 A psi^2
         *                      + 12 r phi A psi + 2 phi^2 A (wt^2 A C) + 2 phi^2 A^2 - 6 phi^2 A - 6 A psi^2)
         * Note: (A-1)^2/(4 r^2) = (2 M A u)^2 * u^2 / 4 = M^2 A^2 u^4! */
        I m11 = iadd(iscale(AC_w2, 2.0), A);
        m11 = isub(m11, imul(isq(tc->M_adm), imul(A2, isq(u2))));
        {
            I corr = ipt(0.0);
            corr = iadd(corr, iscale(imul(r2p4_box, imul(A, AC_w2)), -2.0));
            corr = isub(corr, imul(r2p4_box, A2));
            corr = iadd(corr, iscale(imul(r2p2_psi2, A), 6.0));
            corr = iadd(corr, iscale(imul(rphi_psi, A), 12.0));
            corr = iadd(corr, iscale(imul(phi2_box, imul(A, AC_w2)), 2.0));
            corr = iadd(corr, iscale(imul(phi2_box, A2), 2.0));
            corr = iadd(corr, iscale(imul(phi2_box, A), -6.0));
            corr = iadd(corr, iscale(imul(A, psi2_box), -6.0));
            m11 = isub(iadd(m11, iscale(corr, 0.25)), lamH2);
        }

        /* V12 = 2 q * (r^2 phi^3 A psi + r phi^2 A - phi A psi - rho - u) */
        I v12;
        {
            I t = isub(ineg(rho), uI);
            t = iadd(t, imul(imul(r2p2_box, phi_box), imul(A, psi_box)));
            t = iadd(t, imul(rphi_box, imul(phi_box, A)));
            t = isub(t, imul(phi_box, imul(A, psi_box)));
            v12 = imul(iscale(q, 2.0), t);
        }

        /* m22 = V22 - q^2:
         * Note wt^2 A C - q^2 = 0 identically!
         * Remaining: -A + 2 rho^2 + 4 rho u + (2 - (A-1)(A+7)/4) u^2 + O(phi^2) */
        I m22 = isub(iadd(iscale(rho2, 2.0), iscale(imul(rho, uI), 4.0)), A);
        {
            I Am1 = imul(iscale(tc->M_adm, 2.0), imul(A, uI)); /* A - 1 = 2 M A u */
            I cent = isub(ipt(2.0), iscale(imul(Am1, iadd(A, ipt(7.0))), 0.25));
            m22 = iadd(m22, imul(cent, u2));
        }
        {
            I corr = ipt(0.0);
            corr = iadd(corr, iscale(imul(r2p4_box, imul(A, AC_w2)), 1.5));
            corr = iadd(corr, iscale(imul(r2p4_box, A2), -0.25));
            corr = iadd(corr, iscale(imul(r2p2_psi2, A), -0.5));
            corr = isub(corr, imul(rphi_psi, A));
            corr = iadd(corr, iscale(imul(phi2_box, imul(A, AC_w2)), -1.5));
            corr = iadd(corr, iscale(imul(phi2_box, A2), 0.5));
            corr = iadd(corr, iscale(imul(phi2_box, A), 0.5));
            corr = iadd(corr, iscale(imul(A, psi2_box), 0.5));
            m22 = isub(iadd(m22, corr), lamH2);
        }
        (void)A2C_w2; (void)q2;

        /* Evaluate K(u) = K0 + K1 u + K2 u^2 and K'(r) = -K1 u^2 - 2 K2 u^3 */
        {
            I ka = iadd(ipt(K0[0]), iadd(imul(ipt(K1[0]), uI), imul(ipt(K2[0]), u2)));
            I kb = iadd(ipt(K0[1]), iadd(imul(ipt(K1[1]), uI), imul(ipt(K2[1]), u2)));
            I kd = iadd(ipt(K0[2]), iadd(imul(ipt(K1[2]), uI), imul(ipt(K2[2]), u2)));
            I kpa = isub(ineg(imul(ipt(K1[0]), u2)), imul(ipt(2.0 * K2[0]), u3));
            I kpb = isub(ineg(imul(ipt(K1[1]), u2)), imul(ipt(2.0 * K2[1]), u3));
            I kpd = isub(ineg(imul(ipt(K1[2]), u2)), imul(ipt(2.0 * K2[2]), u3));

            /* M_tail = V0 + K' - K^2 - (K Q - Q K)
             * K^2 = [[ka^2+kb^2, kb(ka+kd)], [..., kb^2+kd^2]]
             * K Q - Q K = [[-2 q kb, q(ka-kd)], [..., 2 q kb]] */
            Sym2 Mt;
            double lmin = 0.0;
            Mt.a = isub(iadd(m11, kpa), isub(iadd(isq(ka), isq(kb)), iscale(imul(q, kb), 2.0)));
            Mt.b = isub(iadd(v12, kpb), iadd(imul(kb, iadd(ka, kd)), imul(q, isub(ka, kd))));
            Mt.d = isub(iadd(m22, kpd), iadd(iadd(isq(kb), isq(kd)), iscale(imul(q, kb), 2.0)));
            if (!sym2_posdef(Mt, &lmin)) return 0;
            if (lmin < min_eig) min_eig = lmin;
        }
    }
    if (min_eig_out) *min_eig_out = min_eig;
    return !g_bad;
}

/* ==================== Full Mode-Count Certification at One sigma_0 ==================== */

typedef struct {
    int passed;
    int n_modes;
    I r_zero;
    double rk_eig_lo;
    double mtail_eig_lo;
    double max_symp_rad;
    TailCert tc;
} ModeCert;

static int certify_star_modes_sh(I sigma0, double wt_lo, double wt_hi, double R_star,
                                 int expected_modes, int sab_drop_k12, double sab_v12_scale,
                                 I lam_shift, ModeCert *mc) {
    double r_start = 0.0625;
    I r0 = ipt(r_start);
    I wt_iv = iiv(wt_lo, wt_hi);
    BgOrigin orig;
    Aff bg_aff, plk_aff;
    I bg_at_R[NBG], y[NFULL], plk[5], symp;
    int step = 0, n_zeros = 0, prev_sign = 1; /* y1 = det(U) > 0 on (0, r0] */
    double r_cur;
    I r_zero = ipt(0.0);
    double max_symp = 0.0;

    memset(mc, 0, sizeof(*mc));
    g_bad = 0;

    /* Step 1: Certify background & exterior funnel */
    if (!certify_background_and_tail(sigma0, wt_lo, wt_hi, R_star, &mc->tc, bg_at_R)) return 0;

    /* Step 2: Certify origin [0, r0] for background + Plucker coords (and det(U)/r^3 > 0!) */
    if (!certify_bg_origin(r0, sigma0, wt_iv, &orig, y)) return 0;
    if (!certify_puls_origin(r0, wt_iv, &orig, lam_shift, y)) return 0;
    aff_from_box(&bg_aff, NBG, y);
    aff_from_box(&plk_aff, 5, y + 5);
    symp = y[10];

    /* Step 3: Integrate coupled background + 5-var Plucker compound system from r0 to R_star! */
    for (r_cur = r_start; r_cur < R_star - 1e-12; step++) {
        double h = step_size_at(r_cur);
        if (r_cur + h > R_star) h = R_star - r_cur;
        I r = ipt(r_cur);
        I det_end, det_box, ddet_box, plk_inv;
        if (!full_step_aff(r, h, wt_iv, &bg_aff, &plk_aff, &symp, &det_box, &ddet_box,
                           sab_v12_scale, lam_shift)) return 0;
        aff_to_box(&plk_aff, plk);

        /* Verify BOTH Lagrangian symplectic defect (0 in y2 + y5) AND Plucker quadratic invariant
         * (0 in y1*y6 + y2^2 + y3*y4) at EVERY step! */
        if (!iin0(symp)) return 0;
        plk_inv = iadd(imul(plk[0], plk[4]), iadd(isq(plk[1]), imul(plk[2], plk[3])));
        if (!iin0(plk_inv)) return 0;
        if (imag(plk_inv) > max_symp) max_symp = imag(plk_inv);

        det_end = plk[0]; /* y1 = det(U) directly with ZERO subtraction! */

        if (prev_sign == 1) {
            if (ipos(det_box)) {
                /* Strictly positive on entire step */
            } else if (ineg_s(det_end)) {
                if (!ineg_s(ddet_box)) return 0;
                n_zeros++;
                r_zero = iiv(r_cur, r_cur + h);
                prev_sign = -1;
            } else {
                /* Entering crossing bracket (det_end straddles 0): require y1_prime < 0! */
                if (!ineg_s(ddet_box)) return 0;
                r_zero = iiv(r_cur, r_cur + h);
                prev_sign = 0;
            }
        } else if (prev_sign == 0) {
            if (!ineg_s(ddet_box)) return 0;
            r_zero = iiv(ilo(r_zero), r_cur + h);
            if (ineg_s(det_end)) {
                n_zeros++;
                prev_sign = -1;
            }
        } else {
            if (ineg_s(det_box)) {
                /* Strictly negative on entire step */
            } else {
                return 0;
            }
        }
        r_cur += h;

        /* Exact power-of-2 rescaling of the 5-vector Plucker Aff */
        scale_plucker_aff(&plk_aff, &symp);
    }
    aff_to_box(&plk_aff, plk);

    /* Step 4: Build Riccati witness (K0, K1, K2), verify R(R*) + K(R*) > 0 AND M_tail > 0!
     * Riccati matrix directly from Plucker coords (ZERO matrix inversion, ZERO cancellation!):
     *   R11 = -y4 / y1,  R12 = R21 = y2 / y1,  R22 = y3 / y1! */
    {
        double K0[3], K1[3], K2[3];
        build_riccati_witness(imid(mc->tc.w0), imid(mc->tc.M_adm),
                              imid(lam_shift) * imid(mc->tc.c_inf), K0, K1, K2);
        if (sab_drop_k12) {
            K1[0] = K1[1] = K1[2] = 0.0;
            K2[0] = K2[1] = K2[2] = 0.0;
        }

        /* Exact affine projective ratios from plk_aff = mid + Q*z (cancels common scaling mode!):
         *   y_k / y_1 = m_k / m_1 + sum_j (m_1 Q_{k,j} - m_k Q_{0,j}) z_j / (m_1 y_1).
         * Exact linear Plucker determinant of R + K (on Plucker quadric y1*y6 + y2^2 + y3*y4 = 0):
         *   det(R + K) = (y_6 - k_d y_4 - 2 k_b y_2 + k_a y_3) / y_1 + (k_a k_d - k_b^2). */
        I y1 = plk[0];
        if (iin0(y1)) return 0;
        I m1 = ipt(plk_aff.mid[0]);
        if (iin0(m1)) return 0;
        I inv_m1_y1 = iinv(imul(m1, y1));
        I rat[4];
        {
            int kk, jj;
            for (kk = 1; kk <= 3; kk++) {
                I mk = ipt(plk_aff.mid[kk]);
                I num = ipt(0.0);
                for (jj = 0; jj < 5; jj++) {
                    I coeff = isub(imul(m1, ipt(plk_aff.Q[kk][jj])), imul(mk, ipt(plk_aff.Q[0][jj])));
                    num = iadd(num, imul(coeff, plk_aff.z[jj]));
                }
                rat[kk] = iadd(idiv(mk, m1), imul(num, inv_m1_y1));
            }
        }
        I R11 = ineg(rat[3]), R22 = rat[2];
        I uR = iinv(ipt(R_star)), uR2 = isq(uR);
        I ka = iadd(ipt(K0[0]), iadd(imul(ipt(K1[0]), uR), imul(ipt(K2[0]), uR2)));
        I kb = iadd(ipt(K0[1]), iadd(imul(ipt(K1[1]), uR), imul(ipt(K2[1]), uR2)));
        I kd = iadd(ipt(K0[2]), iadd(imul(ipt(K1[2]), uR), imul(ipt(K2[2]), uR2)));
        I rka = iadd(R11, ka), rkd = iadd(R22, kd), tr_rk = iadd(rka, rkd);
        I Lm = iadd(ipt(plk_aff.mid[4]),
                    iadd(ineg(imul(kd, ipt(plk_aff.mid[3]))),
                         iadd(ineg(iscale(imul(kb, ipt(plk_aff.mid[1])), 2.0)),
                              imul(ka, ipt(plk_aff.mid[2])))));
        I num_det = ipt(0.0);
        {
            int jj;
            for (jj = 0; jj < 5; jj++) {
                I Lq = iadd(ipt(plk_aff.Q[4][jj]),
                            iadd(ineg(imul(kd, ipt(plk_aff.Q[3][jj]))),
                                 iadd(ineg(iscale(imul(kb, ipt(plk_aff.Q[1][jj])), 2.0)),
                                      imul(ka, ipt(plk_aff.Q[2][jj])))));
                I coeff = isub(imul(m1, Lq), imul(Lm, ipt(plk_aff.Q[0][jj])));
                num_det = iadd(num_det, imul(coeff, plk_aff.z[jj]));
            }
        }
        I det_rk = iadd(iadd(idiv(Lm, m1), imul(num_det, inv_m1_y1)), isub(imul(ka, kd), isq(kb)));
        if (!ipos(rka) || !ipos(det_rk) || !ipos(tr_rk)) return 0;
        /* Exact smaller eigenvalue of symmetric 2x2 A > 0:
         *   lambda_min = 2*det / (tr + sqrt(tr^2 - 4*det)), with tr^2 - 4*det >= 0 always. */
        {
            I disc_raw = isub(isq(tr_rk), iscale(det_rk, 4.0));
            I disc = iiv(dmax(0.0, ilo(disc_raw)), dmax(0.0, ihi(disc_raw)));
            I lmin_rk = idiv(iscale(det_rk, 2.0), iadd(tr_rk, isqrt(disc)));
            if (!ipos(lmin_rk)) return 0;
            mc->rk_eig_lo = ilo(lmin_rk);
        }
        if (!certify_riccati_tail(&mc->tc, K0, K1, K2, lam_shift, &mc->mtail_eig_lo)) return 0;
    }

    if (prev_sign == 0 || n_zeros != expected_modes) return 0;
    mc->passed = 1;
    mc->n_modes = n_zeros;
    mc->r_zero = r_zero;
    mc->max_symp_rad = max_symp;
    return !g_bad;
}

static int certify_star_modes(I sigma0, double wt_lo, double wt_hi, double R_star,
                              int expected_modes, int sab_drop_k12, double sab_v12_scale,
                              ModeCert *mc) {
    return certify_star_modes_sh(sigma0, wt_lo, wt_hi, R_star,
                                 expected_modes, sab_drop_k12, sab_v12_scale, ipt(0.0), mc);
}

/* ==================== Section 2: Certified Kaup Turning Point (Jet2) ==================== */
/*
 * 2-variable Jet2 over intervals:
 *   f(s, w) = v + s*ds + w*dw + (1/2) ss*ds^2 + sw*ds*dw + (1/2) ww*dw^2
 * Used to certify M'(sigma_L) > 0, M'(sigma_R) < 0, and M''(sigma) < 0 on [sigma_L, sigma_R]
 * with rigorous exponential-barrier tail derivative bounds!
 */

typedef struct { I v, s, w, ss, sw, ww; } J2;

static J2 jpt(I a) {
    J2 r; I z = ipt(0.0);
    r.v = a; r.s = r.w = r.ss = r.sw = r.ww = z;
    return r;
}
static J2 jadd(J2 a, J2 b) {
    J2 r;
    r.v = iadd(a.v, b.v); r.s = iadd(a.s, b.s); r.w = iadd(a.w, b.w);
    r.ss = iadd(a.ss, b.ss); r.sw = iadd(a.sw, b.sw); r.ww = iadd(a.ww, b.ww);
    return r;
}
static J2 jneg(J2 a) {
    J2 r;
    r.v = ineg(a.v); r.s = ineg(a.s); r.w = ineg(a.w);
    r.ss = ineg(a.ss); r.sw = ineg(a.sw); r.ww = ineg(a.ww);
    return r;
}
static J2 jsub(J2 a, J2 b) { return jadd(a, jneg(b)); }
static J2 jscale(J2 a, I c) {
    J2 r;
    r.v = imul(a.v, c); r.s = imul(a.s, c); r.w = imul(a.w, c);
    r.ss = imul(a.ss, c); r.sw = imul(a.sw, c); r.ww = imul(a.ww, c);
    return r;
}
static J2 jmul(J2 a, J2 b) {
    J2 r;
    r.v  = imul(a.v, b.v);
    r.s  = iadd(imul(a.s, b.v), imul(a.v, b.s));
    r.w  = iadd(imul(a.w, b.v), imul(a.v, b.w));
    r.ss = iadd(imul(a.ss, b.v), iadd(iscale(imul(a.s, b.s), 2.0), imul(a.v, b.ss)));
    r.sw = iadd(imul(a.sw, b.v), iadd(iadd(imul(a.s, b.w), imul(a.w, b.s)), imul(a.v, b.sw)));
    r.ww = iadd(imul(a.ww, b.v), iadd(iscale(imul(a.w, b.w), 2.0), imul(a.v, b.ww)));
    return r;
}
static J2 jsq(J2 a) { return jmul(a, a); }
static J2 jinv(J2 b) {
    J2 r;
    I iv = iinv(b.v), iv2 = isq(iv), iv3 = imul(iv2, iv);
    r.v  = iv;
    r.s  = ineg(imul(b.s, iv2));
    r.w  = ineg(imul(b.w, iv2));
    r.ss = iadd(ineg(imul(b.ss, iv2)), iscale(imul(isq(b.s), iv3), 2.0));
    r.sw = iadd(ineg(imul(b.sw, iv2)), iscale(imul(imul(b.s, b.w), iv3), 2.0));
    r.ww = iadd(ineg(imul(b.ww, iv2)), iscale(imul(isq(b.w), iv3), 2.0));
    return r;
}
/* Jet2 Taylor polynomial of degree PJET = 8 for the 4-var background ODE (A, C, phi, psi) */
#define PJET 8
typedef struct { J2 c[PJET + 1]; } TJ2;

static J2 tj_mul_k(const TJ2 *a, const TJ2 *b, int k) {
    J2 s = jpt(ipt(0.0));
    int j;
    for (j = 0; j <= k; j++) s = jadd(s, jmul(a->c[j], b->c[k - j]));
    return s;
}

static J2 tj_eval(const TJ2 *a, int deg, I x) {
    J2 s = a->c[deg];
    int k;
    for (k = deg - 1; k >= 0; k--) s = jadd(jscale(s, x), a->c[k]);
    return s;
}

static void j2_bg_rhs(I r, J2 wt2, const J2 y[4], J2 dy[4]) {
    J2 A = y[0], C = y[1], phi = y[2], psi = y[3];
    I invr = iinv(r);
    J2 one = jpt(ipt(1.0));
    J2 Am1 = jsub(A, one);
    J2 phi2 = jsq(phi), psi2 = jsq(psi), w2C = jmul(wt2, C);
    J2 tA = jadd(jmul(A, jmul(jadd(w2C, one), phi2)), psi2);
    J2 tC = jadd(jmul(A, jmul(jsub(w2C, one), phi2)), psi2);
    J2 hd = jsub(jscale(Am1, invr), jscale(jmul(A, phi2), r));

    dy[0] = jadd(jscale(jmul(A, jneg(Am1)), invr), jscale(jmul(A, tA), r));
    dy[1] = jsub(jscale(jneg(jmul(C, Am1)), invr), jscale(jmul(C, tC), r));
    dy[2] = psi;
    dy[3] = jsub(jneg(jmul(jadd(jpt(iscale(invr, 2.0)), hd), psi)),
                 jmul(jmul(A, jsub(w2C, one)), phi));
}

static __attribute__((noinline)) void j2_bg_taylor(I r0, J2 wt2, const J2 y0[4], TJ2 y[4]) {
    TJ2 tphi2, tpsi2, tw2C, tAm1, t_w2Cp1_p2, t_w2Cm1_p2, t_tA, t_tC, t_hd;
    TJ2 t_A_Am1, t_C_Am1, t_Aw2Cm1, t_rA, t_rC, t_2invr_hd;
    I tinvr[PJET + 1];
    J2 one = jpt(ipt(1.0)), zero = jpt(ipt(0.0));
    int k, i;

    for (i = 0; i < 4; i++) {
        for (k = 0; k <= PJET; k++) y[i].c[k] = zero;
        y[i].c[0] = y0[i];
    }
    tinvr[0] = iinv(r0);
    for (k = 1; k <= PJET; k++) tinvr[k] = ineg(imul(tinvr[k - 1], tinvr[0]));

    for (k = 0; k <= PJET; k++) {
        tphi2.c[k] = tpsi2.c[k] = tw2C.c[k] = tAm1.c[k] = zero;
        t_w2Cp1_p2.c[k] = t_w2Cm1_p2.c[k] = t_tA.c[k] = t_tC.c[k] = t_hd.c[k] = zero;
        t_A_Am1.c[k] = t_C_Am1.c[k] = t_Aw2Cm1.c[k] = t_rA.c[k] = t_rC.c[k] = t_2invr_hd.c[k] = zero;
    }

    for (k = 0; k < PJET; k++) {
        I inv_kp1 = irat(1, k + 1);
        tphi2.c[k] = tj_mul_k(&y[2], &y[2], k);
        tpsi2.c[k] = tj_mul_k(&y[3], &y[3], k);
        tw2C.c[k]  = jmul(wt2, y[1].c[k]);
        tAm1.c[k]  = (k == 0) ? jsub(y[0].c[0], one) : y[0].c[k];

        {
            TJ2 tp1 = tw2C, tm1 = tw2C;
            tp1.c[0] = jadd(tp1.c[0], one);
            tm1.c[0] = jsub(tm1.c[0], one);
            t_w2Cp1_p2.c[k] = tj_mul_k(&tp1, &tphi2, k);
            t_w2Cm1_p2.c[k] = tj_mul_k(&tm1, &tphi2, k);
            t_Aw2Cm1.c[k]   = tj_mul_k(&y[0], &tm1, k);
        }
        t_tA.c[k] = jadd(tj_mul_k(&y[0], &t_w2Cp1_p2, k), tpsi2.c[k]);
        t_tC.c[k] = jadd(tj_mul_k(&y[0], &t_w2Cm1_p2, k), tpsi2.c[k]);
        t_rA.c[k] = (k == 0) ? jscale(y[0].c[0], r0) : jadd(jscale(y[0].c[k], r0), y[0].c[k - 1]);
        t_rC.c[k] = (k == 0) ? jscale(y[1].c[0], r0) : jadd(jscale(y[1].c[k], r0), y[1].c[k - 1]);
        {
            J2 s_inv = zero;
            int j;
            for (j = 0; j <= k; j++) s_inv = jadd(s_inv, jscale(tAm1.c[j], tinvr[k - j]));
            t_hd.c[k] = jsub(s_inv, tj_mul_k(&t_rA, &tphi2, k));
        }
        t_A_Am1.c[k] = tj_mul_k(&y[0], &tAm1, k);
        t_C_Am1.c[k] = tj_mul_k(&y[1], &tAm1, k);
        t_2invr_hd.c[k] = jadd(jpt(iscale(tinvr[k], 2.0)), t_hd.c[k]);

        {
            J2 a_inv = zero, c_inv = zero;
            int j;
            for (j = 0; j <= k; j++) {
                a_inv = jadd(a_inv, jscale(t_A_Am1.c[j], tinvr[k - j]));
                c_inv = jadd(c_inv, jscale(t_C_Am1.c[j], tinvr[k - j]));
            }
            J2 dA = jadd(jneg(a_inv), tj_mul_k(&t_rA, &t_tA, k));
            J2 dC = jsub(jneg(c_inv), tj_mul_k(&t_rC, &t_tC, k));
            J2 dphi = y[3].c[k];
            J2 dpsi = jsub(jneg(tj_mul_k(&t_2invr_hd, &y[3], k)), tj_mul_k(&t_Aw2Cm1, &y[2], k));
            y[0].c[k + 1] = jscale(dA, inv_kp1);
            y[1].c[k + 1] = jscale(dC, inv_kp1);
            y[2].c[k + 1] = jscale(dphi, inv_kp1);
            y[3].c[k + 1] = jscale(dpsi, inv_kp1);
        }
    }
}

static int j2_isubset(J2 a, J2 b) {
    return isubset(a.v, b.v) && isubset(a.s, b.s) && isubset(a.w, b.w) &&
           isubset(a.ss, b.ss) && isubset(a.sw, b.sw) && isubset(a.ww, b.ww);
}
static J2 j2_hull(J2 a, J2 b) {
    J2 r;
    r.v = ihull(a.v, b.v); r.s = ihull(a.s, b.s); r.w = ihull(a.w, b.w);
    r.ss = ihull(a.ss, b.ss); r.sw = ihull(a.sw, b.sw); r.ww = ihull(a.ww, b.ww);
    return r;
}
static J2 j2_widen(J2 a, double f, double eps) {
    J2 r;
    r.v  = iadd(a.v,  isym(f * iwid(a.v)  + eps * (1.0 + imag(a.v))));
    r.s  = iadd(a.s,  isym(f * iwid(a.s)  + eps * (1.0 + imag(a.s))));
    r.w  = iadd(a.w,  isym(f * iwid(a.w)  + eps * (1.0 + imag(a.w))));
    r.ss = iadd(a.ss, isym(f * iwid(a.ss) + eps * (1.0 + imag(a.ss))));
    r.sw = iadd(a.sw, isym(f * iwid(a.sw) + eps * (1.0 + imag(a.sw))));
    r.ww = iadd(a.ww, isym(f * iwid(a.ww) + eps * (1.0 + imag(a.ww))));
    return r;
}

/* Extract/set slot k (0=v, 1=s, 2=w, 3=ss, 4=sw, 5=ww) of J2[4] */
static void j2_get_slot(const J2 y[4], int slot, I out[4]) {
    int i;
    for (i = 0; i < 4; i++) {
        if (slot == 0) out[i] = y[i].v;
        else if (slot == 1) out[i] = y[i].s;
        else if (slot == 2) out[i] = y[i].w;
        else if (slot == 3) out[i] = y[i].ss;
        else if (slot == 4) out[i] = y[i].sw;
        else out[i] = y[i].ww;
    }
}

static void j2_set_slot(J2 y[4], int slot, const I in[4]) {
    int i;
    for (i = 0; i < 4; i++) {
        if (slot == 0) y[i].v = in[i];
        else if (slot == 1) y[i].s = in[i];
        else if (slot == 2) y[i].w = in[i];
        else if (slot == 3) y[i].ss = in[i];
        else if (slot == 4) y[i].sw = in[i];
        else y[i].ww = in[i];
    }
}

/* 4x4 Jacobian of (A, C, phi, psi) w.r.t. (A, C, phi, psi) and d/d(wt^2) */
static void bg4_jacobian(I r, I wt2, const I y4[4], I J4[MAXN][MAXN], I Jw4[MAXN]) {
    I y5[NBG], J5[MAXN][MAXN], Jw5[MAXN];
    int map[4] = { 0, 1, 3, 4 };
    int i, j;
    y5[0] = y4[0]; y5[1] = y4[1]; y5[2] = ipt(1.0); y5[3] = y4[2]; y5[4] = y4[3];
    bg_jacobian(r, wt2, y5, J5, Jw5);
    for (i = 0; i < 4; i++) {
        Jw4[i] = Jw5[map[i]];
        for (j = 0; j < 4; j++) J4[i][j] = J5[map[i]][map[j]];
    }
}

/* Exact MVT difference of J2 operations: each component carries (v=hull, d=all-pt) */
typedef struct { D v, s, w, ss, sw, ww; } J2D;

static J2D jd_make(J2 hull, J2 diff) {
    J2D r;
    r.v  = dpt(hull.v,  diff.v);  r.s  = dpt(hull.s,  diff.s);  r.w  = dpt(hull.w,  diff.w);
    r.ss = dpt(hull.ss, diff.ss); r.sw = dpt(hull.sw, diff.sw); r.ww = dpt(hull.ww, diff.ww);
    return r;
}
static J2D jd_const(I c) {
    J2D r; D z = dconst(ipt(0.0));
    r.v = dconst(c); r.s = r.w = r.ss = r.sw = r.ww = z; return r;
}
static J2D jd_add(J2D a, J2D b) {
    J2D r;
    r.v = dadd(a.v, b.v); r.s = dadd(a.s, b.s); r.w = dadd(a.w, b.w);
    r.ss = dadd(a.ss, b.ss); r.sw = dadd(a.sw, b.sw); r.ww = dadd(a.ww, b.ww);
    return r;
}
static J2D jd_neg(J2D a) {
    J2D r;
    r.v = dneg(a.v); r.s = dneg(a.s); r.w = dneg(a.w);
    r.ss = dneg(a.ss); r.sw = dneg(a.sw); r.ww = dneg(a.ww);
    return r;
}
static J2D jd_sub(J2D a, J2D b) { return jd_add(a, jd_neg(b)); }
static J2D jd_scale_d(J2D a, D c) {
    J2D r;
    r.v = dmul(a.v, c); r.s = dmul(a.s, c); r.w = dmul(a.w, c);
    r.ss = dmul(a.ss, c); r.sw = dmul(a.sw, c); r.ww = dmul(a.ww, c);
    return r;
}
static J2D jd_mul(J2D a, J2D b) {
    J2D r;
    r.v  = dmul(a.v, b.v);
    r.s  = dadd(dmul(a.s, b.v), dmul(a.v, b.s));
    r.w  = dadd(dmul(a.w, b.v), dmul(a.v, b.w));
    r.ss = dadd(dmul(a.ss, b.v), dadd(dscale(dmul(a.s, b.s), 2.0), dmul(a.v, b.ss)));
    r.sw = dadd(dmul(a.sw, b.v), dadd(dadd(dmul(a.s, b.w), dmul(a.w, b.s)), dmul(a.v, b.sw)));
    r.ww = dadd(dmul(a.ww, b.v), dadd(dscale(dmul(a.w, b.w), 2.0), dmul(a.v, b.ww)));
    return r;
}
static J2D jd_sq(J2D a) { return jd_mul(a, a); }

static void j2d_bg_rhs(I rI, J2D wt2, const J2D y[4], J2D dy[4]) {
    J2D A = y[0], C = y[1], phi = y[2], psi = y[3];
    D rD = dconst(rI), invrD = dinv(rD);
    J2D one = jd_const(ipt(1.0));
    J2D Am1 = jd_sub(A, one);
    J2D phi2 = jd_sq(phi), psi2 = jd_sq(psi), w2C = jd_mul(wt2, C);
    J2D tA = jd_add(jd_mul(A, jd_mul(jd_add(w2C, one), phi2)), psi2);
    J2D tC = jd_add(jd_mul(A, jd_mul(jd_sub(w2C, one), phi2)), psi2);
    J2D hd = jd_sub(jd_scale_d(Am1, invrD), jd_scale_d(jd_mul(A, phi2), rD));

    dy[0] = jd_add(jd_scale_d(jd_mul(A, jd_neg(Am1)), invrD), jd_scale_d(jd_mul(A, tA), rD));
    dy[1] = jd_sub(jd_scale_d(jd_neg(jd_mul(C, Am1)), invrD), jd_scale_d(jd_mul(C, tC), rD));
    dy[2] = psi;
    dy[3] = jd_sub(jd_neg(jd_mul(jd_add(jd_const(iscale(iinv(rI), 2.0)), hd), psi)),
                   jd_mul(jd_mul(A, jd_sub(w2C, one)), phi));
}

/* Lohner QR Mean-Value step for Jet2 (6 slots of Aff4) using exact MVT difference J2D!
 * Tangent-centered parameterization: wt(sigma, dw) = wt0 + s_ref*(sigma - sigma0) + dw! */
static __attribute__((noinline)) int j2_bg_step_aff(I r, double h, I wt_iv, double s_ref, Aff slot[6]) {
    I hI = ipt(h), tI = iiv(0.0, h), rI = iadd(r, tI);
    double wt_m = imid(wt_iv);
    J2 wJ_all = jpt(wt_iv); wJ_all.s = ipt(s_ref); wJ_all.w = ipt(1.0);
    J2 wJ_pt  = jpt(ipt(wt_m)); wJ_pt.s = ipt(s_ref); wJ_pt.w = ipt(1.0);
    J2 wt2_all = jsq(wJ_all), wt2_pt = jsq(wJ_pt);
    J2 wt2_hull, wt2_diff;
    J2 y_all[4], y_pt[4], B_all[4], B_pt[4], dy[4], B_new[4];
    TJ2 yt_pt[4], yrem_pt[4];
    I J4_all[MAXN][MAXN], Jw4_all[MAXN], M4[MAXN][MAXN];
    I d_slot[6][4];
    I hp = ipt(1.0);
    int i, j, s, it;

    for (i = 0; i < PJET; i++) hp = imul(hp, hI);
    wt2_hull = j2_hull(wt2_all, wt2_pt);
    wt2_diff = jsub(wt2_all, wt2_pt);

    for (s = 0; s < 6; s++) {
        I box[4], pt4[4];
        aff_to_box(&slot[s], box);
        for (i = 0; i < 4; i++) pt4[i] = ipt(slot[s].mid[i]);
        j2_set_slot(y_all, s, box);
        j2_set_slot(y_pt,  s, pt4);
    }

    /* 1. Rough Picard box B_pt for point Jet2 */
    j2_bg_rhs(r, wt2_pt, y_pt, dy);
    for (i = 0; i < 4; i++) B_pt[i] = j2_widen(jadd(y_pt[i], jscale(dy[i], tI)), 2.0, 1e-6);
    for (it = 0; it < 12; it++) {
        int ok = 1;
        j2_bg_rhs(rI, wt2_pt, B_pt, dy);
        for (i = 0; i < 4; i++) {
            B_new[i] = jadd(y_pt[i], jscale(dy[i], tI));
            if (!j2_isubset(B_new[i], B_pt[i])) ok = 0;
        }
        if (ok) { for (i = 0; i < 4; i++) B_pt[i] = B_new[i]; break; }
        for (i = 0; i < 4; i++) B_pt[i] = j2_hull(B_pt[i], j2_widen(B_new[i], 1.5, 1e-5));
        if (it == 11) return 0;
    }

    /* Order-8 Taylor step at midpoint Jet2 */
    j2_bg_taylor(r, wt2_pt, y_pt, yt_pt);
    j2_bg_taylor(rI, wt2_pt, B_pt, yrem_pt);

    /* 2. Rough Picard box B_all for full interval Jet2 */
    j2_bg_rhs(r, wt2_all, y_all, dy);
    for (i = 0; i < 4; i++) B_all[i] = j2_hull(B_pt[i], j2_widen(jadd(y_all[i], jscale(dy[i], tI)), 2.0, 1e-5));
    for (it = 0; it < 14; it++) {
        int ok = 1;
        j2_bg_rhs(rI, wt2_all, B_all, dy);
        for (i = 0; i < 4; i++) {
            B_new[i] = jadd(y_all[i], jscale(dy[i], tI));
            if (!j2_isubset(B_new[i], B_all[i])) ok = 0;
        }
        if (ok) { for (i = 0; i < 4; i++) B_all[i] = B_new[i]; break; }
        for (i = 0; i < 4; i++) B_all[i] = j2_hull(B_all[i], j2_widen(B_new[i], 1.5, 1e-4));
        if (it == 13) return 0;
    }

    /* 3. Compute 4x4 Jacobian J4_all on B_all.v and fundamental matrix M4 */
    {
        I Bv_all[4];
        j2_get_slot(B_all, 0, Bv_all);
        bg4_jacobian(rI, wt2_all.v, Bv_all, J4_all, Jw4_all);
        if (!certify_fund_mat(4, h, J4_all, M4)) return 0;
    }

    /* 4. Update all 6 slots sequentially using exact J2D MVT difference (d_r = 0)! */
    {
        J2 phi_pt_j2[4], B_hull[4], B_diff_acc[4];
        I z0[4] = { ipt(0.0), ipt(0.0), ipt(0.0), ipt(0.0) };
        for (i = 0; i < 4; i++) {
            phi_pt_j2[i] = jadd(tj_eval(&yt_pt[i], PJET - 1, hI), jscale(yrem_pt[i].c[PJET], hp));
            B_hull[i] = j2_hull(B_all[i], B_pt[i]);
            B_diff_acc[i] = jpt(ipt(0.0));
        }

        for (s = 0; s < 6; s++) {
            I f_s[MAXN], rem_s[MAXN], phi_s[MAXN];
            I d0[4], Db[4], Dn[4];
            if (s == 0) {
                for (i = 0; i < 4; i++) f_s[i] = imul(Jw4_all[i], wt2_diff.v);
            } else {
                /* Compute exact MVT difference of slot s of dy with slot s set to d=0 (so d_s terms
                 * are handled by J4_all * Delta_s, and all lower slots 0..s-1 + v-variation in J4
                 * are captured cleanly by J2D with d_r = 0!) */
                J2D yD[4], dyD[4], wt2D = jd_make(wt2_hull, wt2_diff);
                for (i = 0; i < 4; i++) yD[i] = jd_make(B_hull[i], B_diff_acc[i]);
                /* Slot s has v = B_hull_s, d = 0! (Already 0 in B_diff_acc!) */
                j2d_bg_rhs(rI, wt2D, yD, dyD);
                for (i = 0; i < 4; i++) {
                    if (s == 1) f_s[i] = dyD[i].s.d;
                    else if (s == 2) f_s[i] = dyD[i].w.d;
                    else if (s == 3) f_s[i] = dyD[i].ss.d;
                    else if (s == 4) f_s[i] = dyD[i].sw.d;
                    else f_s[i] = dyD[i].ww.d;
                }
            }
            /* Bound Delta_s(t) on [0, h] for use by higher slots > s */
            {
                I ys_all[4], ys_pt[4];
                j2_get_slot(y_all, s, ys_all);
                j2_get_slot(y_pt,  s, ys_pt);
                for (i = 0; i < 4; i++) {
                    d0[i] = isub(ys_all[i], ys_pt[i]);
                    Db[i] = iadd(d0[i], isym(iwid(d0[i]) + h * imag(f_s[i]) * 2.0 + 1e-13));
                }
                for (it = 0; it < 12; it++) {
                    int ok = 1;
                    for (i = 0; i < 4; i++) {
                        I sum = f_s[i];
                        for (j = 0; j < 4; j++) sum = iadd(sum, imul(J4_all[i][j], Db[j]));
                        Dn[i] = iadd(d0[i], imul(tI, sum));
                        if (!isubset(Dn[i], Db[i])) ok = 0;
                    }
                    if (ok) { for (i = 0; i < 4; i++) d_slot[s][i] = Dn[i]; break; }
                    for (i = 0; i < 4; i++) Db[i] = ihull(Db[i], iadd(Dn[i], isym(0.5 * iwid(Dn[i]) + 1e-12)));
                    if (it == 11) return 0;
                }
                j2_set_slot(B_diff_acc, s, d_slot[s]);
            }
            if (!certify_forced_vec(4, h, J4_all, f_s, rem_s)) return 0;
            j2_get_slot(phi_pt_j2, s, phi_s);
            if (!aff_update(&slot[s], phi_s, M4, rem_s)) return 0;
        }
        (void)z0;
    }
    return !g_bad;
}

/* ==================== Degree-3 Even Taylor Models over J2 (for Jet2 Origin) ==================== */

typedef struct { J2 c[4]; J2 rem; } JTM3;

static JTM3 jtm_zero(void) {
    JTM3 r; int k; J2 z = jpt(ipt(0.0));
    for (k = 0; k < 4; k++) r.c[k] = z;
    r.rem = z; return r;
}
static JTM3 jtm_const(J2 a) { JTM3 r = jtm_zero(); r.c[0] = a; return r; }
static JTM3 jtm_add(JTM3 a, JTM3 b) {
    JTM3 r; int k;
    for (k = 0; k < 4; k++) r.c[k] = jadd(a.c[k], b.c[k]);
    r.rem = jadd(a.rem, b.rem); return r;
}
static JTM3 jtm_sub(JTM3 a, JTM3 b) {
    JTM3 r; int k;
    for (k = 0; k < 4; k++) r.c[k] = jsub(a.c[k], b.c[k]);
    r.rem = jsub(a.rem, b.rem); return r;
}
static JTM3 jtm_neg(JTM3 a) {
    JTM3 r; int k;
    for (k = 0; k < 4; k++) r.c[k] = jneg(a.c[k]);
    r.rem = jneg(a.rem); return r;
}
static JTM3 jtm_scale(JTM3 a, J2 s) {
    JTM3 r; int k;
    for (k = 0; k < 4; k++) r.c[k] = jmul(a.c[k], s);
    r.rem = jmul(a.rem, s); return r;
}
static J2 jtm_eval_poly(JTM3 a, I s) {
    J2 v = a.c[3]; int k;
    for (k = 2; k >= 0; k--) v = jadd(jscale(v, s), a.c[k]);
    return v;
}
static J2 jtm_eval(JTM3 a, I s) {
    I s2 = isq(s), s4 = isq(s2);
    return jadd(jtm_eval_poly(a, s), jscale(a.rem, s4));
}
static __attribute__((noinline)) JTM3 jtm_mul(JTM3 a, JTM3 b, I s0) {
    JTM3 r;
    I sI = iiv(0.0, ihi(s0));
    I s4 = isq(isq(sI));
    J2 pa = jtm_eval_poly(a, sI), pb = jtm_eval_poly(b, sI);
    J2 tail = jpt(ipt(0.0));
    I spow = ipt(1.0);
    int k, j;
    for (k = 0; k <= 3; k++) {
        J2 s = jpt(ipt(0.0));
        for (j = 0; j <= k; j++) s = jadd(s, jmul(a.c[j], b.c[k - j]));
        r.c[k] = s;
    }
    for (k = 4; k <= 6; k++) {
        J2 s = jpt(ipt(0.0));
        for (j = k - 3; j <= 3; j++) s = jadd(s, jmul(a.c[j], b.c[k - j]));
        tail = jadd(tail, jscale(s, spow));
        spow = imul(spow, sI);
    }
    r.rem = jadd(tail, jadd(jmul(pa, b.rem), jadd(jmul(pb, a.rem), jscale(jmul(a.rem, b.rem), s4))));
    return r;
}
static JTM3 jtm_mul_s(JTM3 a, I s0) {
    JTM3 r; I sI = iiv(0.0, ihi(s0)); int k;
    r.c[0] = jpt(ipt(0.0));
    for (k = 1; k <= 3; k++) r.c[k] = a.c[k - 1];
    r.rem = jadd(a.c[3], jscale(a.rem, sI));
    return r;
}
static JTM3 jtm_inv(JTM3 b, I s0) {
    JTM3 q = jtm_zero();
    I sI = iiv(0.0, ihi(s0));
    J2 bbox = jtm_eval(b, sI);
    J2 inv_b0 = jinv(b.c[0]), inv_bbox = jinv(bbox);
    int k, j;
    q.c[0] = inv_b0;
    for (k = 1; k <= 3; k++) {
        J2 s = jpt(ipt(0.0));
        for (j = 0; j < k; j++) s = jadd(s, jmul(q.c[j], b.c[k - j]));
        q.c[k] = jneg(jmul(s, inv_b0));
    }
    {
        JTM3 qp = q; qp.rem = jpt(ipt(0.0));
        JTM3 prod = jtm_mul(qp, b, s0);
        for (k = 0; k <= 3; k++) {
            J2 dk = (k == 0) ? jsub(prod.c[0], jpt(ipt(1.0))) : prod.c[k];
            q.c[k] = jadd(q.c[k], jmul(jneg(dk), inv_bbox));
        }
        q.rem = jmul(jneg(prod.rem), inv_bbox);
    }
    return q;
}
static JTM3 jtm_int_s(JTM3 f, J2 c0, I s0) {
    JTM3 r; I sI = iiv(0.0, ihi(s0)); int k;
    r.c[0] = c0;
    for (k = 1; k <= 3; k++) r.c[k] = jscale(f.c[k - 1], irat(1, 2 * k));
    r.rem = jadd(jscale(f.c[3], irat(1, 8)), jscale(f.rem, imul(sI, irat(1, 10))));
    return r;
}
static JTM3 jtm_avg3(JTM3 f) {
    JTM3 r; int k;
    for (k = 0; k <= 3; k++) r.c[k] = jscale(f.c[k], irat(1, 2 * k + 3));
    r.rem = jscale(f.rem, irat(1, 11));
    return r;
}

static int certify_j2_origin(I r0, I sigma0, I wt, double s_ref, J2 y_end[4]) {
    I s0 = isq(r0), one = ipt(1.0);
    J2 sJ = jpt(sigma0); sJ.s = one;
    J2 wJ = jpt(wt);     wJ.s = ipt(s_ref); wJ.w = one;
    J2 w2 = jsq(wJ), j1 = jpt(one), j0 = jpt(ipt(0.0));
    JTM3 md = jtm_zero(), A = jtm_const(j1), C = jtm_const(j1);
    JTM3 ph = jtm_const(sJ), ps = jtm_zero();
    int it, k;

    for (it = 0; it < 5; it++) {
        JTM3 phi2 = jtm_mul(ph, ph, s0);
        JTM3 ps2  = jtm_mul(ps, ps, s0);
        JTM3 Ainv = jtm_sub(jtm_const(j1), jtm_mul_s(md, s0));
        JTM3 w2C  = jtm_scale(C, w2);
        JTM3 f_md = jtm_add(jtm_mul(jtm_add(w2C, jtm_const(j1)), phi2, s0),
                            jtm_mul_s(jtm_mul(ps2, Ainv, s0), s0));
        JTM3 md_n = jtm_avg3(f_md);
        JTM3 A_n  = jtm_inv(jtm_sub(jtm_const(j1), jtm_mul_s(md_n, s0)), s0);
        JTM3 bC   = jtm_add(md_n, jtm_add(jtm_mul(jtm_sub(w2C, jtm_const(j1)), phi2, s0),
                                          jtm_mul_s(jtm_mul(ps2, Ainv, s0), s0)));
        JTM3 C_n  = jtm_int_s(jtm_neg(jtm_mul(jtm_mul(C, A_n, s0), bC, s0)), j1, s0);
        JTM3 ph_n = jtm_int_s(ps, sJ, s0);
        JTM3 f_ps = jtm_add(jtm_mul_s(jtm_mul(jtm_mul(A_n, jtm_sub(md_n, phi2), s0), ps, s0), s0),
                            jtm_mul(jtm_mul(A_n, jtm_sub(w2C, jtm_const(j1)), s0), ph_n, s0));
        JTM3 ps_n = jtm_neg(jtm_avg3(f_ps));
        md = md_n; A = A_n; C = C_n; ph = ph_n; ps = ps_n;
        md.rem = A.rem = C.rem = ph.rem = ps.rem = j0;
    }

    for (k = 0; k < 4; k++) {
        md.c[k] = j2_widen(md.c[k], 0.5, 1e-13);
        A.c[k]  = j2_widen(A.c[k],  0.5, 1e-13);
        C.c[k]  = j2_widen(C.c[k],  0.5, 1e-13);
        ph.c[k] = j2_widen(ph.c[k], 0.5, 1e-13);
        ps.c[k] = j2_widen(ps.c[k], 0.5, 1e-13);
    }
    md.rem = A.rem = C.rem = ph.rem = ps.rem = j2_widen(j0, 0.0, 200.0);

    for (it = 0; it < 14; it++) {
        JTM3 phi2 = jtm_mul(ph, ph, s0);
        JTM3 ps2  = jtm_mul(ps, ps, s0);
        JTM3 Ainv = jtm_sub(jtm_const(j1), jtm_mul_s(md, s0));
        JTM3 w2C  = jtm_scale(C, w2);
        JTM3 f_md = jtm_add(jtm_mul(jtm_add(w2C, jtm_const(j1)), phi2, s0),
                            jtm_mul_s(jtm_mul(ps2, Ainv, s0), s0));
        JTM3 md_n = jtm_avg3(f_md);
        JTM3 A_n  = jtm_inv(jtm_sub(jtm_const(j1), jtm_mul_s(md, s0)), s0);
        JTM3 bC   = jtm_add(md, jtm_add(jtm_mul(jtm_sub(w2C, jtm_const(j1)), phi2, s0),
                                        jtm_mul_s(jtm_mul(ps2, Ainv, s0), s0)));
        JTM3 C_n  = jtm_int_s(jtm_neg(jtm_mul(jtm_mul(C, A, s0), bC, s0)), j1, s0);
        JTM3 ph_n = jtm_int_s(ps, sJ, s0);
        JTM3 f_ps = jtm_add(jtm_mul_s(jtm_mul(jtm_mul(A, jtm_sub(md, phi2), s0), ps, s0), s0),
                            jtm_mul(jtm_mul(A, jtm_sub(w2C, jtm_const(j1)), s0), ph, s0));
        JTM3 ps_n = jtm_neg(jtm_avg3(f_ps));

        int ok = j2_isubset(md_n.rem, md.rem) && j2_isubset(A_n.rem, A.rem) &&
                 j2_isubset(C_n.rem, C.rem) && j2_isubset(ph_n.rem, ph.rem) &&
                 j2_isubset(ps_n.rem, ps.rem);
        for (k = 0; k < 4 && ok; k++) {
            ok = ok && j2_isubset(md_n.c[k], md.c[k]) && j2_isubset(A_n.c[k], A.c[k]) &&
                       j2_isubset(C_n.c[k], C.c[k]) && j2_isubset(ph_n.c[k], ph.c[k]) &&
                       j2_isubset(ps_n.c[k], ps.c[k]);
        }
        if (ok) {
            if (!ipos(jtm_eval(ph_n, iiv(0.0, ihi(s0))).v)) return 0;
            y_end[0] = jtm_eval(A_n, s0);
            y_end[1] = jtm_eval(C_n, s0);
            y_end[2] = jtm_eval(ph_n, s0);
            y_end[3] = jscale(jtm_eval(ps_n, s0), r0);
            return !g_bad;
        }
        for (k = 0; k < 4; k++) {
            md.c[k] = j2_hull(md.c[k], j2_widen(md_n.c[k], 0.5, 1e-10));
            A.c[k]  = j2_hull(A.c[k],  j2_widen(A_n.c[k],  0.5, 1e-10));
            C.c[k]  = j2_hull(C.c[k],  j2_widen(C_n.c[k],  0.5, 1e-10));
            ph.c[k] = j2_hull(ph.c[k], j2_widen(ph_n.c[k], 0.5, 1e-10));
            ps.c[k] = j2_hull(ps.c[k], j2_widen(ps_n.c[k], 0.5, 1e-10));
        }
        md.rem = j2_hull(md.rem, j2_widen(md_n.rem, 1.0, 100.0));
        A.rem  = j2_hull(A.rem,  j2_widen(A_n.rem,  1.0, 100.0));
        C.rem  = j2_hull(C.rem,  j2_widen(C_n.rem,  1.0, 100.0));
        ph.rem = j2_hull(ph.rem, j2_widen(ph_n.rem, 1.0, 100.0));
        ps.rem = j2_hull(ps.rem, j2_widen(ps_n.rem, 1.0, 100.0));
    }
    return 0;
}

/* Linear functional sum_{i=0}^3 c[i] * y[i] directly on Aff4 (preserves correlations!) */
static I aff4_dot(const Aff *a, const I c[4]) {
    I s = ipt(0.0);
    int i, j;
    for (i = 0; i < 4; i++) s = iadd(s, imul(c[i], ipt(a->mid[i])));
    for (j = 0; j < 4; j++) {
        I w = ipt(0.0);
        for (i = 0; i < 4; i++) w = iadd(w, imul(c[i], ipt(a->Q[i][j])));
        s = iadd(s, imul(w, a->z[j]));
    }
    return s;
}

static int isubset_strict(I a, I b) { return (-a.n > -b.n) && (a.h < b.h); }

static int j2_isubset_strict_slots(J2 a, J2 b, int full_j2) {
    if (!isubset_strict(a.s, b.s) || !isubset_strict(a.w, b.w)) return 0;
    if (full_j2) {
        if (!isubset_strict(a.ss, b.ss) || !isubset_strict(a.sw, b.sw) || !isubset_strict(a.ww, b.ww)) return 0;
    }
    return 1;
}

/* Shared rigorous 1st & 2nd derivative Maximum-Principle Trap on [R*, inf)!
 * All denominators, lower barriers, and Gronwall factors are computed strictly via
 * directed-rounding interval arithmetic I (zero scalar upward-rounded reciprocals!). */
static __attribute__((noinline)) int certify_tail_derivs(const TailCert *tc, I wt_iv, double s_ref,
                                                         double R_star, I C_at_R,
                                                         const J2 y[4], const Aff slot[6],
                                                         I *Mp_out, I *Mpp_out, I *M_out,
                                                         I *w0p_out, int *nondecay_out) {
    J2 mJ = jscale(jsub(jpt(ipt(1.0)), jinv(y[0])), ipt(0.5 * R_star));
    J2 C = y[1], phi = y[2], psi = y[3];

    I R_I = ipt(R_star), R2_I = isq(R_I), uR_I = iinv(R_I), uR2_I = isq(uR_I);
    I A_den = isub(ipt(1.0), idiv(iscale(tc->M_adm, 2.0), R_I));
    I exp_den = isub(ipt(1.0), ipt(tc->delta_tail));
    if (!ipos(A_den) || !ipos(exp_den)) return 0;
    I A_max_iv = iinv(A_den);
    I exp_d_iv = iinv(exp_den);
    I q_min_iv = isub(ipt(1.0), imul(isq(tc->w0), imul(A_max_iv, exp_d_iv)));
    I A_max_I = ipt(ihi(A_max_iv));
    I exp_d_I = ipt(ihi(exp_d_iv));
    I q_max_I = A_max_I;
    I kdec_I = ipt(tc->kdec);
    I alpha_I = iscale(kdec_I, 0.5);
    I phi_max_I = ipt(tc->phi_max);
    I rho_max_I = ipt(ihi(iadd(ipt(tc->klo_f),
                               iadd(imul(ipt(dabs(tc->c1_f)), uR_I),
                                    imul(ipt(dmax(dabs(tc->b_lo_f), dabs(tc->b_hi_f))), uR2_I)))));
    I psi_max_I = ipt(ihi(imul(rho_max_I, phi_max_I)));
    I C_max_I = ipt(ihi(C_at_R));
    I wt_hi_I = ipt(ihi(wt_iv));
    I denom_q = isub(q_min_iv, isq(alpha_I));

    if (!(ilo(denom_q) > 0.05)) return 0;
    if (!(ilo(imul(ipt(1.5), kdec_I)) > ihi(tc->kappa) &&
          ilo(imul(ipt(1.5), kdec_I)) > tc->klo_f)) return 0;

    /* 1st-derivative Maximum-Principle Trap on [R*, inf) for s1 = d(wt_*)/dsigma - s_ref */
    I Bs1_I = ipt(2.0), B_m1_I = ipt(2.0), B_nu1_I = ipt(10.0);
    double Bs1 = 2.0, B_m1 = 2.0, B_nu1 = 10.0;
    double M1 = 0.5, M1p = 2.0;
    I M1_I = ipt(M1);
    I A1_max_I = ipt(ihi(idiv(iscale(imul(isq(A_max_I), B_m1_I), 2.0), R_I)));
    I p1_max_I = ipt(ihi(iadd(idiv(A1_max_I, R_I),
                              iadd(imul(R_I, imul(A1_max_I, isq(phi_max_I))),
                                   iscale(imul(R_I, imul(A_max_I, imul(phi_max_I, M1_I))), 2.0)))));
    I q1_max_I = ipt(ihi(iadd(A1_max_I,
                              imul(A_max_I, iadd(iscale(imul(wt_hi_I, imul(Bs1_I, C_max_I)), 2.0),
                                                 imul(isq(wt_hi_I), imul(B_nu1_I, C_max_I)))))));
    I G1_I = ipt(ihi(iadd(imul(p1_max_I, psi_max_I), imul(q1_max_I, phi_max_I))));
    double C1 = ihi(idiv(G1_I, denom_q));

    I W1_s = iadd(psi.s, imul(alpha_I, phi.s));
    I W1_w = iadd(psi.w, imul(alpha_I, phi.w));
    if (!ineg_s(phi.w) || !ineg_s(W1_w)) return 0;

    I s1_a = idiv(isub(phi.s, ipt(C1)), ineg(phi.w));
    I s1_b = idiv(W1_s, ineg(W1_w));
    I s1_c = idiv(iadd(phi.s, ipt(C1)), ineg(phi.w));
    double s1_lo = dmin(ilo(s1_a), ilo(s1_b));
    double s1_hi = dmax(ihi(s1_c), ihi(s1_b));
    I s1_iv = iiv(s1_lo, s1_hi);
    if (!(s1_lo <= s1_hi && imag(iadd(s1_iv, ipt(s_ref))) < Bs1)) return 0;

    /* Exact Wronskian elimination: phi_dot(R*) = Delta1 + (phi.w / W1_w) * W1(R*) with phi.w/W1_w > 0,
     * so by Maximum Principle Claim 1, |phi_dot(R*)| <= max(C1, |Delta1|) ! */
    I c_wr[4] = { ipt(0.0), ipt(0.0), psi.w, ineg(phi.w) };
    I Delta1 = idiv(aff4_dot(&slot[1], c_wr), W1_w);
    double phi1_R = dmin(imag(iadd(phi.s, imul(s1_iv, phi.w))), imag(Delta1));
    double M1_new = dmax(phi1_R, C1);
    I M1_new_I = ipt(M1_new);
    I alpha2_I = isq(alpha_I), alpha3_I = imul(alpha2_I, alpha_I);
    I J_int_I = ipt(ihi(iadd(iinv(alpha_I),
                             iadd(idiv(ipt(2.0), imul(alpha2_I, R_I)),
                                  idiv(ipt(2.0), imul(alpha3_I, R2_I))))));
    double M1p_new = ihi(imul(exp_d_I, imul(iadd(imul(q_max_I, M1_new_I), G1_I), J_int_I)));
    I M1p_new_I = ipt(M1p_new);
    if (!(M1_new <= M1 && M1p_new <= M1p)) return 0;

    I beta_I = iadd(kdec_I, alpha_I);
    I beta2_I = isq(beta_I), beta3_I = imul(beta2_I, beta_I);
    I I2b_I = ipt(ihi(iadd(idiv(R2_I, beta_I),
                           iadd(idiv(iscale(R_I, 2.0), beta2_I), idiv(ipt(2.0), beta3_I)))));
    I I1b_I = ipt(ihi(iadd(idiv(R_I, beta_I), iinv(beta2_I))));
    I w2C_hi_I = imul(isq(wt_hi_I), C_max_I);
    I phi2_max_I = isq(phi_max_I), psi2_max_I = isq(psi_max_I);
    I c_m1_I = iscale(iadd(imul(iadd(iscale(imul(wt_hi_I, imul(Bs1_I, C_max_I)), 2.0),
                                     imul(w2C_hi_I, B_nu1_I)), phi2_max_I),
                           iadd(iscale(imul(iadd(w2C_hi_I, ipt(1.0)), imul(phi_max_I, M1_new_I)), 2.0),
                                iadd(iscale(imul(psi_max_I, M1p_new_I), 2.0),
                                     imul(A1_max_I, psi2_max_I)))), 0.5);
    I c_nu1_I = iscale(iadd(imul(A1_max_I, imul(w2C_hi_I, phi2_max_I)),
                            iadd(imul(A_max_I, imul(iadd(iscale(imul(wt_hi_I, imul(Bs1_I, C_max_I)), 2.0),
                                                         imul(w2C_hi_I, B_nu1_I)), phi2_max_I)),
                                 iadd(iscale(imul(A_max_I, imul(w2C_hi_I, imul(phi_max_I, M1_new_I))), 2.0),
                                      iscale(imul(psi_max_I, M1p_new_I), 2.0)))), 2.0);
    double dm1_tail  = ihi(imul(c_m1_I, I2b_I));
    double dnu1_tail = ihi(imul(c_nu1_I, I1b_I));

    /* Growing-mode-canceled 1st mass derivative m1_R = (R_star / (2 A^2)) * ((A_s - km phi_s) + km phi_dot) */
    I km = idiv(y[0].w, phi.w);
    I c_m[4] = { ipt(1.0), ipt(0.0), ineg(km), ipt(0.0) };
    I gam = idiv(ipt(0.5 * R_star), isq(y[0].v));
    I dA1 = iadd(aff4_dot(&slot[1], c_m), imul(km, isym(M1_new)));
    I m1_R_aff = imul(gam, dA1);
    I m1_R_dir = iadd(mJ.s, imul(s1_iv, mJ.w));
    I m1_R = (iwid(m1_R_aff) < iwid(m1_R_dir)) ? m1_R_aff : m1_R_dir;
    I nu1_R = ineg(idiv(iadd(C.s, imul(s1_iv, C.w)), C.v));
    I m1_tot_I = iadd(ipt(imag(m1_R)), ipt(dm1_tail));
    I lam1_max_I = idiv(iscale(imul(A_max_I, m1_tot_I), 2.0), R_I);
    if (!(ihi(m1_tot_I) <= B_m1)) return 0;
    if (!(ihi(iadd(iadd(ipt(imag(nu1_R)), ipt(dnu1_tail)), iscale(lam1_max_I, 2.0))) <= B_nu1)) return 0;

    *Mp_out = iadd(m1_R, isym(dm1_tail));
    if (M_out) *M_out = tc->M_adm;

    /* Certified derivative of physical frequency w0 = wt * sqrt(C_inf) = wt * exp(-nu_inf / 2) */
    if (w0p_out) {
        I lam1_R = idiv(dA1, y[0].v);
        I nu_inf_p = iadd(iadd(nu1_R, lam1_R), isym(dnu1_tail));
        I wt1_iv = iadd(ipt(s_ref), s1_iv);
        *w0p_out = imul(tc->w0, isub(idiv(wt1_iv, wt_iv), iscale(nu_inf_p, 0.5)));
    }

    /* Certified first-critical-point non-decay inequality for phi_w = d(phi)/d(wt) at fixed sigma
     * (all denominators and Gronwall factors computed via interval arithmetic I!) */
    if (nondecay_out) {
        int nd_ok = 0;
        if (ineg_s(phi.w) && ineg_s(psi.w) && (ilo(imul(kdec_I, R_I)) > 2.0)) {
            double gR_lo = ilo(ineg(phi.w));
            I mw_R = ipt(imag(mJ.w));
            I lamw_R = ipt(imag(idiv(y[0].w, y[0].v)));
            I nuw_R = ipt(imag(idiv(C.w, C.v)));
            I XR = iadd(mw_R, iadd(nuw_R, lamw_R));
            I k2_I = iscale(kdec_I, 2.0), k2_2 = isq(k2_I), k2_3 = imul(k2_2, k2_I);
            I k1_2 = isq(kdec_I), k1_3 = imul(k1_2, kdec_I);
            I I2_2k = iadd(idiv(R2_I, k2_I), iadd(idiv(iscale(R_I, 2.0), k2_2), idiv(ipt(2.0), k2_3)));
            I I1_2k = iadd(idiv(R_I, k2_I), iinv(k2_2));
            I I2_k  = iadd(idiv(R2_I, kdec_I), iadd(idiv(iscale(R_I, 2.0), k1_2), idiv(ipt(2.0), k1_3)));
            I I1_k  = iadd(idiv(R_I, kdec_I), iinv(k1_2));
            I c_Aw  = idiv(iscale(isq(A_max_I), 2.0), R_I);
            I c_nuw = iadd(ipt(1.0), idiv(iscale(A_max_I, 2.0), R_I));
            I eps1_I = iadd(imul(iadd(iscale(imul(w2C_hi_I, imul(c_nuw, phi2_max_I)), 0.5),
                                      idiv(psi2_max_I, R_I)), I2_2k),
                            imul(iscale(imul(iadd(imul(c_Aw, w2C_hi_I),
                                                  imul(A_max_I, imul(w2C_hi_I, c_nuw))), phi2_max_I), 2.0), I1_2k));
            I c0_I   = iadd(imul(imul(wt_hi_I, imul(C_max_I, phi2_max_I)), I2_2k),
                            imul(iscale(imul(A_max_I, imul(wt_hi_I, imul(C_max_I, phi2_max_I))), 4.0), I1_2k));
            I eps2_I = iadd(imul(imul(iadd(w2C_hi_I, ipt(1.0)), phi_max_I), I2_k),
                            imul(iscale(imul(A_max_I, imul(w2C_hi_I, phi_max_I)), 4.0), I1_k));
            I eps3_I = imul(iadd(R2_I, iscale(R_I, 4.0)), psi_max_I);
            if (ihi(eps1_I) < 0.5) {
                I gron_I = iinv(isub(ipt(1.0), ipt(ihi(eps1_I))));
                I X0 = imul(gron_I, iadd(XR, c0_I));
                I X1 = imul(gron_I, iadd(eps2_I, eps3_I));
                I Aw0 = imul(c_Aw, X0), Aw1 = imul(c_Aw, X1);
                I nuw0 = imul(c_nuw, X0), nuw1 = imul(c_nuw, X1);
                I pw0 = iadd(idiv(Aw0, R_I), imul(R_I, imul(Aw0, phi2_max_I)));
                I pw1 = iadd(iadd(idiv(Aw1, R_I), imul(R_I, imul(Aw1, phi2_max_I))),
                             iscale(imul(R_I, imul(A_max_I, phi_max_I)), 2.0));
                I qw0 = iadd(Aw0, imul(A_max_I, iadd(iscale(imul(wt_hi_I, C_max_I), 2.0), imul(w2C_hi_I, nuw0))));
                I qw1 = iadd(Aw1, imul(A_max_I, imul(w2C_hi_I, nuw1)));
                I eta0_I = iadd(imul(pw0, psi_max_I), imul(qw0, phi_max_I));
                I eta1_I = iadd(imul(pw1, psi_max_I), imul(qw1, phi_max_I));
                I q_m_e1 = isub(q_min_iv, ipt(ihi(eta1_I)));
                if (ipos(q_m_e1) && ihi(idiv(ipt(ihi(eta0_I)), q_m_e1)) < gR_lo) {
                    nd_ok = 1;
                }
            }
        }
        *nondecay_out = nd_ok;
    }

    /* 2nd-derivative Maximum-Principle Trap on [R*, inf) for s2 = d^2(wt_*)/dsigma^2 */
    if (Mpp_out) {
        double Bs2 = 10.0, B_m2 = 15.0, B_nu2 = 80.0;
        double M2 = 5.0, M2p = 40.0;
        I Bs2_I = ipt(Bs2), B_m2_I = ipt(B_m2), B_nu2_I = ipt(B_nu2), M2_I = ipt(M2);
        I A2_max_I = ipt(ihi(iadd(idiv(iscale(imul(isq(A_max_I), B_m2_I), 2.0), R_I),
                                  iscale(isq(A1_max_I), 2.0))));
        I p2_max_I = ipt(ihi(iadd(idiv(A2_max_I, R_I),
                                  imul(R_I, iadd(imul(A2_max_I, phi2_max_I),
                                                 iadd(iscale(imul(A1_max_I, imul(phi_max_I, M1_new_I)), 4.0),
                                                      iscale(imul(A_max_I, iadd(isq(M1_new_I), imul(phi_max_I, M2_I))), 2.0)))))));
        I q2_max_I = ipt(ihi(iadd(A2_max_I,
                                  iadd(iscale(imul(A1_max_I, iadd(iscale(imul(wt_hi_I, imul(Bs1_I, C_max_I)), 2.0),
                                                                  imul(w2C_hi_I, B_nu1_I))), 2.0),
                                       imul(imul(A_max_I, C_max_I),
                                            iadd(iscale(isq(Bs1_I), 2.0),
                                                 iadd(iscale(imul(wt_hi_I, Bs2_I), 2.0),
                                                      iadd(iscale(imul(wt_hi_I, imul(Bs1_I, B_nu1_I)), 4.0),
                                                           imul(isq(wt_hi_I), iadd(isq(B_nu1_I), B_nu2_I))))))))));
        I G2_I = ipt(ihi(iadd(iadd(imul(p2_max_I, psi_max_I), iscale(imul(p1_max_I, M1p_new_I), 2.0)),
                              iadd(imul(q2_max_I, phi_max_I), iscale(imul(q1_max_I, M1_new_I), 2.0)))));
        double C2 = ihi(idiv(G2_I, denom_q));

        I s1_2 = isq(s1_iv);
        I phi2_0 = iadd(phi.ss, iadd(iscale(imul(s1_iv, phi.sw), 2.0), imul(s1_2, phi.ww)));
        I psi2_0 = iadd(psi.ss, iadd(iscale(imul(s1_iv, psi.sw), 2.0), imul(s1_2, psi.ww)));
        I W2_0   = iadd(psi2_0, imul(alpha_I, phi2_0));

        I s2_a = idiv(isub(phi2_0, ipt(C2)), ineg(phi.w));
        I s2_b = idiv(W2_0, ineg(W1_w));
        I s2_c = idiv(iadd(phi2_0, ipt(C2)), ineg(phi.w));
        double s2_lo = dmin(ilo(s2_a), ilo(s2_b));
        double s2_hi = dmax(ihi(s2_c), ihi(s2_b));
        if (!(s2_lo <= s2_hi && dabs(s2_lo) < Bs2 && dabs(s2_hi) < Bs2)) return 0;
        I s2_iv = iiv(s2_lo, s2_hi);

        I num_D2 = iadd(aff4_dot(&slot[3], c_wr),
                        iadd(iscale(imul(s1_iv, aff4_dot(&slot[4], c_wr)), 2.0),
                             imul(s1_2, aff4_dot(&slot[5], c_wr))));
        I Delta2 = idiv(num_D2, W1_w);
        double phi2_R = dmin(imag(iadd(phi2_0, imul(s2_iv, phi.w))), imag(Delta2));
        double M2_new = dmax(phi2_R, C2);
        I M2_new_I = ipt(M2_new);
        double M2p_new = ihi(imul(exp_d_I, imul(iadd(imul(q_max_I, M2_new_I), G2_I), J_int_I)));
        I M2p_new_I = ipt(M2p_new);
        if (!(M2_new <= M2 && M2p_new <= M2p)) return 0;

        I beta2a_I = iscale(alpha_I, 2.0);
        I beta2a_2 = isq(beta2a_I), beta2a_3 = imul(beta2a_2, beta2a_I);
        I I2b2_I = ipt(ihi(iadd(idiv(R2_I, beta2a_I),
                                iadd(idiv(iscale(R_I, 2.0), beta2a_2), idiv(ipt(2.0), beta2a_3)))));
        I I1b2_I = ipt(ihi(iadd(idiv(R_I, beta2a_I), iinv(beta2a_2))));
        I w2C_0 = w2C_hi_I;
        I w2C_1 = iadd(iscale(imul(wt_hi_I, imul(Bs1_I, C_max_I)), 2.0), imul(w2C_0, B_nu1_I));
        I w2C_2 = iadd(iscale(imul(isq(Bs1_I), C_max_I), 2.0),
                       iadd(iscale(imul(wt_hi_I, imul(Bs2_I, C_max_I)), 2.0),
                            iadd(iscale(imul(wt_hi_I, imul(Bs1_I, imul(B_nu1_I, C_max_I))), 4.0),
                                 imul(w2C_0, iadd(isq(B_nu1_I), B_nu2_I)))));
        I phi2_d0 = phi2_max_I;
        I phi2_d1 = iscale(imul(phi_max_I, M1_new_I), 2.0);
        I phi2_d2 = iscale(iadd(isq(M1_new_I), imul(phi_max_I, M2_new_I)), 2.0);
        I psi2_d0 = psi2_max_I;
        I psi2_d1 = iscale(imul(psi_max_I, M1p_new_I), 2.0);
        I psi2_d2 = iscale(iadd(isq(M1p_new_I), imul(psi_max_I, M2p_new_I)), 2.0);
        I Ainv_1 = A1_max_I;
        I Ainv_2 = iadd(A2_max_I, iscale(isq(A1_max_I), 2.0));
        I c_m2_I = iscale(iadd(iadd(imul(w2C_2, phi2_d0), iscale(imul(w2C_1, phi2_d1), 2.0)),
                               iadd(imul(iadd(w2C_0, ipt(1.0)), phi2_d2),
                                    iadd(imul(Ainv_2, psi2_d0),
                                         iadd(iscale(imul(Ainv_1, psi2_d1), 2.0), psi2_d2)))), 0.5);
        I Aw2C_1 = iadd(imul(A1_max_I, w2C_0), imul(A_max_I, w2C_1));
        I Aw2C_2 = iadd(imul(A2_max_I, w2C_0), iadd(iscale(imul(A1_max_I, w2C_1), 2.0), imul(A_max_I, w2C_2)));
        I c_nu2_I = iscale(iadd(imul(Aw2C_2, phi2_d0),
                                iadd(iscale(imul(Aw2C_1, phi2_d1), 2.0),
                                     iadd(imul(A_max_I, imul(w2C_0, phi2_d2)), psi2_d2))), 2.0);
        double dm2_tail  = ihi(imul(c_m2_I, I2b2_I));
        double dnu2_tail = ihi(imul(c_nu2_I, I1b2_I));

        I dA2_comb = iadd(aff4_dot(&slot[3], c_m),
                          iadd(iscale(imul(s1_iv, aff4_dot(&slot[4], c_m)), 2.0),
                               imul(s1_2, aff4_dot(&slot[5], c_m))));
        I m2_R = isub(iadd(imul(gam, dA2_comb), imul(imul(gam, km), isym(M2_new))),
                      imul(idiv(R_I, imul(y[0].v, isq(y[0].v))), isq(dA1)));

        I C1_R = iadd(C.s, imul(s1_iv, C.w));
        I C2_R = iadd(C.ss, iadd(iscale(imul(s1_iv, C.sw), 2.0),
                      iadd(imul(s1_2, C.ww), imul(s2_iv, C.w))));
        I nu2_R = isub(isq(idiv(C1_R, C.v)), idiv(C2_R, C.v));
        I m2_tot_I = iadd(ipt(imag(m2_R)), ipt(dm2_tail));
        I lam2_max_I = iadd(A2_max_I, idiv(iscale(imul(A_max_I, m2_tot_I), 2.0), R_I));
        if (!(ihi(m2_tot_I) <= B_m2)) return 0;
        if (!(ihi(iadd(iadd(ipt(imag(nu2_R)), ipt(dnu2_tail)), iscale(lam2_max_I, 2.0))) <= B_nu2)) return 0;

        *Mpp_out = iadd(m2_R, isym(dm2_tail));
    }
    return !g_bad;
}

/* Enclose M'(sigma), M''(sigma), w0'(sigma), and phi_w non-decay at a point sigma_iv. */
static int certify_mass_derivs(I sigma_iv, double wt_lo, double wt_hi, double s_ref, double R_star,
                               I *Mp_out, I *Mpp_out, I *M_out, I *w0p_out, int *nondecay_out,
                               TailCert *tc_out) {
    double r_start = 0.03125; /* 1/32 for ultra-tight JTM3 origin (s0^4 = 2^-40) */
    I r0 = ipt(r_start);
    I wt_iv = iiv(wt_lo, wt_hi);
    J2 y[4];
    Aff slot[6];
    TailCert tc;
    I bg_at_R[NBG];
    double r_cur;
    int s;

    *Mp_out = ipt(0.0); *Mpp_out = ipt(0.0); *M_out = ipt(0.0); *w0p_out = ipt(0.0);
    *nondecay_out = 0;
    if (tc_out) memset(tc_out, 0, sizeof(*tc_out));
    g_bad = 0;
    if (!certify_background_and_tail(sigma_iv, wt_lo, wt_hi, R_star, &tc, bg_at_R)) return 0;
    if (tc_out) *tc_out = tc;
    if (!certify_j2_origin(r0, sigma_iv, wt_iv, s_ref, y)) return 0;
    for (s = 0; s < 6; s++) {
        I b4[4];
        j2_get_slot(y, s, b4);
        aff_from_box(&slot[s], 4, b4);
    }
    for (r_cur = r_start; r_cur < R_star - 1e-12; ) {
        double h = step_size_at(r_cur);
        if (r_cur + h > R_star) h = R_star - r_cur;
        if (!j2_bg_step_aff(ipt(r_cur), h, wt_iv, s_ref, slot)) return 0;
        r_cur += h;
    }
    for (s = 0; s < 6; s++) {
        I b4[4];
        aff_to_box(&slot[s], b4);
        j2_set_slot(y, s, b4);
    }
    return certify_tail_derivs(&tc, wt_iv, s_ref, R_star, bg_at_R[1], y, slot,
                               Mp_out, Mpp_out, M_out, w0p_out, nondecay_out);
}

/* ==================== MVT Tangent-Line Coupled Jet2 Stepper (Subinterval Cover) ==================== */
/* For ALL (sigma, dw) in s_iv x dw_iv with wt(sigma, dw) = wt_mid + s_ref*(sigma - s_mid) + dw:
 * Tracks point trajectory y_pt(r) at (s_mid, dw_m) in slot[0] and full-box derivatives in slot[1..5].
 * Reconstructs y_all(r) in y_pt(r) + (s_iv - s_mid)*y.s + (dw_iv - dw_m)*y.w by exact MVT,
 * certified via strict interior Picard inclusion B_new subset int(B_all) on derivative slots. */

static __attribute__((noinline)) int j2_mvt_step_aff(I r, double h, I s_iv, double wt_mid,
                                                     double s_ref, I dw_iv, int full_j2,
                                                     Aff slot[6], I yv_box_out[4], I yv_diff_out[4]) {
    I hI = ipt(h), tI = iiv(0.0, h), rI = iadd(r, tI);
    double s_mid = imid(s_iv), dw_m = imid(dw_iv);
    I ds_iv = isub(s_iv, ipt(s_mid));
    I ddw_iv = isub(dw_iv, ipt(dw_m));
    I wt_pt = iadd(ipt(wt_mid), ipt(dw_m));
    I wt_all = iadd(ipt(wt_mid), iadd(imul(ipt(s_ref), ds_iv), dw_iv));
    J2 wJ_all = jpt(wt_all), wJ_pt = jpt(wt_pt);
    J2 wt2_all, wt2_pt, wt2_hull, wt2_diff;
    J2 y_all[4], y_pt[4], B_all[4], B_pt[4], dy[4], B_new[4];
    TJ2 yt_pt[4], yrem_pt[4];
    I J4_all[MAXN][MAXN], Jw4_all[MAXN], M4[MAXN][MAXN];
    I J4_pt[MAXN][MAXN], Jw4_pt[MAXN], M4_pt[MAXN][MAXN];
    I d_slot[6][4], yv_diff[4], B0_pt[4], B0_hull[4], y0_box[4];
    I hp = ipt(1.0);
    int nslots = full_j2 ? 6 : 3;
    int i, j, s, it;

    wJ_all.s = ipt(s_ref); wJ_all.w = ipt(1.0);
    wJ_pt.s  = ipt(s_ref); wJ_pt.w  = ipt(1.0);
    wt2_all = jsq(wJ_all); wt2_pt = jsq(wJ_pt);
    wt2_hull = j2_hull(wt2_all, wt2_pt);
    wt2_diff = jsub(wt2_all, wt2_pt);

    for (i = 0; i < PJET; i++) hp = imul(hp, hI);
    for (i = 0; i < 4; i++) { y_all[i] = y_pt[i] = jpt(ipt(0.0)); }

    for (s = 0; s < nslots; s++) {
        I box[4], pt4[4];
        aff_to_box(&slot[s], box);
        for (i = 0; i < 4; i++) pt4[i] = ipt(slot[s].mid[i]);
        j2_set_slot(y_all, s, box);
        j2_set_slot(y_pt,  s, pt4);
    }
    for (i = 0; i < 4; i++) {
        y_all[i].v = iadd(y_all[i].v, iadd(imul(ds_iv, y_all[i].s), imul(ddw_iv, y_all[i].w)));
    }

    /* 1. Rough Picard box B_pt for point Jet2 at (s_mid, dw_m) */
    j2_bg_rhs(r, wt2_pt, y_pt, dy);
    for (i = 0; i < 4; i++) B_pt[i] = j2_widen(jadd(y_pt[i], jscale(dy[i], tI)), 2.0, 1e-6);
    for (it = 0; it < 12; it++) {
        int ok = 1;
        j2_bg_rhs(rI, wt2_pt, B_pt, dy);
        for (i = 0; i < 4; i++) {
            B_new[i] = jadd(y_pt[i], jscale(dy[i], tI));
            if (!j2_isubset(B_new[i], B_pt[i])) ok = 0;
        }
        if (ok) { for (i = 0; i < 4; i++) B_pt[i] = B_new[i]; break; }
        for (i = 0; i < 4; i++) B_pt[i] = j2_hull(B_pt[i], j2_widen(B_new[i], 1.5, 1e-5));
        if (it == 11) return 0;
    }

    /* Enclose slot[0] (point trajectory box) on [0, h] */
    aff_to_box(&slot[0], y0_box);
    for (i = 0; i < 4; i++) B0_pt[i] = ihull(B_pt[i].v, iadd(y0_box[i], isym(1e-7)));
    for (it = 0; it < 10; it++) {
        int ok = 1;
        I y5[NBG], dy5[NBG], bn[4];
        y5[0] = B0_pt[0]; y5[1] = B0_pt[1]; y5[2] = ipt(1.0); y5[3] = B0_pt[2]; y5[4] = B0_pt[3];
        bg_rhs(rI, wt2_pt.v, y5, dy5);
        {
            I d4[4] = { dy5[0], dy5[1], dy5[3], dy5[4] };
            for (i = 0; i < 4; i++) {
                bn[i] = iadd(y0_box[i], imul(tI, d4[i]));
                if (!isubset(bn[i], B0_pt[i])) ok = 0;
            }
        }
        if (ok) { for (i = 0; i < 4; i++) B0_pt[i] = bn[i]; break; }
        for (i = 0; i < 4; i++) B0_pt[i] = ihull(B0_pt[i], iadd(bn[i], isym(0.5 * iwid(bn[i]) + 1e-7)));
        if (it == 9) return 0;
    }

    j2_bg_taylor(r, wt2_pt, y_pt, yt_pt);
    j2_bg_taylor(rI, wt2_pt, B_pt, yrem_pt);

    /* 2. Rigorous continuation Picard box B_all for derivative slots with MVT B_all.v */
    j2_bg_rhs(r, wt2_all, y_all, dy);
    for (i = 0; i < 4; i++) {
        B_all[i] = j2_hull(B_pt[i], j2_widen(jadd(y_all[i], jscale(dy[i], tI)), 2.0, 1e-5));
        B_all[i].v = iadd(B0_pt[i], iadd(imul(ds_iv, B_all[i].s), imul(ddw_iv, B_all[i].w)));
    }
    for (it = 0; it < 14; it++) {
        int ok = 1;
        j2_bg_rhs(rI, wt2_all, B_all, dy);
        for (i = 0; i < 4; i++) {
            B_new[i] = jadd(y_all[i], jscale(dy[i], tI));
            if (!j2_isubset_strict_slots(B_new[i], B_all[i], full_j2)) ok = 0;
        }
        if (ok) break;
        for (i = 0; i < 4; i++) {
            B_all[i] = j2_hull(B_all[i], j2_widen(B_new[i], 1.5, 1e-4));
            B_all[i].v = iadd(B0_pt[i], iadd(imul(ds_iv, B_all[i].s), imul(ddw_iv, B_all[i].w)));
        }
        if (it == 13) return 0;
    }
    if (yv_box_out) for (i = 0; i < 4; i++) yv_box_out[i] = B_all[i].v;

    /* 3. Advance slot[0] (point trajectory at (s_mid, dw_m)) */
    for (i = 0; i < 4; i++) B0_hull[i] = ihull(B0_pt[i], B_pt[i].v);
    bg4_jacobian(rI, wt2_pt.v, B0_hull, J4_pt, Jw4_pt);
    if (!certify_fund_mat(4, h, J4_pt, M4_pt)) return 0;
    {
        I phi0[MAXN], rem0[MAXN];
        for (i = 0; i < 4; i++) {
            phi0[i] = iadd(tj_eval(&yt_pt[i], PJET - 1, hI).v, imul(yrem_pt[i].c[PJET].v, hp));
            rem0[i] = ipt(0.0);
        }
        if (!aff_update(&slot[0], phi0, M4_pt, rem0)) return 0;
    }

    /* 4. Advance derivative slots 1..nslots-1 using O(h)-free d0_pt + exact MVT yv_diff */
    {
        I Bv_all[4], d0_init[4], d0_b[4], d0_n[4];
        j2_get_slot(B_all, 0, Bv_all);
        bg4_jacobian(rI, wt2_all.v, Bv_all, J4_all, Jw4_all);
        if (!certify_fund_mat(4, h, J4_all, M4)) return 0;

        for (i = 0; i < 4; i++) {
            d0_init[i] = isub(y0_box[i], y_pt[i].v);
            d0_b[i] = iadd(d0_init[i], isym(iwid(d0_init[i]) + 1e-13));
        }
        for (it = 0; it < 10; it++) {
            int ok = 1;
            for (i = 0; i < 4; i++) {
                I sum = ipt(0.0);
                for (j = 0; j < 4; j++) sum = iadd(sum, imul(J4_pt[i][j], d0_b[j]));
                d0_n[i] = iadd(d0_init[i], imul(tI, sum));
                if (!isubset(d0_n[i], d0_b[i])) ok = 0;
            }
            if (ok) { for (i = 0; i < 4; i++) d0_b[i] = d0_n[i]; break; }
            for (i = 0; i < 4; i++) d0_b[i] = ihull(d0_b[i], iadd(d0_n[i], isym(0.5 * iwid(d0_n[i]) + 1e-12)));
            if (it == 9) return 0;
        }
        for (i = 0; i < 4; i++) {
            yv_diff[i] = iadd(d0_b[i], iadd(imul(ds_iv, B_all[i].s), imul(ddw_iv, B_all[i].w)));
            if (yv_diff_out) yv_diff_out[i] = yv_diff[i];
        }

        J2 phi_pt_j2[4], B_hull[4], B_diff_acc[4];
        for (i = 0; i < 4; i++) {
            phi_pt_j2[i] = jadd(tj_eval(&yt_pt[i], PJET - 1, hI), jscale(yrem_pt[i].c[PJET], hp));
            B_hull[i] = j2_hull(B_all[i], B_pt[i]);
            B_diff_acc[i] = jpt(ipt(0.0));
            B_diff_acc[i].v = yv_diff[i];
        }

        for (s = 1; s < nslots; s++) {
            I f_s[MAXN], rem_s[MAXN], phi_s[MAXN];
            I d0[4], Db[4], Dn[4];
            J2D yD[4], dyD[4], wt2D = jd_make(wt2_hull, wt2_diff);
            for (i = 0; i < 4; i++) yD[i] = jd_make(B_hull[i], B_diff_acc[i]);
            j2d_bg_rhs(rI, wt2D, yD, dyD);
            for (i = 0; i < 4; i++) {
                if (s == 1) f_s[i] = dyD[i].s.d;
                else if (s == 2) f_s[i] = dyD[i].w.d;
                else if (s == 3) f_s[i] = dyD[i].ss.d;
                else if (s == 4) f_s[i] = dyD[i].sw.d;
                else f_s[i] = dyD[i].ww.d;
            }
            {
                I ys_all[4], ys_pt[4];
                j2_get_slot(y_all, s, ys_all);
                j2_get_slot(y_pt,  s, ys_pt);
                for (i = 0; i < 4; i++) {
                    d0[i] = isub(ys_all[i], ys_pt[i]);
                    Db[i] = iadd(d0[i], isym(iwid(d0[i]) + h * imag(f_s[i]) * 2.0 + 1e-13));
                }
                for (it = 0; it < 12; it++) {
                    int ok = 1;
                    for (i = 0; i < 4; i++) {
                        I sum = f_s[i];
                        for (j = 0; j < 4; j++) sum = iadd(sum, imul(J4_all[i][j], Db[j]));
                        Dn[i] = iadd(d0[i], imul(tI, sum));
                        if (!isubset(Dn[i], Db[i])) ok = 0;
                    }
                    if (ok) { for (i = 0; i < 4; i++) d_slot[s][i] = Dn[i]; break; }
                    for (i = 0; i < 4; i++) Db[i] = ihull(Db[i], iadd(Dn[i], isym(0.5 * iwid(Dn[i]) + 1e-12)));
                    if (it == 11) return 0;
                }
                j2_set_slot(B_diff_acc, s, d_slot[s]);
            }
            if (!certify_forced_vec(4, h, J4_all, f_s, rem_s)) return 0;
            j2_get_slot(phi_pt_j2, s, phi_s);
            if (!aff_update(&slot[s], phi_s, M4, rem_s)) return 0;
        }
    }
    return !g_bad;
}

static int init_mvt_slots(I r0, I s_iv, double wt_mid, double s_ref, I dw_iv, int full_j2, Aff slot[6]) {
    double s_mid = imid(s_iv), dw_m = imid(dw_iv);
    I ds_iv = isub(s_iv, ipt(s_mid));
    I wt_pt = iadd(ipt(wt_mid), ipt(dw_m));
    I wt_all = iadd(ipt(wt_mid), iadd(imul(ipt(s_ref), ds_iv), dw_iv));
    J2 y_pt[4], y_all[4];
    int nslots = full_j2 ? 6 : 3;
    int s;
    if (!certify_j2_origin(r0, ipt(s_mid), wt_pt, s_ref, y_pt)) return 0;
    if (!certify_j2_origin(r0, s_iv, wt_all, s_ref, y_all)) return 0;
    {
        I b4[4];
        j2_get_slot(y_pt, 0, b4);
        aff_from_box(&slot[0], 4, b4);
    }
    for (s = 1; s < nslots; s++) {
        I b4[4];
        j2_get_slot(y_all, s, b4);
        aff_from_box(&slot[s], 4, b4);
    }
    return !g_bad;
}

static void mvt_eval_v(const Aff slot[6], I ds_iv, I ddw_iv, I out[4]) {
    I v0[4], vs[4], vw[4];
    int i;
    aff_to_box(&slot[0], v0);
    aff_to_box(&slot[1], vs);
    aff_to_box(&slot[2], vw);
    for (i = 0; i < 4; i++)
        out[i] = iadd(v0[i], iadd(imul(ds_iv, vs[i]), imul(ddw_iv, vw[i])));
}

static __attribute__((noinline)) int certify_mass_derivs_mvt(I sigma_iv, double wt_mid, double s_ref,
                                                             double dw_rad, double R_star,
                                                             I *Mp_out, I *Mpp_out, I *M_out,
                                                             I *w0p_out, int *nondecay_out,
                                                             TailCert *tc_out) {
    double r_start = 0.03125;
    double s_mid = imid(sigma_iv);
    I r0 = ipt(r_start);
    I ds_iv = isub(sigma_iv, ipt(s_mid));
    I dw_iv = isym(dw_rad);
    I wt_iv = iadd(ipt(wt_mid), iadd(imul(ipt(s_ref), ds_iv), dw_iv));
    I wt2_iv = isq(wt_iv);
    Aff slot[6];
    J2 y[4];
    TailCert tc;
    I yv_R[4], yv_box[4];
    double r_cur;
    int s;

    *Mp_out = ipt(0.0); *Mpp_out = ipt(0.0); *M_out = ipt(0.0); *w0p_out = ipt(0.0);
    *nondecay_out = 0;
    if (tc_out) memset(tc_out, 0, sizeof(*tc_out));
    g_bad = 0;
    if (!init_mvt_slots(r0, sigma_iv, wt_mid, s_ref, dw_iv, 1, slot)) return 0;
    for (r_cur = r_start; r_cur < R_star - 1e-12; ) {
        double h = step_size_at(r_cur);
        if (r_cur + h > R_star) h = R_star - r_cur;
        if (!j2_mvt_step_aff(ipt(r_cur), h, sigma_iv, wt_mid, s_ref, dw_iv, 1, slot, yv_box, NULL)) return 0;
        if (!ipos(yv_box[2])) return 0;
        r_cur += h;
    }
    mvt_eval_v(slot, ds_iv, dw_iv, yv_R);
    j2_set_slot(y, 0, yv_R);
    for (s = 1; s < 6; s++) {
        I b4[4];
        aff_to_box(&slot[s], b4);
        j2_set_slot(y, s, b4);
    }

    /* Certify exterior funnel & MVT shooting at dw = -dw_rad and +dw_rad for ALL sigma in sigma_iv */
    {
        I A_R = yv_R[0], C_R = yv_R[1], phi_R = yv_R[2];
        I m_R = imul(ipt(0.5 * R_star), isub(ipt(1.0), iinv(A_R)));
        I c_R = idiv(C_R, A_R);
        double phi_max = ihi(phi_R);
        double dm_boot = 1e-4, dnu_boot = 1e-4, rho_abs_max = 1.0;
        int pass;
        double M_lo = ilo(m_R), M_hi = ihi(m_R) + dm_boot;
        double delta_hi = dnu_boot, kdec = 0.35;
        I M_iv = iiv(M_lo, M_hi);
        I c_inf_iv, w0_iv, kap_iv;
        double c1_f = 0.0, b_lo_f = 0.0, b_hi_f = 0.0, klo_f = 0.0, khi_f = 0.0;

        for (pass = 0; pass < 3; pass++) {
            I one_m_d = isub(ipt(1.0), ipt(delta_hi));
            if (!ipos(one_m_d)) return 0;
            I exp_m_d = iiv(ilo(one_m_d), 1.0);
            c_inf_iv = imul(c_R, exp_m_d);
            w0_iv = imul(wt_iv, isqrt(c_inf_iv));
            if (!(ihi(w0_iv) < 0.99 && ilo(w0_iv) > 0.1)) return 0;
            kap_iv = isqrt(isub(ipt(1.0), isq(w0_iv)));
            {
                double wm = imid(w0_iv), km = imid(kap_iv), Mm = imid(M_iv);
                double c2_f, B2_f = 0.50;
                set_round_near();
                c1_f = -1.0 + Mm * (2.0 * wm * wm - 1.0) / km;
                c2_f = (c1_f*c1_f + c1_f - 2.0*Mm*km + 4.0*Mm*Mm*(3.0*wm*wm - 1.0)) / (2.0 * km);
                klo_f = ihi(kap_iv) + 5e-5;
                khi_f = ilo(kap_iv) - 5e-5;
                b_lo_f = c2_f - B2_f;
                b_hi_f = c2_f + B2_f;
                set_round_up();
                c1_f = to_dyadic24(c1_f); klo_f = to_dyadic24(klo_f); khi_f = to_dyadic24(khi_f);
                b_lo_f = to_dyadic24(b_lo_f); b_hi_f = to_dyadic24(b_hi_f);
            }
            {
                I u_all = iiv(0.0, ihi(iinv(ipt(R_star))));
                I u2_all = isq(u_all);
                I rhi_all = iadd(ipt(-khi_f), iadd(imul(ipt(c1_f), u_all), imul(ipt(b_hi_f), u2_all)));
                I rlo_all = iadd(ipt(-klo_f), iadd(imul(ipt(c1_f), u_all), imul(ipt(b_lo_f), u2_all)));
                if (!(ihi(rhi_all) < -0.25)) return 0;
                kdec = ilo(ineg(rhi_all));
                if (!(ilo(imul(ipt(1.5), ipt(kdec))) > ihi(kap_iv) &&
                      ilo(imul(ipt(1.5), ipt(kdec))) > klo_f)) return 0;
                rho_abs_max = dmax(imag(rhi_all), imag(rlo_all));
            }
            {
                I kI = ipt(kdec), k2 = imul(kI, ipt(2.0)), R_I = ipt(R_star);
                I I1 = iadd(idiv(R_I, k2), iinv(isq(k2)));
                I I2 = iadd(idiv(isq(R_I), k2), iadd(idiv(iscale(R_I, 2.0), isq(k2)),
                                                     idiv(ipt(2.0), imul(k2, isq(k2)))));
                I C_max = ipt(ihi(C_R));
                I A_max = iinv(isub(ipt(1.0), idiv(ipt(2.0 * M_hi), R_I)));
                I coeff_m = iscale(iadd(iadd(imul(wt2_iv, C_max), ipt(1.0)), isq(ipt(rho_abs_max))), 0.5);
                I dm_new = imul(imul(coeff_m, isq(ipt(phi_max))), I2);
                I coeff_nu = iscale(iadd(imul(A_max, imul(wt2_iv, C_max)), isq(ipt(rho_abs_max))), 2.0);
                I dnu_new = imul(imul(coeff_nu, isq(ipt(phi_max))), I1);
                if (pass == 2) {
                    if (!(ihi(dm_new) <= dm_boot && ihi(dnu_new) <= delta_hi)) return 0;
                    M_iv = iiv(ilo(m_R), ihi(iadd(m_R, dm_new)));
                } else {
                    dm_boot  = ihi(dm_new) * 2.0 + 1e-12;
                    delta_hi = ihi(dnu_new) * 2.0 + 1e-12;
                    M_hi = ihi(m_R) + dm_boot;
                    M_iv = iiv(M_lo, M_hi);
                }
            }
        }

        {
            int nu_sub = 32, j;
            double u_grid[33];
            I one_m_d = isub(ipt(1.0), ipt(delta_hi));
            I exp_d;
            if (!ipos(one_m_d)) return 0;
            exp_d = iiv(1.0, ihi(iinv(one_m_d)));
            if (!(ilo(imul(ipt(kdec), ipt(R_star))) > 1.0)) return 0;
            if (!(ilo(imul(ipt(2.0), imul(ipt(kdec), ipt(R_star)))) > 3.0)) return 0;
            if (!(ilo(idiv(iscale(M_iv, 2.0), isq(ipt(R_star)))) >
                  ihi(imul(ipt(R_star), isq(ipt(phi_max)))))) return 0;

            u_grid[0] = 0.0;
            for (j = 1; j < nu_sub; j++) {
                u_grid[j] = ilo(idiv(ipt((double)j), imul(ipt((double)nu_sub), ipt(R_star))));
                if (u_grid[j] < u_grid[j - 1]) u_grid[j] = u_grid[j - 1];
            }
            u_grid[nu_sub] = ihi(iinv(ipt(R_star)));

            for (j = 0; j < nu_sub; j++) {
                I uI = iiv(u_grid[j], u_grid[j + 1]);
                I Ainv_u = isub(ipt(1.0), imul(iscale(M_iv, 2.0), uI));
                if (!ipos(Ainv_u)) return 0;
                I A_u = iinv(Ainv_u);
                I w2_iv = imul(isq(w0_iv), exp_d);
                I one_m_2w2 = isub(ipt(1.0), iscale(w2_iv, 2.0));
                I M2 = isq(M_iv), u2 = isq(uI);
                I rphi2_box = iiv(0.0, ihi(imul(ipt(R_star), isq(ipt(phi_max)))));
                int bar;
                for (bar = 0; bar < 2; bar++) {
                    I kI = ipt(bar == 0 ? khi_f : klo_f);
                    I bI = ipt(bar == 0 ? b_hi_f : b_lo_f);
                    I c1I = ipt(c1_f);
                    I rho_b = iadd(ineg(kI), iadd(imul(c1I, uI), imul(bI, u2)));
                    I t0 = isub(isub(ipt(1.0), w2_iv), isq(kI));
                    I t1 = iadd(imul(iscale(kI, 2.0), iadd(c1I, ipt(1.0))),
                                imul(iscale(M_iv, 2.0), one_m_2w2));
                    I t2 = isub(isub(imul(iscale(kI, 2.0), bI), c1I), isq(c1I));
                    t2 = iadd(t2, imul(iscale(M_iv, 2.0), imul(kI, A_u)));
                    t2 = iadd(t2, imul(iscale(M2, 4.0), imul(A_u, isub(one_m_2w2, imul(A_u, w2_iv)))));
                    t2 = isub(t2, imul(uI, iscale(iadd(imul(c1I, bI), imul(M_iv, imul(c1I, A_u))), 2.0)));
                    t2 = isub(t2, imul(u2, iadd(isq(bI), imul(iscale(M_iv, 2.0), imul(bI, A_u)))));
                    I lhs = iadd(t0, iadd(imul(uI, t1), iadd(imul(u2, t2), imul(rphi2_box, imul(A_u, rho_b)))));
                    if (bar == 0 && !ipos(lhs)) return 0;
                    if (bar == 1 && !ineg_s(lhs)) return 0;
                }
            }
        }

        /* FIRST-EXIT MVT shooting at dw = -dw_rad and +dw_rad, ruling out opposite earlier exit! */
        {
            double r_max_ext = R_star + 45.0;
            int side;
            for (side = 0; side < 2; side++) {
                I dws = ipt(side == 0 ? -dw_rad : dw_rad);
                I ddws = isub(dws, ipt(imid(dws)));
                Aff sh[6];
                I ys[4], yb[4];
                int exited = 0;
                if (!init_mvt_slots(r0, sigma_iv, wt_mid, s_ref, dws, 0, sh)) return 0;
                for (r_cur = r_start; r_cur < R_star - 1e-12; ) {
                    double h = step_size_at(r_cur);
                    if (r_cur + h > R_star) h = R_star - r_cur;
                    if (!j2_mvt_step_aff(ipt(r_cur), h, sigma_iv, wt_mid, s_ref, dws, 0, sh, yb, NULL)) return 0;
                    if (!ipos(yb[2])) return 0;
                    r_cur += h;
                }
                mvt_eval_v(sh, ds_iv, ddws, ys);
                if (!ipos(ys[2])) return 0;
                {
                    I rlo_R, rhi_R, rho_R = idiv(ys[3], ys[2]);
                    eval_funnel_barriers(klo_f, khi_f, c1_f, b_lo_f, b_hi_f, ipt(R_star), &rlo_R, &rhi_R);
                    if (side == 0) {
                        if (ilo(rho_R) > ihi(rhi_R)) exited = 1;
                        else if (!(ilo(rho_R) > ihi(rlo_R))) return 0;
                    } else {
                        if (ihi(rho_R) < ilo(rlo_R)) exited = 1;
                        else if (!(ihi(rho_R) < ilo(rhi_R))) return 0;
                    }
                }
                {
                    I ws_iv = iadd(ipt(wt_mid), iadd(imul(ipt(s_ref), ds_iv), dws));
                    I ws2_iv = isq(ws_iv);
                    I rho_prev = idiv(ys[3], ys[2]);
                    for (r_cur = R_star; !exited && r_cur < r_max_ext; ) {
                        double h = step_size_at(r_cur);
                        double r_next = r_cur + h;
                        I rlo_st, rhi_st, rlo_en, rhi_en, rho_st, rho_en;
                        if (!j2_mvt_step_aff(ipt(r_cur), h, sigma_iv, wt_mid, s_ref, dws, 0, sh, yb, NULL)) break;
                        if (!ipos(yb[2])) break;
                        rho_st = enclose_rho_step(ipt(r_cur), h, ws2_iv, rho_prev, yb[0], yb[1], yb[2], yb[3]);
                        eval_funnel_barriers(klo_f, khi_f, c1_f, b_lo_f, b_hi_f, iiv(r_cur, r_next), &rlo_st, &rhi_st);
                        if (side == 0) {
                            if (!(ilo(rho_st) > ihi(rlo_st))) break;
                        } else {
                            if (!(ihi(rho_st) < ilo(rhi_st))) break;
                        }
                        mvt_eval_v(sh, ds_iv, ddws, ys);
                        if (!ipos(ys[2])) break;
                        rho_en = idiv(ys[3], ys[2]);
                        eval_funnel_barriers(klo_f, khi_f, c1_f, b_lo_f, b_hi_f, ipt(r_next), &rlo_en, &rhi_en);
                        if (side == 0) {
                            if (ilo(rho_en) > ihi(rhi_en)) { exited = 1; break; }
                        } else {
                            if (ihi(rho_en) < ilo(rlo_en)) { exited = 1; break; }
                        }
                        rho_prev = rho_en;
                        r_cur = r_next;
                    }
                }
                if (!exited) return 0;
            }
        }

        tc.M_adm = M_iv; tc.w0 = w0_iv; tc.kappa = kap_iv; tc.c_inf = c_inf_iv;
        tc.c1_f = c1_f; tc.b_lo_f = b_lo_f; tc.b_hi_f = b_hi_f;
        tc.klo_f = klo_f; tc.khi_f = khi_f; tc.kdec = kdec; tc.rho_abs_max = rho_abs_max;
        tc.phi_max = phi_max; tc.delta_tail = delta_hi; tc.R_star = R_star;
        if (tc_out) *tc_out = tc;
    }

    return certify_tail_derivs(&tc, wt_iv, s_ref, R_star, yv_R[1], y, slot,
                               Mp_out, Mpp_out, M_out, w0p_out, nondecay_out);
}

/* MVT Tangent-Coupled Shifted-Eigenvalue Plucker Step (for spectral isolation on [sigma_L, sigma_R]) */
static __attribute__((noinline)) int full_step_mvt_aff(I r, double h, I s_iv, double wt_mid,
                                                       double s_ref, I dw_iv, Aff slot[6], Aff *plk,
                                                       I *symp_io, I *det_box_out, I *ddet_box_out,
                                                       I lam_shift) {
    I hI = ipt(h), tI = iiv(0.0, h), rI = iadd(r, tI);
    double s_mid = imid(s_iv);
    I ds_iv = isub(s_iv, ipt(s_mid));
    I wt_pt = ipt(wt_mid);
    I wt_iv = iadd(ipt(wt_mid), iadd(imul(ipt(s_ref), ds_iv), dw_iv));
    I y_pt[NFULL], B_pt[NFULL], B_all[NFULL], dy[NFULL], B_new[NFULL], y_box[NFULL];
    T yt_pt[NFULL], yrem_pt[NFULL];
    I bg_cur4[4], bg_cur[NBG], bg_diff4[4], bg_diff[NBG], yv_box4[4], plk_cur[5];
    int i, j, k, it;

    mvt_eval_v(slot, ds_iv, dw_iv, bg_cur4);
    bg_cur[0] = bg_cur4[0]; bg_cur[1] = bg_cur4[1];
    bg_cur[2] = isqrt(imul(bg_cur4[0], bg_cur4[1]));
    bg_cur[3] = bg_cur4[2]; bg_cur[4] = bg_cur4[3];
    aff_to_box(plk, plk_cur);

    y_pt[0] = ipt(slot[0].mid[0]); y_pt[1] = ipt(slot[0].mid[1]);
    y_pt[2] = isqrt(imul(y_pt[0], y_pt[1]));
    y_pt[3] = ipt(slot[0].mid[2]); y_pt[4] = ipt(slot[0].mid[3]);
    for (i = 0; i < 5; i++) y_pt[5 + i] = ipt(plk->mid[i]);
    y_pt[10] = ipt(imid(*symp_io));

    /* 1. Advance MVT tangent-coupled background (3 slots: v, s, w) */
    if (!j2_mvt_step_aff(r, h, s_iv, wt_mid, s_ref, dw_iv, 0, slot, yv_box4, bg_diff4)) return 0;
    y_box[0] = yv_box4[0]; y_box[1] = yv_box4[1];
    y_box[2] = isqrt(imul(yv_box4[0], yv_box4[1]));
    y_box[3] = yv_box4[2]; y_box[4] = yv_box4[3];

    /* 2. Rough Picard box B_pt for point trajectory of full 11-var system */
    full_rhs(r, wt_pt, y_pt, dy, 1.0, lam_shift);
    for (i = 0; i < NFULL; i++) {
        I lin = iadd(y_pt[i], imul(tI, dy[i]));
        B_pt[i] = iadd(lin, isym(2.0 * iwid(lin) + 1e-7 * (1.0 + imag(y_pt[i]))));
    }
    for (it = 0; it < 12; it++) {
        int ok = 1;
        full_rhs(rI, wt_pt, B_pt, dy, 1.0, lam_shift);
        for (i = 0; i < NFULL; i++) {
            B_new[i] = iadd(y_pt[i], imul(tI, dy[i]));
            if (!isubset(B_new[i], B_pt[i])) ok = 0;
        }
        if (ok) { for (i = 0; i < NFULL; i++) B_pt[i] = B_new[i]; break; }
        for (i = 0; i < NFULL; i++)
            B_pt[i] = ihull(B_pt[i], iadd(B_new[i], isym(1.5 * iwid(B_new[i]) + 1e-6 * (1.0 + imag(B_pt[i])))));
        if (it == 11) return 0;
    }

    full_taylor(r, wt_pt, y_pt, yt_pt, 1.0, lam_shift);
    full_taylor(rI, wt_pt, B_pt, yrem_pt, 1.0, lam_shift);

    /* Tight MVT diff for H = sqrt(A*C): dH = (A_hull*dC + C_hull*dA) / (2 * H_hull) */
    {
        I A_h = ihull(y_box[0], B_pt[0]), C_h = ihull(y_box[1], B_pt[1]), H_h = ihull(y_box[2], B_pt[2]);
        bg_diff[0] = bg_diff4[0];
        bg_diff[1] = bg_diff4[1];
        bg_diff[2] = idiv(iadd(imul(A_h, bg_diff4[1]), imul(C_h, bg_diff4[0])), iscale(H_h, 2.0));
        bg_diff[3] = bg_diff4[2];
        bg_diff[4] = bg_diff4[3];
    }

    /* 3. Rough Picard box B_all for Plucker coords */
    for (i = 0; i < NBG; i++) B_all[i] = y_box[i];
    for (i = 0; i < 5; i++) B_all[5 + i] = ihull(B_pt[5 + i], plk_cur[i]);
    B_all[10] = ihull(B_pt[10], *symp_io);
    for (it = 0; it < 12; it++) {
        int ok = 1;
        full_rhs(rI, wt_iv, B_all, dy, 1.0, lam_shift);
        for (i = 5; i < NFULL; i++) {
            I init_i = (i < 10) ? plk_cur[i - 5] : *symp_io;
            B_new[i] = iadd(init_i, imul(tI, dy[i]));
            if (!isubset(B_new[i], B_all[i])) ok = 0;
        }
        if (ok) { for (i = 5; i < NFULL; i++) B_all[i] = B_new[i]; break; }
        for (i = 5; i < NFULL; i++)
            B_all[i] = ihull(B_all[i], iadd(B_new[i], isym(1.5 * iwid(B_new[i]) + 1e-6 * (1.0 + imag(B_all[i])))));
        if (it == 11) return 0;
    }

    {
        I hp = ipt(1.0), tIp = ipt(1.0);
        for (i = 0; i < PDEG; i++) { hp = imul(hp, hI); tIp = imul(tIp, tI); }
        I qA, m11A, v12A, m22A;
        puls_coeffs_sh(rI, wt_iv, y_box, lam_shift, &qA, &m11A, &v12A, &m22A);

        I L5[MAXN][MAXN], dL5[MAXN][MAXN], M5[MAXN][MAXN], Mbox[MAXN][MAXN];
        T yt_cur[NFULL], yt_rem[NFULL], L_cur[5], L_rem[5];
        I y_dummy[NFULL];
        for (i = 0; i < NBG; i++) y_dummy[i] = bg_cur[i];
        for (i = 5; i < NFULL; i++) y_dummy[i] = ipt(0.0);
        full_taylor_ext(r,  wt_iv, y_dummy, yt_cur, 1.0, lam_shift, L_cur);
        for (i = 0; i < NBG; i++) y_dummy[i] = y_box[i];
        full_taylor_ext(rI, wt_iv, y_dummy, yt_rem, 1.0, lam_shift, L_rem);

        for (i = 0; i < 5; i++) for (j = 0; j < 5; j++) L5[i][j] = dL5[i][j] = ipt(0.0);
        L5[0][2] = ipt(1.0);  L5[0][3] = ipt(-1.0);
        L5[1][0] = v12A;      L5[1][2] = ineg(qA);  L5[1][3] = ineg(qA);
        L5[2][0] = m22A;      L5[2][1] = iscale(qA, 2.0); L5[2][4] = ipt(1.0);
        L5[3][0] = ineg(m11A); L5[3][1] = iscale(qA, 2.0); L5[3][4] = ipt(-1.0);
        L5[4][1] = ineg(iscale(v12A, 2.0)); L5[4][2] = m11A; L5[4][3] = ineg(m22A);

        {
            I Mn[MAXN][MAXN];
            for (i = 0; i < 5; i++) for (j = 0; j < 5; j++) {
                I base = iadd(ipt(i == j ? 1.0 : 0.0), imul(tI, L5[i][j]));
                Mbox[i][j] = iadd(base, isym(0.25 * iwid(base) + 1e-4));
            }
            for (it = 0; it < 12; it++) {
                int ok = 1;
                for (i = 0; i < 5; i++) for (j = 0; j < 5; j++) {
                    I s = ipt(0.0);
                    for (k = 0; k < 5; k++) s = iadd(s, imul(L5[i][k], Mbox[k][j]));
                    Mn[i][j] = iadd(ipt(i == j ? 1.0 : 0.0), imul(tI, s));
                    if (!isubset(Mn[i][j], Mbox[i][j])) ok = 0;
                }
                if (ok) { for (i = 0; i < 5; i++) for (j = 0; j < 5; j++) Mbox[i][j] = Mn[i][j]; break; }
                for (i = 0; i < 5; i++) for (j = 0; j < 5; j++)
                    Mbox[i][j] = ihull(Mbox[i][j], iadd(Mn[i][j], isym(0.5 * iwid(Mn[i][j]) + 1e-3)));
                if (it == 11) return 0;
            }
        }

        {
            I Mc[M5ORD + 1][5][5], Mb[M5ORD + 1][5][5];
            I h6 = ipt(1.0);
            int d, m;
            for (d = 0; d < M5ORD; d++) h6 = imul(h6, hI);
            for (i = 0; i < 5; i++) for (j = 0; j < 5; j++) {
                Mc[0][i][j] = ipt(i == j ? 1.0 : 0.0);
                Mb[0][i][j] = Mbox[i][j];
            }
            for (d = 0; d < M5ORD; d++) {
                I inv_dp1 = irat(1, d + 1);
                for (i = 0; i < 5; i++) for (j = 0; j < 5; j++) {
                    I sc = ipt(0.0), sb = ipt(0.0);
                    for (m = 0; m <= d; m++) {
                        I qc = L_cur[0].c[m], m11c = L_cur[1].c[m], v12c = L_cur[2].c[m], m22c = L_cur[4].c[m];
                        I qr = L_rem[0].c[m], m11r = L_rem[1].c[m], v12r = L_rem[2].c[m], m22r = L_rem[4].c[m];
                        int ri = d - m;
                        if (i == 0) {
                            if (m == 0) {
                                sc = iadd(sc, isub(Mc[ri][2][j], Mc[ri][3][j]));
                                sb = iadd(sb, isub(Mb[ri][2][j], Mb[ri][3][j]));
                            }
                        } else if (i == 1) {
                            sc = iadd(sc, isub(imul(v12c, Mc[ri][0][j]), imul(qc, iadd(Mc[ri][2][j], Mc[ri][3][j]))));
                            sb = iadd(sb, isub(imul(v12r, Mb[ri][0][j]), imul(qr, iadd(Mb[ri][2][j], Mb[ri][3][j]))));
                        } else if (i == 2) {
                            I t1c = iadd(imul(m22c, Mc[ri][0][j]), iscale(imul(qc, Mc[ri][1][j]), 2.0));
                            I t1b = iadd(imul(m22r, Mb[ri][0][j]), iscale(imul(qr, Mb[ri][1][j]), 2.0));
                            if (m == 0) { t1c = iadd(t1c, Mc[ri][4][j]); t1b = iadd(t1b, Mb[ri][4][j]); }
                            sc = iadd(sc, t1c); sb = iadd(sb, t1b);
                        } else if (i == 3) {
                            I t1c = iadd(ineg(imul(m11c, Mc[ri][0][j])), iscale(imul(qc, Mc[ri][1][j]), 2.0));
                            I t1b = iadd(ineg(imul(m11r, Mb[ri][0][j])), iscale(imul(qr, Mb[ri][1][j]), 2.0));
                            if (m == 0) { t1c = isub(t1c, Mc[ri][4][j]); t1b = isub(t1b, Mb[ri][4][j]); }
                            sc = iadd(sc, t1c); sb = iadd(sb, t1b);
                        } else {
                            sc = iadd(sc, isub(iadd(ineg(iscale(imul(v12c, Mc[ri][1][j]), 2.0)), imul(m11c, Mc[ri][2][j])), imul(m22c, Mc[ri][3][j])));
                            sb = iadd(sb, isub(iadd(ineg(iscale(imul(v12r, Mb[ri][1][j]), 2.0)), imul(m11r, Mb[ri][2][j])), imul(m22r, Mb[ri][3][j])));
                        }
                    }
                    Mc[d + 1][i][j] = imul(sc, inv_dp1);
                    Mb[d + 1][i][j] = imul(sb, inv_dp1);
                }
            }
            for (i = 0; i < 5; i++) for (j = 0; j < 5; j++) {
                I s = Mc[M5ORD - 1][i][j];
                for (d = M5ORD - 2; d >= 0; d--) s = iadd(imul(s, hI), Mc[d][i][j]);
                M5[i][j] = iadd(s, imul(Mb[M5ORD][i][j], h6));
            }
        }

        {
            I bg_hull[NBG], dq, dm11, dv12, dm22;
            for (i = 0; i < NBG; i++) bg_hull[i] = ihull(y_box[i], B_pt[i]);
            puls_coeffs_diff(rI, wt_iv, wt_pt, bg_hull, bg_diff, lam_shift, &dq, &dm11, &dv12, &dm22);
            dL5[1][0] = dv12;       dL5[1][2] = ineg(dq);    dL5[1][3] = ineg(dq);
            dL5[2][0] = dm22;       dL5[2][1] = iscale(dq, 2.0);
            dL5[3][0] = ineg(dm11); dL5[3][1] = iscale(dq, 2.0);
            dL5[4][1] = ineg(iscale(dv12, 2.0)); dL5[4][2] = dm11; dL5[4][3] = ineg(dm22);
        }

        {
            I phi_pt[MAXN], f_box[MAXN], rem_vec[MAXN], dz_cur[5], step_box[5];
            for (i = 0; i < 5; i++) {
                phi_pt[i] = iadd(teval(&yt_pt[5 + i], PDEG - 1, hI), imul(yrem_pt[5 + i].c[PDEG], hp));
                dz_cur[i] = isub(plk_cur[i], ipt(plk->mid[i]));
                I s = ipt(0.0);
                for (j = 0; j < 5; j++) s = iadd(s, imul(dL5[i][j], B_pt[5 + j]));
                f_box[i] = s;
            }
            if (!certify_forced_vec(5, h, L5, f_box, rem_vec)) return 0;
            for (i = 0; i < 5; i++) {
                I pt_s = iadd(teval(&yt_pt[5 + i], PDEG - 1, tI), imul(yrem_pt[5 + i].c[PDEG], tIp));
                I dev = ihull(ipt(0.0), rem_vec[i]);
                for (j = 0; j < 5; j++) dev = iadd(dev, imul(Mbox[i][j], dz_cur[j]));
                step_box[i] = iadd(pt_s, dev);
            }
            if (det_box_out) *det_box_out = step_box[0];
            if (ddet_box_out) *ddet_box_out = isub(step_box[2], step_box[3]);
            if (!aff_update(plk, phi_pt, M5, rem_vec)) return 0;
        }
    }
    return !g_bad;
}

/* Certify shifted mode count N_{< lam_shift}(sigma) across an entire subinterval sigma_iv using MVT! */
static __attribute__((noinline)) int certify_star_modes_mvt_sh(I sigma_iv, double wt_mid, double s_ref,
                                                               double dw_rad, double R_star,
                                                               int expected_modes, I lam_shift,
                                                               ModeCert *mc) {
    double r_start = 0.03125;
    double s_mid = imid(sigma_iv);
    I r0 = ipt(r_start);
    I ds_iv = isub(sigma_iv, ipt(s_mid));
    I dw_iv = isym(dw_rad);
    I wt_iv = iadd(ipt(wt_mid), iadd(imul(ipt(s_ref), ds_iv), dw_iv));
    I wt2_iv = isq(wt_iv);
    BgOrigin orig;
    Aff slot[6], plk_aff;
    I y[NFULL], plk[5], symp, yv_R[4];
    int n_zeros = 0, prev_sign = 1;
    double r_cur;
    I r_zero = ipt(0.0);

    memset(mc, 0, sizeof(*mc));
    g_bad = 0;

    /* Origin [0, r0]: MVT background + Plucker origin (with det(U)/r^3 > 0!) */
    if (!init_mvt_slots(r0, sigma_iv, wt_mid, s_ref, dw_iv, 0, slot)) return 0;
    if (!certify_bg_origin(r0, sigma_iv, wt_iv, &orig, y)) return 0;
    if (!certify_puls_origin(r0, wt_iv, &orig, lam_shift, y)) return 0;
    aff_from_box(&plk_aff, 5, y + 5);
    symp = y[10];

    /* Integrate MVT background + Plucker to R_star */
    for (r_cur = r_start; r_cur < R_star - 1e-12; ) {
        double h = step_size_at(r_cur);
        if (r_cur + h > R_star) h = R_star - r_cur;
        I det_end, det_box, ddet_box, plk_inv;
        if (!full_step_mvt_aff(ipt(r_cur), h, sigma_iv, wt_mid, s_ref, dw_iv, slot, &plk_aff,
                               &symp, &det_box, &ddet_box, lam_shift)) return 0;
        aff_to_box(&plk_aff, plk);
        if (!iin0(symp)) return 0;
        plk_inv = iadd(imul(plk[0], plk[4]), iadd(isq(plk[1]), imul(plk[2], plk[3])));
        if (!iin0(plk_inv)) return 0;
        det_end = plk[0];
        if (prev_sign == 1) {
            if (ipos(det_box)) {
            } else if (ineg_s(det_end)) {
                if (!ineg_s(ddet_box)) return 0;
                n_zeros++; r_zero = iiv(r_cur, r_cur + h); prev_sign = -1;
            } else {
                if (!ineg_s(ddet_box)) return 0;
                r_zero = iiv(r_cur, r_cur + h); prev_sign = 0;
            }
        } else if (prev_sign == 0) {
            if (!ineg_s(ddet_box)) return 0;
            r_zero = iiv(ilo(r_zero), r_cur + h);
            if (ineg_s(det_end)) { n_zeros++; prev_sign = -1; }
        } else {
            if (!ineg_s(det_box)) return 0;
        }
        r_cur += h;
        scale_plucker_aff(&plk_aff, &symp);
    }
    mvt_eval_v(slot, ds_iv, dw_iv, yv_R);
    if (!ipos(yv_R[2])) return 0;

    /* Certify exterior funnel & MVT shooting at dw = +/- dw_rad for ALL sigma in sigma_iv */
    {
        I A_R = yv_R[0], C_R = yv_R[1], phi_R = yv_R[2];
        I m_R = imul(ipt(0.5 * R_star), isub(ipt(1.0), iinv(A_R)));
        I c_R = idiv(C_R, A_R);
        double phi_max = ihi(phi_R);
        double dm_boot = 1e-4, dnu_boot = 1e-4, rho_abs_max = 1.0;
        int pass;
        double M_lo = ilo(m_R), M_hi = ihi(m_R) + dm_boot;
        double delta_hi = dnu_boot, kdec = 0.35;
        I M_iv = iiv(M_lo, M_hi), c_inf_iv, w0_iv, kap_iv;
        double c1_f = 0.0, b_lo_f = 0.0, b_hi_f = 0.0, klo_f = 0.0, khi_f = 0.0;

        for (pass = 0; pass < 3; pass++) {
            I one_m_d = isub(ipt(1.0), ipt(delta_hi));
            if (!ipos(one_m_d)) return 0;
            I exp_m_d = iiv(ilo(one_m_d), 1.0);
            c_inf_iv = imul(c_R, exp_m_d);
            w0_iv = imul(wt_iv, isqrt(c_inf_iv));
            if (!(ihi(w0_iv) < 0.99 && ilo(w0_iv) > 0.1)) return 0;
            kap_iv = isqrt(isub(ipt(1.0), isq(w0_iv)));
            {
                double wm = imid(w0_iv), km = imid(kap_iv), Mm = imid(M_iv), c2_f;
                set_round_near();
                c1_f = -1.0 + Mm * (2.0 * wm * wm - 1.0) / km;
                c2_f = (c1_f*c1_f + c1_f - 2.0*Mm*km + 4.0*Mm*Mm*(3.0*wm*wm - 1.0)) / (2.0 * km);
                klo_f = ihi(kap_iv) + 5e-5; khi_f = ilo(kap_iv) - 5e-5;
                b_lo_f = c2_f - 0.50; b_hi_f = c2_f + 0.50;
                set_round_up();
                c1_f = to_dyadic24(c1_f); klo_f = to_dyadic24(klo_f); khi_f = to_dyadic24(khi_f);
                b_lo_f = to_dyadic24(b_lo_f); b_hi_f = to_dyadic24(b_hi_f);
            }
            {
                I u_all = iiv(0.0, ihi(iinv(ipt(R_star))));
                I u2_all = isq(u_all);
                I rhi_all = iadd(ipt(-khi_f), iadd(imul(ipt(c1_f), u_all), imul(ipt(b_hi_f), u2_all)));
                I rlo_all = iadd(ipt(-klo_f), iadd(imul(ipt(c1_f), u_all), imul(ipt(b_lo_f), u2_all)));
                if (!(ihi(rhi_all) < -0.25)) return 0;
                kdec = ilo(ineg(rhi_all));
                if (!(ilo(imul(ipt(1.5), ipt(kdec))) > ihi(kap_iv) &&
                      ilo(imul(ipt(1.5), ipt(kdec))) > klo_f)) return 0;
                rho_abs_max = dmax(imag(rhi_all), imag(rlo_all));
            }
            {
                I kI = ipt(kdec), k2 = imul(kI, ipt(2.0)), R_I = ipt(R_star);
                I I1 = iadd(idiv(R_I, k2), iinv(isq(k2)));
                I I2 = iadd(idiv(isq(R_I), k2), iadd(idiv(iscale(R_I, 2.0), isq(k2)),
                                                     idiv(ipt(2.0), imul(k2, isq(k2)))));
                I C_max = ipt(ihi(C_R));
                I A_max = iinv(isub(ipt(1.0), idiv(ipt(2.0 * M_hi), R_I)));
                I coeff_m = iscale(iadd(iadd(imul(wt2_iv, C_max), ipt(1.0)), isq(ipt(rho_abs_max))), 0.5);
                I dm_new = imul(imul(coeff_m, isq(ipt(phi_max))), I2);
                I coeff_nu = iscale(iadd(imul(A_max, imul(wt2_iv, C_max)), isq(ipt(rho_abs_max))), 2.0);
                I dnu_new = imul(imul(coeff_nu, isq(ipt(phi_max))), I1);
                if (pass == 2) {
                    if (!(ihi(dm_new) <= dm_boot && ihi(dnu_new) <= delta_hi)) return 0;
                    M_iv = iiv(ilo(m_R), ihi(iadd(m_R, dm_new)));
                } else {
                    dm_boot = ihi(dm_new) * 2.0 + 1e-12; delta_hi = ihi(dnu_new) * 2.0 + 1e-12;
                    M_hi = ihi(m_R) + dm_boot; M_iv = iiv(M_lo, M_hi);
                }
            }
        }
        {
            int nu_sub = 32, j;
            double u_grid[33];
            I one_m_d = isub(ipt(1.0), ipt(delta_hi));
            I exp_d;
            if (!ipos(one_m_d)) return 0;
            exp_d = iiv(1.0, ihi(iinv(one_m_d)));
            if (!(ilo(imul(ipt(kdec), ipt(R_star))) > 1.0)) return 0;
            if (!(ilo(imul(ipt(2.0), imul(ipt(kdec), ipt(R_star)))) > 3.0)) return 0;
            if (!(ilo(idiv(iscale(M_iv, 2.0), isq(ipt(R_star)))) >
                  ihi(imul(ipt(R_star), isq(ipt(phi_max)))))) return 0;

            u_grid[0] = 0.0;
            for (j = 1; j < nu_sub; j++) {
                u_grid[j] = ilo(idiv(ipt((double)j), imul(ipt((double)nu_sub), ipt(R_star))));
                if (u_grid[j] < u_grid[j - 1]) u_grid[j] = u_grid[j - 1];
            }
            u_grid[nu_sub] = ihi(iinv(ipt(R_star)));

            for (j = 0; j < nu_sub; j++) {
                I uI = iiv(u_grid[j], u_grid[j + 1]);
                I Ainv_u = isub(ipt(1.0), imul(iscale(M_iv, 2.0), uI));
                if (!ipos(Ainv_u)) return 0;
                I A_u = iinv(Ainv_u);
                I w2_iv = imul(isq(w0_iv), exp_d);
                I one_m_2w2 = isub(ipt(1.0), iscale(w2_iv, 2.0));
                I M2 = isq(M_iv), u2 = isq(uI);
                I rphi2_box = iiv(0.0, ihi(imul(ipt(R_star), isq(ipt(phi_max)))));
                int bar;
                for (bar = 0; bar < 2; bar++) {
                    I kI = ipt(bar == 0 ? khi_f : klo_f), bI = ipt(bar == 0 ? b_hi_f : b_lo_f), c1I = ipt(c1_f);
                    I rho_b = iadd(ineg(kI), iadd(imul(c1I, uI), imul(bI, u2)));
                    I t0 = isub(isub(ipt(1.0), w2_iv), isq(kI));
                    I t1 = iadd(imul(iscale(kI, 2.0), iadd(c1I, ipt(1.0))), imul(iscale(M_iv, 2.0), one_m_2w2));
                    I t2 = isub(isub(imul(iscale(kI, 2.0), bI), c1I), isq(c1I));
                    t2 = iadd(t2, imul(iscale(M_iv, 2.0), imul(kI, A_u)));
                    t2 = iadd(t2, imul(iscale(M2, 4.0), imul(A_u, isub(one_m_2w2, imul(A_u, w2_iv)))));
                    t2 = isub(t2, imul(uI, iscale(iadd(imul(c1I, bI), imul(M_iv, imul(c1I, A_u))), 2.0)));
                    t2 = isub(t2, imul(u2, iadd(isq(bI), imul(iscale(M_iv, 2.0), imul(bI, A_u)))));
                    I lhs = iadd(t0, iadd(imul(uI, t1), iadd(imul(u2, t2), imul(rphi2_box, imul(A_u, rho_b)))));
                    if (bar == 0 && !ipos(lhs)) return 0;
                    if (bar == 1 && !ineg_s(lhs)) return 0;
                }
            }
        }
        /* FIRST-EXIT MVT shooting at dw = +/- dw_rad, ruling out opposite earlier exit! */
        {
            double r_max_ext = R_star + 45.0;
            int side;
            for (side = 0; side < 2; side++) {
                I dws = ipt(side == 0 ? -dw_rad : dw_rad);
                I ddws = isub(dws, ipt(imid(dws)));
                Aff sh[6]; I ys[4], yb[4]; int exited = 0;
                if (!init_mvt_slots(r0, sigma_iv, wt_mid, s_ref, dws, 0, sh)) return 0;
                for (r_cur = r_start; r_cur < R_star - 1e-12; ) {
                    double h = step_size_at(r_cur);
                    if (r_cur + h > R_star) h = R_star - r_cur;
                    if (!j2_mvt_step_aff(ipt(r_cur), h, sigma_iv, wt_mid, s_ref, dws, 0, sh, yb, NULL)) return 0;
                    if (!ipos(yb[2])) return 0;
                    r_cur += h;
                }
                mvt_eval_v(sh, ds_iv, ddws, ys);
                if (!ipos(ys[2])) return 0;
                {
                    I rlo_R, rhi_R, rho_R = idiv(ys[3], ys[2]);
                    eval_funnel_barriers(klo_f, khi_f, c1_f, b_lo_f, b_hi_f, ipt(R_star), &rlo_R, &rhi_R);
                    if (side == 0) {
                        if (ilo(rho_R) > ihi(rhi_R)) exited = 1;
                        else if (!(ilo(rho_R) > ihi(rlo_R))) return 0;
                    } else {
                        if (ihi(rho_R) < ilo(rlo_R)) exited = 1;
                        else if (!(ihi(rho_R) < ilo(rhi_R))) return 0;
                    }
                }
                {
                    I ws_iv = iadd(ipt(wt_mid), iadd(imul(ipt(s_ref), ds_iv), dws));
                    I ws2_iv = isq(ws_iv);
                    I rho_prev = idiv(ys[3], ys[2]);
                    for (r_cur = R_star; !exited && r_cur < r_max_ext; ) {
                        double h = step_size_at(r_cur);
                        double r_next = r_cur + h;
                        I rlo_st, rhi_st, rlo_en, rhi_en, rho_st, rho_en;
                        if (!j2_mvt_step_aff(ipt(r_cur), h, sigma_iv, wt_mid, s_ref, dws, 0, sh, yb, NULL)) break;
                        if (!ipos(yb[2])) break;
                        rho_st = enclose_rho_step(ipt(r_cur), h, ws2_iv, rho_prev, yb[0], yb[1], yb[2], yb[3]);
                        eval_funnel_barriers(klo_f, khi_f, c1_f, b_lo_f, b_hi_f, iiv(r_cur, r_next), &rlo_st, &rhi_st);
                        if (side == 0) {
                            if (!(ilo(rho_st) > ihi(rlo_st))) break;
                        } else {
                            if (!(ihi(rho_st) < ilo(rhi_st))) break;
                        }
                        mvt_eval_v(sh, ds_iv, ddws, ys);
                        if (!ipos(ys[2])) break;
                        rho_en = idiv(ys[3], ys[2]);
                        eval_funnel_barriers(klo_f, khi_f, c1_f, b_lo_f, b_hi_f, ipt(r_next), &rlo_en, &rhi_en);
                        if (side == 0) {
                            if (ilo(rho_en) > ihi(rhi_en)) { exited = 1; break; }
                        } else {
                            if (ihi(rho_en) < ilo(rlo_en)) { exited = 1; break; }
                        }
                        rho_prev = rho_en;
                        r_cur = r_next;
                    }
                }
                if (!exited) return 0;
            }
        }
        mc->tc.M_adm = M_iv; mc->tc.w0 = w0_iv; mc->tc.kappa = kap_iv; mc->tc.c_inf = c_inf_iv;
        mc->tc.c1_f = c1_f; mc->tc.b_lo_f = b_lo_f; mc->tc.b_hi_f = b_hi_f;
        mc->tc.klo_f = klo_f; mc->tc.khi_f = khi_f; mc->tc.kdec = kdec; mc->tc.rho_abs_max = rho_abs_max;
        mc->tc.phi_max = phi_max; mc->tc.delta_tail = delta_hi; mc->tc.R_star = R_star;
    }

    /* Riccati tail gluing & M_tail > 0 */
    aff_to_box(&plk_aff, plk);
    {
        double K0[3], K1[3], K2[3];
        build_riccati_witness(imid(mc->tc.w0), imid(mc->tc.M_adm),
                              imid(lam_shift) * imid(mc->tc.c_inf), K0, K1, K2);
        I y1 = plk[0], m1 = ipt(plk_aff.mid[0]);
        if (iin0(y1) || iin0(m1)) return 0;
        I inv_m1_y1 = iinv(imul(m1, y1));
        I rat[4];
        int kk, jj;
        for (kk = 1; kk <= 3; kk++) {
            I mk = ipt(plk_aff.mid[kk]), num = ipt(0.0);
            for (jj = 0; jj < 5; jj++) {
                I coeff = isub(imul(m1, ipt(plk_aff.Q[kk][jj])), imul(mk, ipt(plk_aff.Q[0][jj])));
                num = iadd(num, imul(coeff, plk_aff.z[jj]));
            }
            rat[kk] = iadd(idiv(mk, m1), imul(num, inv_m1_y1));
        }
        I R11 = ineg(rat[3]), R22 = rat[2];
        I uR = iinv(ipt(R_star)), uR2 = isq(uR);
        I ka = iadd(ipt(K0[0]), iadd(imul(ipt(K1[0]), uR), imul(ipt(K2[0]), uR2)));
        I kb = iadd(ipt(K0[1]), iadd(imul(ipt(K1[1]), uR), imul(ipt(K2[1]), uR2)));
        I kd = iadd(ipt(K0[2]), iadd(imul(ipt(K1[2]), uR), imul(ipt(K2[2]), uR2)));
        I rka = iadd(R11, ka), rkd = iadd(R22, kd), tr_rk = iadd(rka, rkd);
        I Lm = iadd(ipt(plk_aff.mid[4]),
                    iadd(ineg(imul(kd, ipt(plk_aff.mid[3]))),
                         iadd(ineg(iscale(imul(kb, ipt(plk_aff.mid[1])), 2.0)),
                              imul(ka, ipt(plk_aff.mid[2])))));
        I num_det = ipt(0.0);
        for (jj = 0; jj < 5; jj++) {
            I Lq = iadd(ipt(plk_aff.Q[4][jj]),
                        iadd(ineg(imul(kd, ipt(plk_aff.Q[3][jj]))),
                             iadd(ineg(iscale(imul(kb, ipt(plk_aff.Q[1][jj])), 2.0)),
                                  imul(ka, ipt(plk_aff.Q[2][jj])))));
            I coeff = isub(imul(m1, Lq), imul(Lm, ipt(plk_aff.Q[0][jj])));
            num_det = iadd(num_det, imul(coeff, plk_aff.z[jj]));
        }
        I det_rk = iadd(iadd(idiv(Lm, m1), imul(num_det, inv_m1_y1)), isub(imul(ka, kd), isq(kb)));
        if (!ipos(rka) || !ipos(det_rk) || !ipos(tr_rk)) return 0;
        {
            I disc_raw = isub(isq(tr_rk), iscale(det_rk, 4.0));
            I disc = iiv(dmax(0.0, ilo(disc_raw)), dmax(0.0, ihi(disc_raw)));
            I lmin_rk = idiv(iscale(det_rk, 2.0), iadd(tr_rk, isqrt(disc)));
            if (!ipos(lmin_rk)) return 0;
            mc->rk_eig_lo = ilo(lmin_rk);
        }
        if (!certify_riccati_tail(&mc->tc, K0, K1, K2, lam_shift, &mc->mtail_eig_lo)) return 0;
    }

    if (prev_sign == 0 || n_zeros != expected_modes) return 0;
    mc->passed = 1;
    mc->n_modes = n_zeros;
    mc->r_zero = r_zero;
    return !g_bad;
}

typedef struct {
    I s_iv;
    double s_mid, w_mid, s_ref, dw_rad;
    TailCert tc;
} SliceRec;

static int affine_bracket_subset_at(const SliceRec *inner, const SliceRec *outer, I s_pt) {
    I ci = iadd(ipt(inner->w_mid), imul(ipt(inner->s_ref), isub(s_pt, ipt(inner->s_mid))));
    I co = iadd(ipt(outer->w_mid), imul(ipt(outer->s_ref), isub(s_pt, ipt(outer->s_mid))));
    I in_lo = isub(ci, ipt(inner->dw_rad)), in_hi = iadd(ci, ipt(inner->dw_rad));
    I ou_lo = isub(co, ipt(outer->dw_rad)), ou_hi = iadd(co, ipt(outer->dw_rad));
    return (ilo(in_lo) >= ihi(ou_lo)) && (ihi(in_hi) <= ilo(ou_hi));
}

/* ==================== Main Driver ==================== */

int main(void) {
    int all_ok = 1;
    set_round_up();
    if ((get_mxcsr() & 0xE040u) != 0x4000u) {
        fprintf(stderr, "FATAL: MXCSR RC=+inf / FTZ=0 / DAZ=0 verification failed (0x%x)\n", get_mxcsr());
        return 2;
    }

    printf("=== MINI-BOSON STAR RADIAL STABILITY ACROSS THE KAUP MASS ===\n");
    printf("Arithmetic: binary64 MXCSR RC=+inf (FTZ=0, DAZ=0), zero-libm, zero-FMA, zero-hwsqrt, zero-x87\n\n");

    TailCert tc_tab1[7];
    int ok_tab1[7];
    memset(tc_tab1, 0, sizeof(tc_tab1));
    memset(ok_tab1, 0, sizeof(ok_tab1));

    /* ============================================================================
     * [1] Certified Backgrounds, Exterior Funnels, and Radial Mode Counts (0 vs 1)
     *     at 7 central amplitudes straddling sigma_c ~ 0.27105845!
     * ============================================================================ */
    printf("[1] CERTIFIED BACKGROUNDS & EXACT RADIAL MODE COUNTS (7 AMPLITUDES)\n");
    {
        typedef struct {
            int64_t num, den;
            double wt_mid;
            double R_star;
            int expected_modes;
        } Case;
        static const Case cases[7] = {
            { 200, 1000, 1.1639281192109143, 22.0, 0 },
            { 250, 1000, 1.2182534552221473, 20.0, 0 },
            { 270, 1000, 1.2418897191137090, 20.0, 0 },
            { 271, 1000, 1.2431021566567360, 20.0, 0 },
            { 272, 1000, 1.2443175747211672, 20.0, 1 },
            { 300, 1000, 1.2795964018069581, 18.0, 1 },
            { 350, 1000, 1.3490886627419796, 16.0, 1 }
        };
        int c;
        for (c = 0; c < 7; c++) {
            I s0 = irat(cases[c].num, cases[c].den);
            double eps_w = 2e-11;
            double wt_lo = ilo(isub(ipt(cases[c].wt_mid), ipt(eps_w)));
            double wt_hi = ihi(iadd(ipt(cases[c].wt_mid), ipt(eps_w)));
            ModeCert mc;
            int ok = certify_star_modes(s0, wt_lo, wt_hi, cases[c].R_star,
                                        cases[c].expected_modes, 0, 1.0, &mc);
            ok_tab1[c] = ok;
            if (ok) tc_tab1[c] = mc.tc;
            printf("  sigma0=%0.3f (R*=%.0f): ", (double)cases[c].num / (double)cases[c].den,
                   cases[c].R_star);
            if (!ok) {
                printf("FAIL!\n");
                all_ok = 0;
            } else {
                printf("PASS | modes=%d | M=", mc.n_modes);
                print_iv_dir(9, 0, 0, mc.tc.M_adm);
                printf(" | w0=");
                print_iv_dir(8, 0, 0, mc.tc.w0);
                if (mc.n_modes == 1) {
                    printf(" | r_z=");
                    print_iv_dir(5, 0, 0, mc.r_zero);
                } else {
                    printf(" | r_z=none");
                }
                printf(" | eig(R+K)>=");
                print_dec_dir(mc.rk_eig_lo, 4, 0, 0, 0);
                printf(" eig(Mtail)>=");
                print_dec_dir(mc.mtail_eig_lo, 5, 0, 0, 0);
                printf("\n");
                printf("    hex: wt=");
                print_iv_hex(iiv(wt_lo, wt_hi));
                printf(" | M=");
                print_iv_hex(mc.tc.M_adm);
                printf(" | w0=");
                print_iv_hex(mc.tc.w0);
                if (mc.n_modes == 1) {
                    printf(" | r_z=");
                    print_iv_hex(mc.r_zero);
                }
                printf(" | eig(R+K)>=%a eig(Mtail)>=%a\n", mc.rk_eig_lo, mc.mtail_eig_lo);
                printf("    source_funnel: k_dec>=");
                print_dec_dir(mc.tc.kdec, 6, 0, 0, 0);
                printf(" rho_abs<=");
                print_dec_dir(mc.tc.rho_abs_max, 6, 0, 0, 1);
                printf(" | hex: k_dec>=%a rho_abs<=%a\n", mc.tc.kdec, mc.tc.rho_abs_max);
            }
        }
    }

    /* ============================================================================
     * [2] Certified Kaup Turning Point sigma_c as a Simple Zero of dM/dsigma_0
     *     with d^2 M / dsigma_0^2 < 0 on [0.271038, 0.271078]!
     * ============================================================================ */
    printf("\n[2] CERTIFIED KAUP TURNING POINT sigma_c (SIMPLE ZERO OF dM/dsigma_0, M'' < 0)\n");
    {
        I sL = irat(271038, 1000000);
        I sR = irat(271078, 1000000);
        double wtL = 1.243148288009041, wtR = 1.243196851977403;
        double wtL_lo = ilo(isub(ipt(wtL), ipt(1e-11))), wtL_hi = ihi(iadd(ipt(wtL), ipt(1e-11)));
        double wtR_lo = ilo(isub(ipt(wtR), ipt(1e-11))), wtR_hi = ihi(iadd(ipt(wtR), ipt(1e-11)));
        double s_ref = to_dyadic24(1.2140992);
        I Mp_L = ipt(0.0), Mpp_L = ipt(0.0), M_L = ipt(0.0), w0p_L = ipt(0.0);
        I Mp_R = ipt(0.0), Mpp_R = ipt(0.0), M_R = ipt(0.0), w0p_R = ipt(0.0);
        TailCert tc22_L, tc22_R, tc19_pt_L, tc19_pt_R;
        SliceRec rec19[80], rec18[40];
        int nd_L = 0, nd_R = 0;
        int sub_ok = 1, iso_ok = 1;
        int okL, okR;
        memset(&tc22_L, 0, sizeof(tc22_L));
        memset(&tc22_R, 0, sizeof(tc22_R));
        memset(&tc19_pt_L, 0, sizeof(tc19_pt_L));
        memset(&tc19_pt_R, 0, sizeof(tc19_pt_R));
        memset(rec19, 0, sizeof(rec19));
        memset(rec18, 0, sizeof(rec18));
        okL = certify_mass_derivs(sL, wtL_lo, wtL_hi, s_ref, 22.0,
                                  &Mp_L, &Mpp_L, &M_L, &w0p_L, &nd_L, &tc22_L);
        okR = certify_mass_derivs(sR, wtR_lo, wtR_hi, s_ref, 22.0,
                                  &Mp_R, &Mpp_R, &M_R, &w0p_R, &nd_R, &tc22_R);
        if (!okL) {
            printf("  sigma_L=0.271038 (R*=22): FAIL\n");
        } else {
            printf("  sigma_L=0.271038 (R*=22): %s | M'=", ipos(Mp_L) ? "PASS (>0)" : "FAIL");
            print_iv_dir(6, 1, 1, Mp_L);
            printf(" | M''=");
            print_iv_dir(4, 0, 1, Mpp_L);
            printf(" | w0'=");
            print_iv_dir(4, 0, 1, w0p_L);
            printf("\n");
            printf("    hex: wt="); print_iv_hex(iiv(wtL_lo, wtL_hi));
            printf(" | M'="); print_iv_hex(Mp_L);
            printf(" | M''="); print_iv_hex(Mpp_L);
            printf(" | w0'="); print_iv_hex(w0p_L);
            printf("\n");
        }

        if (!okR) {
            printf("  sigma_R=0.271078 (R*=22): FAIL\n");
        } else {
            printf("  sigma_R=0.271078 (R*=22): %s | M'=", ineg_s(Mp_R) ? "PASS (<0)" : "FAIL");
            print_iv_dir(6, 1, 1, Mp_R);
            printf(" | M''=");
            print_iv_dir(4, 0, 1, Mpp_R);
            printf(" | w0'=");
            print_iv_dir(4, 0, 1, w0p_R);
            printf("\n");
            printf("    hex: wt="); print_iv_hex(iiv(wtR_lo, wtR_hi));
            printf(" | M'="); print_iv_hex(Mp_R);
            printf(" | M''="); print_iv_hex(Mpp_R);
            printf(" | w0'="); print_iv_hex(w0p_R);
            printf("\n");
        }

        if (!(okL && ipos(Mp_L) && ineg_s(w0p_L) && nd_L &&
              okR && ineg_s(Mp_R) && ineg_s(w0p_R) && nd_R)) all_ok = 0;

        /* Certify M''(sigma) < 0, w0'(sigma) < 0, and phi_w non-decay across the ENTIRE
         * interval [0.271038, 0.271078] via 80 contiguous MVT subintervals of width 5e-7 at R*=19! */
        {
            int nsub = 80, j;
            I Mpp_hull = ipt(0.0);
            I w0p_hull = ipt(0.0);
            I M_hull = ipt(0.0);
            I w0_hull = ipt(0.0);
            I kap_hull = ipt(0.0);
            double kdec_min = 0.0, k15_min = 0.0, klo_max = 0.0;
            int all_nd = 1;
            double wpp_est = 2.9804;
            double span = 4.0e-5;
            double s1_L;
            set_round_near();
            s1_L = (wtR - wtL) / span - 0.5 * wpp_est * span;
            set_round_up();
            for (j = 0; j < nsub; j++) {
                I sa = irat(2710380 + 5 * j, 10000000);
                I sb = irat(2710380 + 5 * (j + 1), 10000000);
                I siv = ihull(sa, sb);
                double ds_mid, w_mid, s_ref_j;
                set_round_near();
                ds_mid = ((double)j + 0.5) * 5.0e-7;
                w_mid = wtL + s1_L * ds_mid + 0.5 * wpp_est * ds_mid * ds_mid;
                s_ref_j = s1_L + wpp_est * ds_mid;
                set_round_up();
                s_ref_j = to_dyadic24(s_ref_j);
                I Mp_j, Mpp_j, M_j, w0p_j;
                TailCert tc_j;
                int nd_j = 0;
                if (!certify_mass_derivs_mvt(siv, w_mid, s_ref_j, 2.0e-8, 19.0,
                                             &Mp_j, &Mpp_j, &M_j, &w0p_j, &nd_j, &tc_j)) {
                    sub_ok = 0; break;
                }
                double k15_j = ilo(imul(ipt(1.5), ipt(tc_j.kdec)));
                if (!ineg_s(Mpp_j) || !ineg_s(w0p_j) || !nd_j ||
                    !(k15_j > ihi(tc_j.kappa) && k15_j > tc_j.klo_f)) { sub_ok = 0; all_nd = 0; break; }
                rec19[j].s_iv = siv; rec19[j].s_mid = imid(siv);
                rec19[j].w_mid = w_mid; rec19[j].s_ref = s_ref_j; rec19[j].dw_rad = 2.0e-8;
                rec19[j].tc = tc_j;
                Mpp_hull = (j == 0) ? Mpp_j : ihull(Mpp_hull, Mpp_j);
                w0p_hull = (j == 0) ? w0p_j : ihull(w0p_hull, w0p_j);
                M_hull   = (j == 0) ? M_j   : ihull(M_hull, M_j);
                w0_hull  = (j == 0) ? tc_j.w0 : ihull(w0_hull, tc_j.w0);
                kap_hull = (j == 0) ? tc_j.kappa : ihull(kap_hull, tc_j.kappa);
                kdec_min = (j == 0 || tc_j.kdec < kdec_min) ? tc_j.kdec : kdec_min;
                k15_min  = (j == 0 || k15_j < k15_min) ? k15_j : k15_min;
                klo_max  = (j == 0 || tc_j.klo_f > klo_max) ? tc_j.klo_f : klo_max;
            }
            printf("  80-subinterval MVT cover of [0.271038, 0.271078]: %s\n", sub_ok ? "PASS" : "FAIL");
            if (sub_ok) {
                printf("    Certified M''(sigma) on [0.271038, 0.271078] subset ");
                print_iv_dir(4, 0, 1, Mpp_hull);
                printf(" < 0 | hex="); print_iv_hex(Mpp_hull); printf("\n");
                printf("    Certified w0'(sigma) on [0.271038, 0.271078] subset ");
                print_iv_dir(4, 0, 1, w0p_hull);
                printf(" < 0 | hex="); print_iv_hex(w0p_hull); printf("\n");
                printf("    Certified exterior funnel on [0.271038, 0.271078]: w0 in ");
                print_iv_dir(8, 0, 0, w0_hull);
                printf(" | kappa in ");
                print_iv_dir(8, 0, 0, kap_hull);
                printf(" | k_dec >= "); print_dec_dir(kdec_min, 6, 0, 0, 0);
                printf(" | 1.5*k_dec >= "); print_dec_dir(k15_min, 6, 0, 0, 0);
                printf(" > kappa_lo <= "); print_dec_dir(klo_max, 6, 0, 0, 1);
                printf(": PASS\n");
                printf("      hex: w0="); print_iv_hex(w0_hull);
                printf(" | kappa="); print_iv_hex(kap_hull);
                printf(" | k_dec>=%a 1.5*k_dec>=%a kappa_lo<=%a\n", kdec_min, k15_min, klo_max);
                printf("    Certified phi_w non-decay on all 80 subintervals: %s\n",
                       all_nd ? "PASS (0 in spec(L(sigma)) <=> sigma = sigma_c)" : "FAIL");
                if (okL && okR && ipos(Mp_L) && ineg_s(Mp_R)) {
                    /* Concave maximum bound: M(s_L) <= M(s_c) <= M(s_L) + M'(s_L)^2 / (2 * inf(-M'')) */
                    I M_all = ihull(M_hull, ihull(M_L, M_R));
                    I c_conc = ineg(Mpp_hull); /* strictly positive lower bound on -M'' */
                    I M_upper_L = iadd(M_L, idiv(isq(Mp_L), iscale(c_conc, 2.0)));
                    I M_upper_R = iadd(M_R, idiv(isq(Mp_R), iscale(c_conc, 2.0)));
                    double mmax_lo = dmax(ilo(M_all), dmax(ilo(M_L), ilo(M_R)));
                    double mmax_hi = dmin(ihi(M_all), dmin(ihi(M_upper_L), ihi(M_upper_R)));
                    I M_max_iv = iiv(mmax_lo, mmax_hi);
                    printf("    => UNIQUE simple zero sigma_c in [0.271038, 0.271078]\n");
                    printf("    => Certified Kaup mass M_max = M(sigma_c) in ");
                    print_iv_dir(9, 0, 0, M_max_iv);
                    printf(" | hex="); print_iv_hex(M_max_iv); printf("\n");
                    printf("    => Transverse slope d(Om_0^2)/dsigma(sigma_c) = -M''*w0'/(H_inf*w0*||v0||_W^2) < 0\n");
                } else {
                    printf("    => SKIPPED Kaup mass concave bound (endpoint derivative check failed)\n");
                    all_ok = 0;
                }
            } else {
                all_ok = 0;
            }
        }

        /* Section [2b]: Certified exact rational +/- 1/500 shifted spectral isolation across [0.271038, 0.271078]!
         * Covers [0.271038, 0.271078] in 40 contiguous MVT subintervals of width 1e-6 at R*=18,
         * certifying N_{< -1/500}(sigma) = 0 AND N_{< +1/500}(sigma) = 1 AND strict gluing/tail positivity
         * excluding BOTH endpoints +/- 1/500 from spec(L(sigma))! */
        printf("\n[2b] CERTIFIED SPECTRAL ISOLATION ON KAUP WINDOW [0.271038, 0.271078] (EXACT +/- 1/500)\n");
        {
            int niso = 40, j;
            double min_rk_m = 1e100, min_mt_m = 1e100;
            double min_rk_p = 1e100, min_mt_p = 1e100;
            I lam_m = irat(-1, 500), lam_p = irat(1, 500);
            I rz_p_hull = ipt(0.0);
            double span = 4.0e-5;
            double wpp_est = 2.9804;
            double s1_L;
            set_round_near();
            s1_L = (wtR - wtL) / span - 0.5 * wpp_est * span;
            set_round_up();
            for (j = 0; j < niso; j++) {
                I sa = irat(271038 + j, 1000000);
                I sb = irat(271038 + (j + 1), 1000000);
                I siv = ihull(sa, sb);
                double ds_mid, w_mid, s_ref_j;
                set_round_near();
                ds_mid = ((double)j + 0.5) * 1.0e-6;
                w_mid = wtL + s1_L * ds_mid + 0.5 * wpp_est * ds_mid * ds_mid;
                s_ref_j = s1_L + wpp_est * ds_mid;
                set_round_up();
                s_ref_j = to_dyadic24(s_ref_j);
                ModeCert mc_m, mc_p;
                if (!certify_star_modes_mvt_sh(siv, w_mid, s_ref_j, 1.0e-9, 18.0, 0, lam_m, &mc_m) ||
                    !certify_star_modes_mvt_sh(siv, w_mid, s_ref_j, 1.0e-9, 18.0, 1, lam_p, &mc_p)) {
                    iso_ok = 0; break;
                }
                rec18[j].s_iv = siv; rec18[j].s_mid = imid(siv);
                rec18[j].w_mid = w_mid; rec18[j].s_ref = s_ref_j; rec18[j].dw_rad = 1.0e-9;
                rec18[j].tc = mc_m.tc;
                if (mc_m.rk_eig_lo < min_rk_m) min_rk_m = mc_m.rk_eig_lo;
                if (mc_m.mtail_eig_lo < min_mt_m) min_mt_m = mc_m.mtail_eig_lo;
                if (mc_p.rk_eig_lo < min_rk_p) min_rk_p = mc_p.rk_eig_lo;
                if (mc_p.mtail_eig_lo < min_mt_p) min_mt_p = mc_p.mtail_eig_lo;
                rz_p_hull = (j == 0) ? mc_p.r_zero : ihull(rz_p_hull, mc_p.r_zero);
            }
            printf("  40-subinterval MVT cover of [0.271038, 0.271078] (R*=18, Lambda=+/-1/500): %s\n",
                   iso_ok ? "PASS" : "FAIL");
            if (iso_ok) {
                printf("    Lambda = -1/500: N_{<-1/500}(sigma) = 0 | min eig(R+K)>=");
                print_dec_dir(min_rk_m, 4, 0, 0, 0);
                printf(" min eig(Mtail)>=");
                print_dec_dir(min_mt_m, 5, 0, 0, 0);
                printf(" | hex: eig(R+K)>=%a eig(Mtail)>=%a\n", min_rk_m, min_mt_m);
                printf("    Lambda = +1/500: N_{<+1/500}(sigma) = 1 | min eig(R+K)>=");
                print_dec_dir(min_rk_p, 4, 0, 0, 0);
                printf(" min eig(Mtail)>=");
                print_dec_dir(min_mt_p, 5, 0, 0, 0);
                printf(" | r_z in ");
                print_iv_dir(5, 0, 0, rz_p_hull);
                printf(" | hex: eig(R+K)>=%a eig(Mtail)>=%a r_z=", min_rk_p, min_mt_p);
                print_iv_hex(rz_p_hull); printf("\n");
                printf("    => Strict gluing & tail positivity exclude +/-1/500 from spec(L(sigma)): Om_0^2 in (-1/500, +1/500), Om_1^2 > +1/500\n");
            } else {
                all_ok = 0;
            }
        }

        /* Section [2c]: Certified branch identity & overlapping bracket continuation across R*=18, 19, 22! */
        printf("\n[2c] CERTIFIED BRANCH IDENTITY & OVERLAPPING BRACKET CONTINUATION (R*=18, 19, 22)\n");
        {
            int ok_18_19 = (sub_ok && iso_ok), ok_glue = (sub_ok && iso_ok), ok_22_19 = (okL && okR && sub_ok), j;
            /* 1. For every j=0..79 (R*=19) and parent k=j/2 (R*=18): W_18(s) subset W_19(s) on I_j
             *    AND F_19 is strict egress on [19, inf) for tail bounds of R*=18! */
            if (ok_18_19) {
                for (j = 0; j < 80; j++) {
                    int k = j / 2;
                    I sa = irat(2710380 + 5 * j, 10000000);
                    I sb = irat(2710380 + 5 * (j + 1), 10000000);
                    if (!affine_bracket_subset_at(&rec18[k], &rec19[j], sa) ||
                        !affine_bracket_subset_at(&rec18[k], &rec19[j], sb) ||
                        !verify_funnel_egress_with_tail(&rec19[j].tc, &rec18[k].tc, 19.0)) {
                        ok_18_19 = 0; break;
                    }
                }
            }
            /* 2. Across all 79 internal boundaries sigma_{j+1}: W_18(sigma_{j+1}) sits inside BOTH
             *    W_{19,j}(sigma_{j+1}) AND W_{19,j+1}(sigma_{j+1}) with funnel egress into BOTH! */
            if (ok_glue) {
                for (j = 0; j < 79; j++) {
                    int k = j / 2;
                    I s_bdry = irat(2710380 + 5 * (j + 1), 10000000);
                    if (!affine_bracket_subset_at(&rec18[k], &rec19[j], s_bdry) ||
                        !affine_bracket_subset_at(&rec18[k], &rec19[j + 1], s_bdry) ||
                        !verify_funnel_egress_with_tail(&rec19[j].tc, &rec18[k].tc, 19.0) ||
                        !verify_funnel_egress_with_tail(&rec19[j + 1].tc, &rec18[k].tc, 19.0)) {
                        ok_glue = 0; break;
                    }
                }
            }
            /* 3. Endpoint R*=22 brackets at sigma_L, sigma_R: certify common R*=19 point funnel on
             *    the same narrow [wt_lo, wt_hi] bracket and prove egress into BOTH F_22 and F_{19}! */
            if (ok_22_19) {
                SliceRec rec22_L, rec22_R;
                I bg_tmp[NBG];
                rec22_L.s_iv = sL; rec22_L.s_mid = imid(sL); rec22_L.w_mid = wtL;
                rec22_L.s_ref = 0.0; rec22_L.dw_rad = 1e-11; rec22_L.tc = tc22_L;
                rec22_R.s_iv = sR; rec22_R.s_mid = imid(sR); rec22_R.w_mid = wtR;
                rec22_R.s_ref = 0.0; rec22_R.dw_rad = 1e-11; rec22_R.tc = tc22_R;
                if (!affine_bracket_subset_at(&rec22_L, &rec19[0], sL) ||
                    !affine_bracket_subset_at(&rec22_R, &rec19[79], sR) ||
                    !certify_background_and_tail(sL, wtL_lo, wtL_hi, 19.0, &tc19_pt_L, bg_tmp) ||
                    !certify_background_and_tail(sR, wtR_lo, wtR_hi, 19.0, &tc19_pt_R, bg_tmp) ||
                    !verify_funnel_egress_with_tail(&tc22_L, &tc19_pt_L, 22.0) ||
                    !verify_funnel_egress_with_tail(&tc22_R, &tc19_pt_R, 22.0) ||
                    !verify_funnel_egress_with_tail(&rec19[0].tc, &tc19_pt_L, 19.0) ||
                    !verify_funnel_egress_with_tail(&rec19[79].tc, &tc19_pt_R, 19.0)) {
                    ok_22_19 = 0;
                }
            }
            printf("  R*=18 (40 slices) subset R*=19 (80 slices) + funnel egress: %s\n", ok_18_19 ? "PASS" : "FAIL");
            printf("  79 internal boundaries glued via W_18 subset W_{19,j} cap W_{19,j+1}: %s\n", ok_glue ? "PASS" : "FAIL");
            printf("  R*=22 (sigma_L, sigma_R) == R*=19 via common R*=19 bridge + egress: %s\n", ok_22_19 ? "PASS" : "FAIL");
            if (ok_22_19) {
                printf("    sigma_L=0.271038 (R*=19) source_funnel: k_dec>=");
                print_dec_dir(tc19_pt_L.kdec, 6, 0, 0, 0);
                printf(" rho_abs<=");
                print_dec_dir(tc19_pt_L.rho_abs_max, 6, 0, 0, 1);
                printf(" | hex: k_dec>=%a rho_abs<=%a\n", tc19_pt_L.kdec, tc19_pt_L.rho_abs_max);
                printf("    sigma_R=0.271078 (R*=19) source_funnel: k_dec>=");
                print_dec_dir(tc19_pt_R.kdec, 6, 0, 0, 0);
                printf(" rho_abs<=");
                print_dec_dir(tc19_pt_R.rho_abs_max, 6, 0, 0, 1);
                printf(" | hex: k_dec>=%a rho_abs<=%a\n", tc19_pt_R.kdec, tc19_pt_R.rho_abs_max);
            }
            if (!(ok_18_19 && ok_glue && ok_22_19)) all_ok = 0;

            /* Machine-checked export of unscaled source-funnel bounds for the 9 Kaup-to-rescaled bridges
             * (consumed and cross-checked by code/mbs_branch_cert.c and code/run_cert.sh). */
            {
                typedef struct {
                    const char *label;
                    double R_star;
                    double kdec_exp;
                    double rho_abs_exp;
                    double kap_lo_exp;
                    double kap_hi_exp;
                    int ok_src;
                    TailCert tc;
                } BridgeExport;
                BridgeExport be[9] = {
                    { "0.271038", 19.0, 0x1.08ep-1, 0x1.178p-1, 0x1.0b2bp-1,  0x1.0b2c8p-1, ok_22_19,  tc19_pt_L  },
                    { "0.271078", 19.0, 0x1.08ep-1, 0x1.178p-1, 0x1.0b2e8p-1, 0x1.0b3p-1,   ok_22_19,  tc19_pt_R  },
                    { "0.200000", 22.0, 0x1.d9cp-2, 0x1.ea8p-2, 0x1.de4dp-2,  0x1.de51p-2,  ok_tab1[0], tc_tab1[0] },
                    { "0.250000", 20.0, 0x1.018p-1, 0x1.0e2p-1, 0x1.03bcp-1,  0x1.03bd8p-1, ok_tab1[1], tc_tab1[1] },
                    { "0.270000", 20.0, 0x1.08cp-1, 0x1.166p-1, 0x1.0ad1p-1,  0x1.0ad28p-1, ok_tab1[2], tc_tab1[2] },
                    { "0.271000", 20.0, 0x1.092p-1, 0x1.16ep-1, 0x1.0b278p-1, 0x1.0b298p-1, ok_tab1[3], tc_tab1[3] },
                    { "0.272000", 20.0, 0x1.096p-1, 0x1.174p-1, 0x1.0b7ep-1,  0x1.0b8p-1,   ok_tab1[4], tc_tab1[4] },
                    { "0.300000", 18.0, 0x1.122p-1, 0x1.234p-1, 0x1.14678p-1, 0x1.14698p-1, ok_tab1[5], tc_tab1[5] },
                    { "0.350000", 16.0, 0x1.1fap-1, 0x1.35ap-1, 0x1.2201p-1,  0x1.2203p-1,  ok_tab1[6], tc_tab1[6] }
                };
                int b_idx, ok_exp = 1;
                for (b_idx = 0; b_idx < 9; b_idx++) {
                    int b_ok = be[b_idx].ok_src &&
                               (be[b_idx].tc.kdec >= be[b_idx].kdec_exp) &&
                               (be[b_idx].tc.rho_abs_max <= be[b_idx].rho_abs_exp) &&
                               isubset(be[b_idx].tc.kappa, iiv(be[b_idx].kap_lo_exp, be[b_idx].kap_hi_exp));
                    if (!b_ok) ok_exp = 0;
                    printf("  [BRIDGE-EXPORT] sigma0=%s R*=%.0f kdec>=%a rho_abs<=%a kap=[%a,%a]: %s\n",
                           be[b_idx].label, be[b_idx].R_star,
                           be[b_idx].kdec_exp, be[b_idx].rho_abs_exp,
                           be[b_idx].kap_lo_exp, be[b_idx].kap_hi_exp,
                           b_ok ? "PASS" : "FAIL");
                }
                if (!ok_exp) all_ok = 0;
            }
        }
    }

    /* ============================================================================
     * [3] Sabotage Tests (ALL 7 MUST BE REJECTED!)
     * ============================================================================ */
    printf("\n[3] SABOTAGE TESTS (ALL MUST REJECT)\n");
    {
        ModeCert mc;
        I Mp_s, Mpp_s, M_s, w0p_s;
        int nd_s = 0;
        int r1a = certify_star_modes(irat(300, 1000), 1.2795964018069581 - 2e-11,
                                     1.2795964018069581 + 2e-11, 18.0, 0, 0, 1.0, &mc);
        int r1b = certify_star_modes(irat(250, 1000), 1.2182534552221473 - 2e-11,
                                     1.2182534552221473 + 2e-11, 20.0, 1, 0, 1.0, &mc);
        int r2  = certify_star_modes(irat(250, 1000), 1.2182534552221473 - 2e-11,
                                     1.2182534552221473 + 2e-11, 20.0, 0, 1, 1.0, &mc);
        int r3  = certify_star_modes(irat(250, 1000), 1.2182534552221473 + 1e-3,
                                     1.2182534552221473 + 1.001e-3, 20.0, 0, 0, 1.0, &mc);
        int r4  = certify_star_modes(irat(250, 1000), 1.2182534552221473 - 2e-11,
                                     1.2182534552221473 + 2e-11, 20.0, 0, 0, 1.05, &mc);
        int r5_ok = certify_mass_derivs(irat(272, 1000), 1.2443175747211672 - 1e-11,
                                        1.2443175747211672 + 1e-11, to_dyadic24(1.2169), 22.0,
                                        &Mp_s, &Mpp_s, &M_s, &w0p_s, &nd_s, NULL);
        int r5  = (r5_ok && ipos(Mp_s)); /* claim M'(0.272) > 0 (shifted sigma_c bracket!) */
        int r6  = certify_star_modes_mvt_sh(ihull(irat(271038, 1000000), irat(271039, 1000000)),
                                            1.2431488951, to_dyadic24(1.2140992), 1.0e-9,
                                            18.0, 0, irat(1, 500), &mc); /* claim N_{<+1/500} = 0 */

        printf("  Sabotage 1a (claim 0 modes at sigma0=0.30):    %s\n", !r1a ? "REJECTED (OK)" : "UNEXPECTED PASS!");
        printf("  Sabotage 1b (claim 1 mode  at sigma0=0.25):    %s\n", !r1b ? "REJECTED (OK)" : "UNEXPECTED PASS!");
        printf("  Sabotage 2  (drop K1, K2 in Riccati tail):     %s\n", !r2  ? "REJECTED (OK)" : "UNEXPECTED PASS!");
        printf("  Sabotage 3  (shift w_tilde by +1e-3):          %s\n", !r3  ? "REJECTED (OK)" : "UNEXPECTED PASS!");
        printf("  Sabotage 4  (break self-adjoint V12 by 1.05):  %s\n", !r4  ? "REJECTED (OK)" : "UNEXPECTED PASS!");
        printf("  Sabotage 5  (shifted sigma_c, claim M'(0.272)>0): %s\n", !r5 ? "REJECTED (OK)" : "UNEXPECTED PASS!");
        printf("  Sabotage 6  (claim N_{<+1/500}=0 on Kaup win): %s\n", !r6  ? "REJECTED (OK)" : "UNEXPECTED PASS!");
        if (r1a || r1b || r2 || r3 || r4 || r5 || r6) all_ok = 0;
    }

    set_round_near();
    if (all_ok) {
        printf("\nALL CHECKS PASSED\n");
        return 0;
    } else {
        printf("\nCERTIFICATION FAILED\n");
        return 1;
    }
}

