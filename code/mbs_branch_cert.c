/* mbs_branch_cert.c
 *
 * Standalone zero-libm, zero-FMA, zero-hwsqrt, zero-x87 directed-rounding C99
 * interval certifier for the GLOBAL continuous radial stability branch of 4D
 * Einstein-Klein-Gordon mini-boson stars using the exact conformal symplectic
 * small-amplitude desingularization in x = sqrt(eps) * r (eps = sigma_0 >= 0):
 *
 *   [A] Sub-Kaup Continuous Cover:   eps in [0, 0.271038]       -> 0 unstable modes
 *       (covers EVERY real sigma_0 in (0, 0.271038], all the way to sigma_0 -> 0+!)
 *   [B] Super-Kaup Continuous Cover: eps in [0.271078, 0.400]   -> 1 unstable mode
 *       (covers EVERY real sigma_0 in [0.271078, 0.400]!)
 *   [C] 4 Rescaled Sabotage Tests (including the Newtonian eps = 0 limit!).
 *
 * Together with mbs_kaup_cert.c (which certifies the unique simple turning point
 * sigma_c in [0.271038, 0.271078], M'' < 0, w0' < 0, phi_w non-decay, and spectral
 * isolation N_{<-0.002} = 0, N_{<+0.002} = 1 across [0.271038, 0.271078]), this
 * closes the entire ground-state branch sigma_0 in (0, 0.400] with ZERO gap.
 *
 * Arithmetic: IEEE-754 binary64 with x86_64 MXCSR directed rounding (RC = +inf).
 * Intervals stored as [-n, h]. Zero libm, zero FMA, zero hwsqrt, zero x87.
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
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
static int isubset_strict(I a, I b) { return (-a.n > -b.n) && (a.h < b.h); }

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

static __attribute__((noinline)) void print_dec_dir(double x, int prec, int round_up) {
    uint64_t u = 0, mant, M;
    int neg, ebits, e, mag_up, k, lost = 0, all_zero = 1, i, nd = 0;
    char digs[256];
    BigU B;
    memcpy(&u, &x, sizeof(u));
    neg = (int)(u >> 63);
    ebits = (int)((u >> 52) & 0x7FFu);
    mant = u & ((1ULL << 52) - 1ULL);
    if (ebits == 0x7FF) { printf("NAN"); return; }
    if (ebits == 0 && mant == 0) {
        putchar('0');
        if (prec > 0) { putchar('.'); for (k = 0; k < prec; k++) putchar('0'); }
        return;
    }
    if (ebits > 0) { M = (1ULL << 52) | mant; e = ebits - 1023 - 52; }
    else { M = mant; e = -1022 - 52; }
    mag_up = neg ? !round_up : round_up;
    bu_set_u64(&B, M);
    for (k = 0; k < prec; k++) bu_mul_u32(&B, 10u);
    if (e >= 0) bu_shl(&B, e);
    else lost = bu_shr(&B, -e);
    if (mag_up && lost) bu_add_u32(&B, 1u);
    while (!bu_is_zero(&B) || nd < prec + 1)
        digs[nd++] = (char)('0' + bu_div_u32(&B, 10u));
    for (i = 0; i < nd; i++) if (digs[i] != '0') all_zero = 0;
    if (neg && !all_zero) putchar('-');
    for (i = nd - 1; i >= prec; i--) putchar(digs[i]);
    if (prec > 0) {
        putchar('.');
        for (i = prec - 1; i >= 0; i--) putchar(digs[i]);
    }
}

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

static __attribute__((noinline)) double to_dyadic44(double x) {
    double s = 17592186044416.0; /* 2^44 */
    int64_t k;
    set_round_near();
    if (x > 100.0) x = 100.0;
    if (x < -100.0) x = -100.0;
    k = (int64_t)(x * s + (x >= 0.0 ? 0.5 : -0.5));
    x = (double)k / s;
    set_round_up();
    return x;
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

/* ==================== Taylor Arithmetic (Degree PDEG = 8) ==================== */

#define PDEG 8
#define NRBG 4
#define NFULL 9 /* 4 rescaled bg (a,c,f,g) + 5 Plucker (y1,y2,y3,y4,y6) */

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

/* Taylor series of sqrt(u) where u.c[0] > 0: s.c[k] = (u.c[k] - sum_{j=1}^{k-1} s.c[j]*s.c[k-j]) / (2*s.c[0]) */
static I tsqrt_k(const T *u, const T *s, int k) {
    if (k == 0) return isqrt(u->c[0]);
    {
        I acc = u->c[k];
        int j;
        for (j = 1; j < k; j++) acc = isub(acc, imul(s->c[j], s->c[k - j]));
        return idiv(acc, iscale(s->c[0], 2.0));
    }
}


/* ==================== Degree-4 Even Taylor Models TM4 (for Origin [0, x0]) ==================== */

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

static __attribute__((noinline)) TM4 tm_mul(TM4 a, TM4 b, I s0) {
    TM4 r;
    I sI = iiv(0.0, ihi(s0));
    I s2 = isq(sI), s4 = isq(s2), s5 = imul(s4, sI);
    I pa = tm_eval_poly(a, sI), pb = tm_eval_poly(b, sI);
    I tail = ipt(0.0), spow = ipt(1.0);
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

static TM4 tm_mul_s(TM4 a, I s0) {
    TM4 r;
    I sI = iiv(0.0, ihi(s0));
    int k;
    r.c[0] = ipt(0.0);
    for (k = 1; k <= 4; k++) r.c[k] = a.c[k - 1];
    r.rem = iadd(a.c[4], imul(sI, a.rem));
    return r;
}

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
    {
        TM4 qp = q; qp.rem = ipt(0.0);
        TM4 prod = tm_mul(qp, b, s0);
        I inv_bbox = iinv(b_box);
        for (k = 0; k <= 4; k++) {
            I dk = (k == 0) ? isub(prod.c[0], ipt(1.0)) : prod.c[k];
            q.c[k] = iadd(q.c[k], imul(ineg(dk), inv_bbox));
        }
        q.rem = imul(ineg(prod.rem), inv_bbox);
    }
    return q;
}

/* TM4 square root sqrt(b) for b([0, s0]) > 0, exact via Newton defect:
 *   sqrt(b) - P = (b - P^2) / (sqrt(b) + P) */
static __attribute__((noinline)) TM4 tm_sqrt(TM4 b, I s0) {
    TM4 p = tm_zero();
    I sI = iiv(0.0, ihi(s0));
    I b_box = tm_eval(b, sI);
    I sb_box = isqrt(b_box);
    int k, j;
    p.c[0] = isqrt(b.c[0]);
    for (k = 1; k <= 4; k++) {
        I s = b.c[k];
        for (j = 1; j < k; j++) s = isub(s, imul(p.c[j], p.c[k - j]));
        p.c[k] = idiv(s, iscale(p.c[0], 2.0));
    }
    {
        TM4 pp = p; pp.rem = ipt(0.0);
        TM4 p2 = tm_mul(pp, pp, s0);
        I p_box = tm_eval_poly(pp, sI);
        I inv_den = iinv(iadd(sb_box, p_box));
        for (k = 0; k <= 4; k++) {
            I dk = isub(b.c[k], p2.c[k]);
            p.c[k] = iadd(p.c[k], imul(dk, inv_den));
        }
        p.rem = imul(isub(b.rem, p2.rem), inv_den);
    }
    return p;
}

static TM4 tm_int_s(TM4 f, I c0, I s0) {
    TM4 r;
    I sI = iiv(0.0, ihi(s0));
    int k;
    r.c[0] = c0;
    for (k = 1; k <= 4; k++) r.c[k] = idiv(f.c[k - 1], ipt((double)(2 * k)));
    r.rem = iadd(idiv(f.c[4], ipt(10.0)), imul(sI, idiv(f.rem, ipt(12.0))));
    return r;
}

static TM4 tm_avg2(TM4 f) {
    TM4 r; int k;
    for (k = 0; k <= 4; k++) r.c[k] = idiv(f.c[k], ipt((double)(2 * k + 2)));
    r.rem = idiv(f.rem, ipt(12.0));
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

/* ==================== Mean-Value Difference Arithmetic D ==================== */

typedef struct { I v, d; } D;

static D dpt(I v, I d) { D r; r.v = v; r.d = d; return r; }
static D dconst(I v)   { D r; r.v = v; r.d = ipt(0.0); return r; }
static D dadd(D a, D b) { D r; r.v = iadd(a.v, b.v); r.d = iadd(a.d, b.d); return r; }
static D dneg(D a) { D r; r.v = ineg(a.v); r.d = ineg(a.d); return r; }
static D dsub(D a, D b) { return dadd(a, dneg(b)); }
static D dscale(D a, double c) { D r; r.v = iscale(a.v, c); r.d = iscale(a.d, c); return r; }
static D dmul(D a, D b) { D r; r.v = imul(a.v, b.v); r.d = iadd(imul(a.d, b.v), imul(a.v, b.d)); return r; }
static D dsq(D a) { D r; r.v = isq(a.v); r.d = iscale(imul(a.v, a.d), 2.0); return r; }
static D dinv(D a) { D r; I iv = iinv(a.v); r.v = iv; r.d = ineg(imul(a.d, isq(iv))); return r; }
static D ddiv(D a, D b) { return dmul(a, dinv(b)); }
static D dsqrt(D a) { D r; I sv = isqrt(a.v); r.v = sv; r.d = idiv(a.d, iscale(sv, 2.0)); return r; }

/* ==================== Generic Lohner QR Parallelepiped (N <= 5) ==================== */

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

static int inv_mat_iv(int n, const double Q[MAXN][MAXN], I Qinv[MAXN][MAXN]) {
    I M[MAXN][2 * MAXN];
    int i, j, k;
    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++) {
            M[i][j] = ipt(Q[i][j]);
            M[i][n + j] = ipt(i == j ? 1.0 : 0.0);
        }
    for (i = 0; i < n; i++) {
        int piv = i;
        double best = dabs(imid(M[i][i]));
        for (k = i + 1; k < n; k++) {
            double v = dabs(imid(M[k][i]));
            if (v > best) { best = v; piv = k; }
        }
        if (!(best > 1e-12)) return 0;
        if (piv != i)
            for (j = 0; j < 2 * n; j++) { I t = M[i][j]; M[i][j] = M[piv][j]; M[piv][j] = t; }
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
    for (i = 0; i < n; i++) for (j = 0; j < n; j++) Qinv[i][j] = M[i][n + j];
    return !g_bad;
}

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
    for (i = 0; i < n; i++)
        for (j = i + 1; j < n; j++)
            if (w[perm[j]] > w[perm[i]]) { int t = perm[i]; perm[i] = perm[j]; perm[j] = t; }
    for (k = 0; k < n; k++) {
        double v[MAXN], nrm = 0.0;
        int col = perm[k];
        for (i = 0; i < n; i++) v[i] = C[i][col];
        for (j = 0; j < k; j++) {
            double dot = 0.0;
            for (i = 0; i < n; i++) dot += Q_new[i][j] * v[i];
            for (i = 0; i < n; i++) v[i] -= dot * Q_new[i][j];
        }
        for (i = 0; i < n; i++) nrm += v[i] * v[i];
        set_round_up(); nrm = nsqrt_guess(nrm); set_round_near();
        if (!(nrm > 1e-12)) {
            int best_e = 0, e;
            double best_n = -1.0;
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
            set_round_up(); nrm = nsqrt_guess(nrm); set_round_near();
        }
        for (i = 0; i < n; i++) Q_new[i][k] = v[i] / nrm;
    }
    set_round_up();
    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++)
            Q_new[i][j] = to_dyadic24(Q_new[i][j]);
}

static __attribute__((noinline)) int certify_fund_mat(int n, double h, const I A_box[MAXN][MAXN], I M_h[MAXN][MAXN]) {
    I hI = ipt(h), tI = iiv(0.0, h), half_h2 = ipt(0.5 * h * h);
    I Mb[MAXN][MAXN], Mn[MAXN][MAXN], AM[MAXN][MAXN];
    int i, j, k, it;
    for (i = 0; i < n; i++) for (j = 0; j < n; j++) {
        I base = iadd(ipt(i == j ? 1.0 : 0.0), imul(tI, A_box[i][j]));
        Mb[i][j] = iadd(base, isym(0.25 * iwid(base) + 1e-4));
    }
    for (it = 0; it < 10; it++) {
        int ok = 1;
        for (i = 0; i < n; i++) for (j = 0; j < n; j++) {
            I s = ipt(0.0);
            for (k = 0; k < n; k++) s = iadd(s, imul(A_box[i][k], Mb[k][j]));
            Mn[i][j] = iadd(ipt(i == j ? 1.0 : 0.0), imul(tI, s));
            if (!isubset(Mn[i][j], Mb[i][j])) ok = 0;
        }
        if (ok) break;
        for (i = 0; i < n; i++) for (j = 0; j < n; j++)
            Mb[i][j] = ihull(Mb[i][j], iadd(Mn[i][j], isym(0.5 * iwid(Mn[i][j]) + 1e-3)));
        if (it == 9) return 0;
    }
    for (i = 0; i < n; i++) for (j = 0; j < n; j++) {
        I s = ipt(0.0);
        for (k = 0; k < n; k++) s = iadd(s, imul(A_box[i][k], Mn[k][j]));
        AM[i][j] = s;
    }
    for (i = 0; i < n; i++) for (j = 0; j < n; j++) {
        I s = ipt(0.0);
        for (k = 0; k < n; k++) s = iadd(s, imul(A_box[i][k], AM[k][j]));
        M_h[i][j] = iadd(ipt(i == j ? 1.0 : 0.0), iadd(imul(hI, A_box[i][j]), imul(half_h2, s)));
    }
    return !g_bad;
}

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

static __attribute__((noinline)) int aff_update(Aff *a, const I phi_pt[MAXN],
                                                const I M_h[MAXN][MAXN], const I rem_vec[MAXN]) {
    int n = a->n, i, j, k;
    I MQ[MAXN][MAXN], Qinv[MAXN][MAXN], Rmat[MAXN][MAXN];
    double Q_new[MAXN][MAXN];
    I err[MAXN], z_new[MAXN];
    for (i = 0; i < n; i++) for (j = 0; j < n; j++) {
        I s = ipt(0.0);
        for (k = 0; k < n; k++) s = iadd(s, imul(M_h[i][k], ipt(a->Q[k][j])));
        MQ[i][j] = s;
    }
    build_qr_basis(n, MQ, a->z, Q_new);
    if (!inv_mat_iv(n, Q_new, Qinv)) return 0;
    for (i = 0; i < n; i++) {
        a->mid[i] = imid(phi_pt[i]);
        err[i] = iadd(isub(phi_pt[i], ipt(a->mid[i])), rem_vec[i]);
    }
    for (i = 0; i < n; i++) for (j = 0; j < n; j++) {
        I s = ipt(0.0);
        for (k = 0; k < n; k++) s = iadd(s, imul(Qinv[i][k], MQ[k][j]));
        Rmat[i][j] = s;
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

static void scale_plucker_aff_pair(Aff *plk0, Aff *plk_e) {
    int i;
    for (;;) {
        double mx = 0.0;
        for (i = 0; i < 5; i++) { double a = dabs(plk0->mid[i]); if (a > mx) mx = a; }
        if (mx > 4.0) {
            for (i = 0; i < 5; i++) {
                plk0->mid[i] *= 0.5; plk0->z[i] = iscale(plk0->z[i], 0.5);
                plk_e->mid[i] *= 0.5; plk_e->z[i] = iscale(plk_e->z[i], 0.5);
            }
        } else if (mx > 0.0 && mx < 0.125) {
            for (i = 0; i < 5; i++) {
                plk0->mid[i] *= 2.0; plk0->z[i] = iscale(plk0->z[i], 2.0);
                plk_e->mid[i] *= 2.0; plk_e->z[i] = iscale(plk_e->z[i], 2.0);
            }
        } else {
            break;
        }
    }
}

/* ==================== Rescaled Background ODEs & Exact Jacobian ==================== */
/* Variables y = (a, c, f, g) on x = sqrt(eps)*r, completely regular down to eps = 0! */

static void rbg_rhs(I x, I eps, I gam, const I y[NRBG], I dy[NRBG]) {
    I a = y[0], c = y[1], f = y[2], g = y[3];
    I one = ipt(1.0);
    I A = iadd(one, imul(eps, a));
    I C = isub(one, imul(eps, c));
    I w2 = isub(isub(gam, c), imul(eps, imul(gam, c)));
    I invx = iinv(x);
    I f2 = isq(f), g2 = isq(g);
    I eps_w2 = imul(eps, w2);
    I tA = iadd(imul(A, imul(iadd(ipt(2.0), eps_w2), f2)), imul(eps, g2));
    I tC = iadd(imul(A, imul(w2, f2)), g2);

    dy[0] = iadd(ineg(imul(imul(A, a), invx)), imul(x, imul(A, tA)));
    dy[1] = iadd(imul(imul(C, a), invx), imul(eps, imul(x, imul(C, tC))));
    dy[2] = g;
    dy[3] = isub(ineg(imul(iadd(iscale(invx, 2.0),
                                imul(eps, isub(imul(a, invx), imul(x, imul(A, f2))))), g)),
                 imul(imul(A, w2), f));
}

static void rbg_jacobian(I x, I eps, I gam, const I y[NRBG],
                         I J[MAXN][MAXN], I Je[MAXN], I Jg[MAXN]) {
    I a = y[0], c = y[1], f = y[2], g = y[3];
    I one = ipt(1.0);
    I A = iadd(one, imul(eps, a));
    I C = isub(one, imul(eps, c));
    I wt2 = iadd(one, imul(eps, gam));
    I w2 = isub(isub(gam, c), imul(eps, imul(gam, c)));
    I invx = iinv(x);
    I A2 = isq(A), C2 = isq(C), f2 = isq(f), g2 = isq(g), eps2 = isq(eps);
    I two_pew2 = iadd(ipt(2.0), imul(eps, w2));
    I Aw2f2_g2 = iadd(imul(A, imul(w2, f2)), g2);
    int i, j;
    for (i = 0; i < 4; i++) { Je[i] = Jg[i] = ipt(0.0); for (j = 0; j < 4; j++) J[i][j] = ipt(0.0); }

    J[0][0] = iadd(ineg(imul(iadd(one, iscale(imul(eps, a), 2.0)), invx)),
                   imul(x, imul(eps, iadd(iscale(imul(A, imul(two_pew2, f2)), 2.0), imul(eps, g2)))));
    J[0][1] = ineg(imul(x, imul(A2, imul(eps, imul(wt2, f2)))));
    J[0][2] = iscale(imul(x, imul(A2, imul(two_pew2, f))), 2.0);
    J[0][3] = iscale(imul(x, imul(A, imul(eps, g))), 2.0);

    J[1][0] = iadd(imul(C, invx), imul(eps2, imul(x, imul(C, imul(w2, f2)))));
    J[1][1] = isub(ineg(imul(imul(eps, a), invx)),
                   imul(eps, imul(x, iadd(imul(eps, Aw2f2_g2), imul(C, imul(A, imul(wt2, f2)))))));
    J[1][2] = iscale(imul(eps, imul(x, imul(C, imul(A, imul(w2, f))))), 2.0);
    J[1][3] = iscale(imul(eps, imul(x, imul(C, g))), 2.0);

    J[2][3] = one;

    J[3][0] = isub(ineg(imul(eps, imul(isub(invx, imul(eps, imul(x, f2))), g))), imul(eps, imul(w2, f)));
    J[3][1] = imul(A, imul(wt2, f));
    J[3][2] = isub(iscale(imul(eps, imul(x, imul(A, imul(f, g)))), 2.0), imul(A, w2));
    J[3][3] = ineg(iadd(iscale(invx, 2.0), imul(eps, isub(imul(a, invx), imul(x, imul(A, f2))))));

    Jg[0] = imul(x, imul(A2, imul(eps, imul(C, f2))));
    Jg[1] = imul(eps, imul(x, imul(C2, imul(A, f2))));
    Jg[3] = ineg(imul(A, imul(C, f)));

    {
        I aw2_m_Agc = isub(imul(a, w2), imul(A, imul(gam, c)));
        I w2_m_egc  = isub(w2, imul(eps, imul(gam, c)));
        I one_p2ea  = iadd(one, iscale(imul(eps, a), 2.0));
        Je[0] = iadd(ineg(imul(isq(a), invx)),
                     imul(x, iadd(iscale(imul(a, imul(A, imul(two_pew2, f2))), 2.0),
                                  iadd(imul(A2, imul(w2_m_egc, f2)), imul(one_p2ea, g2)))));
        Je[1] = iadd(ineg(imul(imul(c, a), invx)),
                     iadd(imul(x, imul(isub(C, imul(eps, c)), Aw2f2_g2)),
                          imul(eps, imul(x, imul(C, imul(aw2_m_Agc, f2))))));
        Je[3] = isub(ineg(imul(isub(imul(a, invx), imul(x, imul(one_p2ea, f2))), g)),
                     imul(aw2_m_Agc, f));
    }
}

static __attribute__((noinline)) void rbg_taylor(I x0, I eps, I gam, const I y0[NRBG], T y[NRBG]) {
    T tx, tinvx, tA, tC, tw2, tf2, tg2, t2pew2, tAw2, tAw2f2, t2pew2_f2, tAa, tCa, t_tA, t_tC;
    T t_ax_m_xAf2, t_gd, t_xA, t_xC;
    I one = ipt(1.0);
    int k;
    for (k = 0; k < NRBG; k++) { y[k] = tzero(); y[k].c[0] = y0[k]; }
    tx = tzero(); tx.c[0] = x0; tx.c[1] = one;
    tinvx = tzero(); tinvx.c[0] = iinv(x0);
    for (k = 1; k <= PDEG; k++) tinvx.c[k] = ineg(imul(tinvx.c[k - 1], tinvx.c[0]));

    tA = tC = tw2 = tf2 = tg2 = t2pew2 = tAw2 = tAw2f2 = t2pew2_f2 = tzero();
    tAa = tCa = t_tA = t_tC = t_ax_m_xAf2 = t_gd = t_xA = t_xC = tzero();

    for (k = 0; k < PDEG; k++) {
        I inv_kp1 = irat(1, k + 1);
        tA.c[k]  = (k == 0) ? iadd(one, imul(eps, y[0].c[0])) : imul(eps, y[0].c[k]);
        tC.c[k]  = (k == 0) ? isub(one, imul(eps, y[1].c[0])) : ineg(imul(eps, y[1].c[k]));
        tw2.c[k] = (k == 0) ? isub(gam, imul(iadd(one, imul(eps, gam)), y[1].c[0]))
                            : ineg(imul(iadd(one, imul(eps, gam)), y[1].c[k]));
        tf2.c[k] = tsq_k(&y[2], k);
        tg2.c[k] = tsq_k(&y[3], k);
        t2pew2.c[k] = (k == 0) ? iadd(ipt(2.0), imul(eps, tw2.c[0])) : imul(eps, tw2.c[k]);
        tAw2.c[k] = tmul_k(&tA, &tw2, k);
        tAw2f2.c[k] = tmul_k(&tAw2, &tf2, k);
        t2pew2_f2.c[k] = tmul_k(&t2pew2, &tf2, k);
        tAa.c[k] = tmul_k(&tA, &y[0], k);
        tCa.c[k] = tmul_k(&tC, &y[0], k);
        t_tA.c[k] = iadd(tmul_k(&tA, &t2pew2_f2, k), imul(eps, tg2.c[k]));
        t_tC.c[k] = iadd(tAw2f2.c[k], tg2.c[k]);
        t_xA.c[k] = tmul_k(&tx, &tA, k);
        t_xC.c[k] = tmul_k(&tx, &tC, k);
        t_ax_m_xAf2.c[k] = isub(tmul_k(&y[0], &tinvx, k), tmul_k(&t_xA, &tf2, k));
        t_gd.c[k] = iadd(iscale(tinvx.c[k], 2.0), imul(eps, t_ax_m_xAf2.c[k]));

        {
            I da = iadd(ineg(tmul_k(&tAa, &tinvx, k)), tmul_k(&t_xA, &t_tA, k));
            I dc = iadd(tmul_k(&tCa, &tinvx, k), imul(eps, tmul_k(&t_xC, &t_tC, k)));
            I df = y[3].c[k];
            I dg = isub(ineg(tmul_k(&t_gd, &y[3], k)), tmul_k(&tAw2, &y[2], k));
            y[0].c[k + 1] = imul(da, inv_kp1);
            y[1].c[k + 1] = imul(dc, inv_kp1);
            y[2].c[k + 1] = imul(df, inv_kp1);
            y[3].c[k + 1] = imul(dg, inv_kp1);
        }
    }
}

/* ==================== 1st-Order Jet1 Arithmetic (for MVT Tangent-Coupled Background) ==================== */
/* f(e, g) = v + e*de + g*dg with gam(e, dg) = g0 + g1*de + 0.5*g2*de^2 + dg */

typedef struct { I v, e, g; } J1;

static J1 j1pt(I a) { J1 r; r.v = a; r.e = r.g = ipt(0.0); return r; }
static J1 j1add(J1 a, J1 b) { J1 r; r.v = iadd(a.v, b.v); r.e = iadd(a.e, b.e); r.g = iadd(a.g, b.g); return r; }
static J1 j1neg(J1 a) { J1 r; r.v = ineg(a.v); r.e = ineg(a.e); r.g = ineg(a.g); return r; }
static J1 j1sub(J1 a, J1 b) { return j1add(a, j1neg(b)); }
static J1 j1scale(J1 a, I c) { J1 r; r.v = imul(a.v, c); r.e = imul(a.e, c); r.g = imul(a.g, c); return r; }
static J1 j1mul(J1 a, J1 b) {
    J1 r;
    r.v = imul(a.v, b.v);
    r.e = iadd(imul(a.e, b.v), imul(a.v, b.e));
    r.g = iadd(imul(a.g, b.v), imul(a.v, b.g));
    return r;
}
static J1 j1sq(J1 a) { return j1mul(a, a); }
static int j1_isubset(J1 a, J1 b) { return isubset(a.v, b.v) && isubset(a.e, b.e) && isubset(a.g, b.g); }
static int j1_isubset_strict_eg(J1 a, J1 b) { return isubset_strict(a.e, b.e) && isubset_strict(a.g, b.g); }
static J1 j1_hull(J1 a, J1 b) { J1 r; r.v = ihull(a.v, b.v); r.e = ihull(a.e, b.e); r.g = ihull(a.g, b.g); return r; }
static J1 j1_widen(J1 a, double f, double eps) {
    J1 r;
    r.v = iadd(a.v, isym(f * iwid(a.v) + eps * (1.0 + imag(a.v))));
    r.e = iadd(a.e, isym(f * iwid(a.e) + eps * (1.0 + imag(a.e))));
    r.g = iadd(a.g, isym(f * iwid(a.g) + eps * (1.0 + imag(a.g))));
    return r;
}

static void j1_get_slot(const J1 y[4], int s, I out[4]) {
    int i;
    for (i = 0; i < 4; i++) out[i] = (s == 0) ? y[i].v : (s == 1 ? y[i].e : y[i].g);
}
static void j1_set_slot(J1 y[4], int s, const I in[4]) {
    int i;
    for (i = 0; i < 4; i++) {
        if (s == 0) y[i].v = in[i];
        else if (s == 1) y[i].e = in[i];
        else y[i].g = in[i];
    }
}

typedef struct { J1 c[PDEG + 1]; } TJ1;

static J1 tj1_mul_k(const TJ1 *a, const TJ1 *b, int k) {
    J1 s = j1pt(ipt(0.0));
    int j;
    for (j = 0; j <= k; j++) s = j1add(s, j1mul(a->c[j], b->c[k - j]));
    return s;
}

static J1 tj1_eval(const TJ1 *a, int deg, I x) {
    J1 s = a->c[deg];
    int k;
    for (k = deg - 1; k >= 0; k--) s = j1add(j1scale(s, x), a->c[k]);
    return s;
}

static void j1_rbg_rhs(I x, J1 epsJ, J1 gamJ, const J1 y[4], J1 dy[4]) {
    J1 a = y[0], c = y[1], f = y[2], g = y[3];
    J1 one = j1pt(ipt(1.0));
    J1 A = j1add(one, j1mul(epsJ, a));
    J1 C = j1sub(one, j1mul(epsJ, c));
    J1 w2 = j1sub(j1sub(gamJ, c), j1mul(epsJ, j1mul(gamJ, c)));
    I invx = iinv(x);
    J1 f2 = j1sq(f), g2 = j1sq(g);
    J1 tA = j1add(j1mul(A, j1mul(j1add(j1pt(ipt(2.0)), j1mul(epsJ, w2)), f2)), j1mul(epsJ, g2));
    J1 tC = j1add(j1mul(A, j1mul(w2, f2)), g2);

    dy[0] = j1add(j1scale(j1neg(j1mul(A, a)), invx), j1scale(j1mul(A, tA), x));
    dy[1] = j1add(j1scale(j1mul(C, a), invx), j1scale(j1mul(epsJ, j1mul(C, tC)), x));
    dy[2] = g;
    dy[3] = j1sub(j1neg(j1mul(j1add(j1pt(iscale(invx, 2.0)),
                                    j1mul(epsJ, j1sub(j1scale(a, invx), j1scale(j1mul(A, f2), x)))), g)),
                  j1mul(j1mul(A, w2), f));
}

static __attribute__((noinline)) void j1_rbg_taylor(I x0, J1 epsJ, J1 gamJ, const J1 y0[4], TJ1 y[4]) {
    TJ1 tA, tC, tw2, tf2, tg2, t2pew2, tAw2, tAw2f2, t2pew2_f2, tAa, tCa, t_tA, t_tC, t_xA, t_xC, t_gd;
    I tinvx[PDEG + 1];
    J1 one = j1pt(ipt(1.0)), zero = j1pt(ipt(0.0));
    J1 wt2J = j1add(one, j1mul(epsJ, gamJ));
    int k, i;

    for (i = 0; i < 4; i++) {
        for (k = 0; k <= PDEG; k++) y[i].c[k] = zero;
        y[i].c[0] = y0[i];
    }
    tinvx[0] = iinv(x0);
    for (k = 1; k <= PDEG; k++) tinvx[k] = ineg(imul(tinvx[k - 1], tinvx[0]));

    for (k = 0; k <= PDEG; k++) {
        tA.c[k] = tC.c[k] = tw2.c[k] = tf2.c[k] = tg2.c[k] = t2pew2.c[k] = zero;
        tAw2.c[k] = tAw2f2.c[k] = t2pew2_f2.c[k] = tAa.c[k] = tCa.c[k] = zero;
        t_tA.c[k] = t_tC.c[k] = t_xA.c[k] = t_xC.c[k] = t_gd.c[k] = zero;
    }

    for (k = 0; k < PDEG; k++) {
        I inv_kp1 = irat(1, k + 1);
        tA.c[k] = (k == 0) ? j1add(one, j1mul(epsJ, y[0].c[0])) : j1mul(epsJ, y[0].c[k]);
        tC.c[k] = (k == 0) ? j1sub(one, j1mul(epsJ, y[1].c[0])) : j1neg(j1mul(epsJ, y[1].c[k]));
        tw2.c[k] = (k == 0) ? j1sub(gamJ, j1mul(wt2J, y[1].c[0])) : j1neg(j1mul(wt2J, y[1].c[k]));
        tf2.c[k] = tj1_mul_k(&y[2], &y[2], k);
        tg2.c[k] = tj1_mul_k(&y[3], &y[3], k);
        t2pew2.c[k] = (k == 0) ? j1add(j1pt(ipt(2.0)), j1mul(epsJ, tw2.c[0])) : j1mul(epsJ, tw2.c[k]);
        tAw2.c[k] = tj1_mul_k(&tA, &tw2, k);
        tAw2f2.c[k] = tj1_mul_k(&tAw2, &tf2, k);
        t2pew2_f2.c[k] = tj1_mul_k(&t2pew2, &tf2, k);
        tAa.c[k] = tj1_mul_k(&tA, &y[0], k);
        tCa.c[k] = tj1_mul_k(&tC, &y[0], k);
        t_tA.c[k] = j1add(tj1_mul_k(&tA, &t2pew2_f2, k), j1mul(epsJ, tg2.c[k]));
        t_tC.c[k] = j1add(tAw2f2.c[k], tg2.c[k]);
        t_xA.c[k] = (k == 0) ? j1scale(tA.c[0], x0) : j1add(j1scale(tA.c[k], x0), tA.c[k - 1]);
        t_xC.c[k] = (k == 0) ? j1scale(tC.c[0], x0) : j1add(j1scale(tC.c[k], x0), tC.c[k - 1]);
        {
            J1 a_inv = zero, aa_inv = zero, ca_inv = zero;
            int j;
            for (j = 0; j <= k; j++) {
                a_inv  = j1add(a_inv,  j1scale(y[0].c[j], tinvx[k - j]));
                aa_inv = j1add(aa_inv, j1scale(tAa.c[j],  tinvx[k - j]));
                ca_inv = j1add(ca_inv, j1scale(tCa.c[j],  tinvx[k - j]));
            }
            t_gd.c[k] = j1add(j1pt(iscale(tinvx[k], 2.0)),
                              j1mul(epsJ, j1sub(a_inv, tj1_mul_k(&t_xA, &tf2, k))));
            {
                J1 da = j1add(j1neg(aa_inv), tj1_mul_k(&t_xA, &t_tA, k));
                J1 dc = j1add(ca_inv, j1mul(epsJ, tj1_mul_k(&t_xC, &t_tC, k)));
                J1 df = y[3].c[k];
                J1 dg = j1sub(j1neg(tj1_mul_k(&t_gd, &y[3], k)), tj1_mul_k(&tAw2, &y[2], k));
                y[0].c[k + 1] = j1scale(da, inv_kp1);
                y[1].c[k + 1] = j1scale(dc, inv_kp1);
                y[2].c[k + 1] = j1scale(df, inv_kp1);
                y[3].c[k + 1] = j1scale(dg, inv_kp1);
            }
        }
    }
}

/* J1D MVT difference arithmetic for j1_rbg_rhs (eliminates O(h) wrapping on xI!) */
typedef struct { D v, e, g; } J1D;
static J1D j1d_make(J1 h, J1 d) { J1D r; r.v = dpt(h.v, d.v); r.e = dpt(h.e, d.e); r.g = dpt(h.g, d.g); return r; }
static J1D j1d_const(I c) { J1D r; D z = dconst(ipt(0.0)); r.v = dconst(c); r.e = r.g = z; return r; }
static J1D j1d_add(J1D a, J1D b) { J1D r; r.v = dadd(a.v, b.v); r.e = dadd(a.e, b.e); r.g = dadd(a.g, b.g); return r; }
static J1D j1d_neg(J1D a) { J1D r; r.v = dneg(a.v); r.e = dneg(a.e); r.g = dneg(a.g); return r; }
static J1D j1d_sub(J1D a, J1D b) { return j1d_add(a, j1d_neg(b)); }
static J1D j1d_scale_d(J1D a, D c) { J1D r; r.v = dmul(a.v, c); r.e = dmul(a.e, c); r.g = dmul(a.g, c); return r; }
static J1D j1d_mul(J1D a, J1D b) {
    J1D r;
    r.v = dmul(a.v, b.v);
    r.e = dadd(dmul(a.e, b.v), dmul(a.v, b.e));
    r.g = dadd(dmul(a.g, b.v), dmul(a.v, b.g));
    return r;
}
static J1D j1d_sq(J1D a) { return j1d_mul(a, a); }

static void j1d_rbg_rhs(I xI, J1D epsD, J1D gamD, const J1D y[4], J1D dy[4]) {
    J1D a = y[0], c = y[1], f = y[2], g = y[3];
    D xD = dconst(xI), invxD = dinv(xD);
    J1D one = j1d_const(ipt(1.0));
    J1D A = j1d_add(one, j1d_mul(epsD, a));
    J1D C = j1d_sub(one, j1d_mul(epsD, c));
    J1D w2 = j1d_sub(j1d_sub(gamD, c), j1d_mul(epsD, j1d_mul(gamD, c)));
    J1D f2 = j1d_sq(f), g2 = j1d_sq(g);
    J1D tA = j1d_add(j1d_mul(A, j1d_mul(j1d_add(j1d_const(ipt(2.0)), j1d_mul(epsD, w2)), f2)), j1d_mul(epsD, g2));
    J1D tC = j1d_add(j1d_mul(A, j1d_mul(w2, f2)), g2);

    dy[0] = j1d_add(j1d_scale_d(j1d_neg(j1d_mul(A, a)), invxD), j1d_scale_d(j1d_mul(A, tA), xD));
    dy[1] = j1d_add(j1d_scale_d(j1d_mul(C, a), invxD), j1d_scale_d(j1d_mul(epsD, j1d_mul(C, tC)), xD));
    dy[2] = g;
    dy[3] = j1d_sub(j1d_neg(j1d_mul(j1d_add(j1d_const(iscale(iinv(xI), 2.0)),
                                            j1d_mul(epsD, j1d_sub(j1d_scale_d(a, invxD),
                                                                  j1d_scale_d(j1d_mul(A, f2), xD)))), g)),
                    j1d_mul(j1d_mul(A, w2), f));
}

/* ==================== Rescaled Origin TM4 Certification on [0, x0] ==================== */
/* Variables on s = x^2 in [0, s0]:
 *   a(x) = s * ta(s),  c(x) = s * tc(s),  f(x) = tf(s) (tf(0)=1),  g(x) = x * tg(s).
 * Completely regular for ALL eps >= 0 (including eps = 0)! */

typedef struct {
    TM4 ta, tc, tf, tg;
} RbgOrigin;

static int certify_rbg_origin(I x0, I eps, I gam, RbgOrigin *out, I y_end[NRBG]) {
    I s0 = isq(x0), one = ipt(1.0);
    TM4 ta = tm_zero(), tc = tm_zero(), tf = tm_const(one), tg = tm_zero();
    int it, k;

    for (it = 0; it < 6; it++) {
        TM4 A = tm_add(tm_const(one), tm_scale(tm_mul_s(ta, s0), eps));
        TM4 C = tm_sub(tm_const(one), tm_scale(tm_mul_s(tc, s0), eps));
        TM4 sc = tm_mul_s(tc, s0);
        TM4 w2 = tm_sub(tm_const(gam), tm_scale(sc, iadd(one, imul(eps, gam))));
        TM4 f2 = tm_mul(tf, tf, s0);
        TM4 g2 = tm_mul(tg, tg, s0);
        TM4 two_pew2 = tm_add(tm_const(ipt(2.0)), tm_scale(w2, eps));
        TM4 tA = tm_add(tm_mul(A, tm_mul(two_pew2, f2, s0), s0), tm_scale(tm_mul_s(g2, s0), eps));
        TM4 ta_n = tm_avg3(tm_sub(tm_mul(A, tA, s0), tm_scale(tm_mul_s(tm_mul(ta, ta, s0), s0), eps)));
        TM4 tC = tm_add(tm_mul(A, tm_mul(w2, f2, s0), s0), tm_mul_s(g2, s0));
        TM4 tc_n = tm_avg2(tm_mul(C, tm_add(ta_n, tm_scale(tC, eps)), s0));
        TM4 tf_n = tm_int_s(tg, one, s0);
        TM4 g_rhs = tm_add(tm_mul(tm_mul(A, w2, s0), tf_n, s0),
                           tm_scale(tm_mul_s(tm_mul(tm_sub(ta_n, tm_mul(A, f2, s0)), tg, s0), s0), eps));
        TM4 tg_n = tm_neg(tm_avg3(g_rhs));
        ta = ta_n; tc = tc_n; tf = tf_n; tg = tg_n;
        ta.rem = tc.rem = tf.rem = tg.rem = ipt(0.0);
    }

    for (k = 0; k < 5; k++) {
        ta.c[k] = iadd(ta.c[k], isym(1e-13));
        tc.c[k] = iadd(tc.c[k], isym(1e-13));
        tf.c[k] = iadd(tf.c[k], isym(1e-13));
        tg.c[k] = iadd(tg.c[k], isym(1e-13));
    }
    ta.rem = tc.rem = tf.rem = tg.rem = isym(100.0);

    for (it = 0; it < 14; it++) {
        TM4 A = tm_add(tm_const(one), tm_scale(tm_mul_s(ta, s0), eps));
        TM4 C = tm_sub(tm_const(one), tm_scale(tm_mul_s(tc, s0), eps));
        TM4 sc = tm_mul_s(tc, s0);
        TM4 w2 = tm_sub(tm_const(gam), tm_scale(sc, iadd(one, imul(eps, gam))));
        TM4 f2 = tm_mul(tf, tf, s0);
        TM4 g2 = tm_mul(tg, tg, s0);
        TM4 two_pew2 = tm_add(tm_const(ipt(2.0)), tm_scale(w2, eps));
        TM4 tA = tm_add(tm_mul(A, tm_mul(two_pew2, f2, s0), s0), tm_scale(tm_mul_s(g2, s0), eps));
        TM4 ta_n = tm_avg3(tm_sub(tm_mul(A, tA, s0), tm_scale(tm_mul_s(tm_mul(ta, ta, s0), s0), eps)));
        TM4 tC = tm_add(tm_mul(A, tm_mul(w2, f2, s0), s0), tm_mul_s(g2, s0));
        TM4 tc_n = tm_avg2(tm_mul(C, tm_add(ta, tm_scale(tC, eps)), s0));
        TM4 tf_n = tm_int_s(tg, one, s0);
        TM4 g_rhs = tm_add(tm_mul(tm_mul(A, w2, s0), tf, s0),
                           tm_scale(tm_mul_s(tm_mul(tm_sub(ta, tm_mul(A, f2, s0)), tg, s0), s0), eps));
        TM4 tg_n = tm_neg(tm_avg3(g_rhs));

        int ok = isubset(ta_n.rem, ta.rem) && isubset(tc_n.rem, tc.rem) &&
                 isubset(tf_n.rem, tf.rem) && isubset(tg_n.rem, tg.rem);
        for (k = 0; k < 5 && ok; k++)
            ok = ok && isubset(ta_n.c[k], ta.c[k]) && isubset(tc_n.c[k], tc.c[k]) &&
                       isubset(tf_n.c[k], tf.c[k]) && isubset(tg_n.c[k], tg.c[k]);
        if (ok) {
            if (!ipos(tm_eval(tf_n, iiv(0.0, ihi(s0))))) return 0;
            out->ta = ta_n; out->tc = tc_n; out->tf = tf_n; out->tg = tg_n;
            y_end[0] = imul(s0, tm_eval(ta_n, s0));
            y_end[1] = imul(s0, tm_eval(tc_n, s0));
            y_end[2] = tm_eval(tf_n, s0);
            y_end[3] = imul(x0, tm_eval(tg_n, s0));
            return !g_bad;
        }
        for (k = 0; k < 5; k++) {
            ta.c[k] = ihull(ta.c[k], iadd(ta_n.c[k], isym(1e-12 + 0.5 * iwid(ta_n.c[k]))));
            tc.c[k] = ihull(tc.c[k], iadd(tc_n.c[k], isym(1e-12 + 0.5 * iwid(tc_n.c[k]))));
            tf.c[k] = ihull(tf.c[k], iadd(tf_n.c[k], isym(1e-12 + 0.5 * iwid(tf_n.c[k]))));
            tg.c[k] = ihull(tg.c[k], iadd(tg_n.c[k], isym(1e-12 + 0.5 * iwid(tg_n.c[k]))));
        }
        ta.rem = ihull(ta.rem, iscale(ta_n.rem, 2.0));
        tc.rem = ihull(tc.rem, iscale(tc_n.rem, 2.0));
        tf.rem = ihull(tf.rem, iscale(tf_n.rem, 2.0));
        tg.rem = ihull(tg.rem, iscale(tg_n.rem, 2.0));
    }
    return 0;
}

/* Degree-4 even Taylor model over J1 for MVT origin initialization */
typedef struct { J1 c[5]; J1 rem; } J1TM4;

static J1TM4 j1tm_zero(void) {
    J1TM4 r; int k; J1 z = j1pt(ipt(0.0));
    for (k = 0; k < 5; k++) r.c[k] = z;
    r.rem = z; return r;
}
static J1TM4 j1tm_const(J1 a) { J1TM4 r = j1tm_zero(); r.c[0] = a; return r; }
static J1TM4 j1tm_add(J1TM4 a, J1TM4 b) {
    J1TM4 r; int k;
    for (k = 0; k < 5; k++) r.c[k] = j1add(a.c[k], b.c[k]);
    r.rem = j1add(a.rem, b.rem); return r;
}
static J1TM4 j1tm_sub(J1TM4 a, J1TM4 b) {
    J1TM4 r; int k;
    for (k = 0; k < 5; k++) r.c[k] = j1sub(a.c[k], b.c[k]);
    r.rem = j1sub(a.rem, b.rem); return r;
}
static J1TM4 j1tm_neg(J1TM4 a) {
    J1TM4 r; int k;
    for (k = 0; k < 5; k++) r.c[k] = j1neg(a.c[k]);
    r.rem = j1neg(a.rem); return r;
}
static J1TM4 j1tm_scale(J1TM4 a, J1 s) {
    J1TM4 r; int k;
    for (k = 0; k < 5; k++) r.c[k] = j1mul(a.c[k], s);
    r.rem = j1mul(a.rem, s); return r;
}
static J1 j1tm_eval_poly(J1TM4 a, I s) {
    J1 v = a.c[4]; int k;
    for (k = 3; k >= 0; k--) v = j1add(j1scale(v, s), a.c[k]);
    return v;
}
static J1 j1tm_eval(J1TM4 a, I s) {
    I s2 = isq(s), s4 = isq(s2), s5 = imul(s4, s);
    return j1add(j1tm_eval_poly(a, s), j1scale(a.rem, s5));
}
static __attribute__((noinline)) J1TM4 j1tm_mul(J1TM4 a, J1TM4 b, I s0) {
    J1TM4 r;
    I sI = iiv(0.0, ihi(s0)), s2 = isq(sI), s4 = isq(s2), s5 = imul(s4, sI), spow = ipt(1.0);
    J1 pa = j1tm_eval_poly(a, sI), pb = j1tm_eval_poly(b, sI), tail = j1pt(ipt(0.0));
    int k, j;
    for (k = 0; k <= 4; k++) {
        J1 s = j1pt(ipt(0.0));
        for (j = 0; j <= k; j++) s = j1add(s, j1mul(a.c[j], b.c[k - j]));
        r.c[k] = s;
    }
    for (k = 5; k <= 8; k++) {
        J1 s = j1pt(ipt(0.0));
        for (j = k - 4; j <= 4; j++) s = j1add(s, j1mul(a.c[j], b.c[k - j]));
        tail = j1add(tail, j1scale(s, spow));
        spow = imul(spow, sI);
    }
    r.rem = j1add(tail, j1add(j1mul(pa, b.rem), j1add(j1mul(pb, a.rem), j1scale(j1mul(a.rem, b.rem), s5))));
    return r;
}
static J1TM4 j1tm_mul_s(J1TM4 a, I s0) {
    J1TM4 r; I sI = iiv(0.0, ihi(s0)); int k;
    r.c[0] = j1pt(ipt(0.0));
    for (k = 1; k <= 4; k++) r.c[k] = a.c[k - 1];
    r.rem = j1add(a.c[4], j1scale(a.rem, sI));
    return r;
}
static J1TM4 j1tm_int_s(J1TM4 f, J1 c0, I s0) {
    J1TM4 r; I sI = iiv(0.0, ihi(s0)); int k;
    r.c[0] = c0;
    for (k = 1; k <= 4; k++) r.c[k] = j1scale(f.c[k - 1], irat(1, 2 * k));
    r.rem = j1add(j1scale(f.c[4], irat(1, 10)), j1scale(f.rem, imul(sI, irat(1, 12))));
    return r;
}
static J1TM4 j1tm_avg2(J1TM4 f) {
    J1TM4 r; int k;
    for (k = 0; k <= 4; k++) r.c[k] = j1scale(f.c[k], irat(1, 2 * k + 2));
    r.rem = j1scale(f.rem, irat(1, 12)); return r;
}
static J1TM4 j1tm_avg3(J1TM4 f) {
    J1TM4 r; int k;
    for (k = 0; k <= 4; k++) r.c[k] = j1scale(f.c[k], irat(1, 2 * k + 3));
    r.rem = j1scale(f.rem, irat(1, 13)); return r;
}

/* Dual TM4 for exact d/deps of origin Plucker frame */
typedef struct { TM4 v, d; } DTM4;

static DTM4 dtm_make(TM4 v, TM4 d) { DTM4 r; r.v = v; r.d = d; return r; }
static DTM4 dtm_zero(void) { return dtm_make(tm_zero(), tm_zero()); }
static DTM4 dtm_const(D a) { return dtm_make(tm_const(a.v), tm_const(a.d)); }
static DTM4 dtm_add(DTM4 a, DTM4 b) { return dtm_make(tm_add(a.v, b.v), tm_add(a.d, b.d)); }
static DTM4 dtm_sub(DTM4 a, DTM4 b) { return dtm_make(tm_sub(a.v, b.v), tm_sub(a.d, b.d)); }
static DTM4 dtm_neg(DTM4 a) { return dtm_make(tm_neg(a.v), tm_neg(a.d)); }
static DTM4 dtm_scale(DTM4 a, D s) {
    return dtm_make(tm_scale(a.v, s.v), tm_add(tm_scale(a.d, s.v), tm_scale(a.v, s.d)));
}
static DTM4 dtm_mul(DTM4 a, DTM4 b, I s0) {
    return dtm_make(tm_mul(a.v, b.v, s0), tm_add(tm_mul(a.d, b.v, s0), tm_mul(a.v, b.d, s0)));
}
static DTM4 dtm_mul_s(DTM4 a, I s0) { return dtm_make(tm_mul_s(a.v, s0), tm_mul_s(a.d, s0)); }
static DTM4 dtm_inv(DTM4 b, I s0) {
    TM4 iv = tm_inv(b.v, s0);
    return dtm_make(iv, tm_neg(tm_mul(b.d, tm_mul(iv, iv, s0), s0)));
}
static DTM4 dtm_sqrt(DTM4 b, I s0) {
    TM4 sv = tm_sqrt(b.v, s0);
    TM4 inv2s = tm_scale(tm_inv(sv, s0), ipt(0.5));
    return dtm_make(sv, tm_mul(b.d, inv2s, s0));
}
static DTM4 dtm_avg2(DTM4 f) { return dtm_make(tm_avg2(f.v), tm_avg2(f.d)); }
static DTM4 dtm_avg3(DTM4 f) { return dtm_make(tm_avg3(f.v), tm_avg3(f.d)); }
static DTM4 dtm_avg5(DTM4 f) { return dtm_make(tm_avg5(f.v), tm_avg5(f.d)); }
static D dtm_eval(DTM4 a, I s) { return dpt(tm_eval(a.v, s), tm_eval(a.d, s)); }

static DTM4 j1tm_to_dtm_e(J1TM4 a) {
    DTM4 r; int k;
    for (k = 0; k < 5; k++) { r.v.c[k] = a.c[k].v; r.d.c[k] = a.c[k].e; }
    r.v.rem = a.rem.v; r.d.rem = a.rem.e;
    return r;
}

typedef struct { DTM4 ta, tc, tf, tg; } RbgOriginD;

static int certify_j1_rbg_origin(I x0, J1 epsJ, J1 gamJ, J1 y_end[4], RbgOriginD *orig_d_out) {
    I s0 = isq(x0);
    J1 j1 = j1pt(ipt(1.0)), j0 = j1pt(ipt(0.0)), j2 = j1pt(ipt(2.0));
    J1 wt2J = j1add(j1, j1mul(epsJ, gamJ));
    J1TM4 ta = j1tm_zero(), tc = j1tm_zero(), tf = j1tm_const(j1), tg = j1tm_zero();
    int it, k;

    for (it = 0; it < 6; it++) {
        J1TM4 A = j1tm_add(j1tm_const(j1), j1tm_scale(j1tm_mul_s(ta, s0), epsJ));
        J1TM4 C = j1tm_sub(j1tm_const(j1), j1tm_scale(j1tm_mul_s(tc, s0), epsJ));
        J1TM4 w2 = j1tm_sub(j1tm_const(gamJ), j1tm_scale(j1tm_mul_s(tc, s0), wt2J));
        J1TM4 f2 = j1tm_mul(tf, tf, s0), g2 = j1tm_mul(tg, tg, s0);
        J1TM4 tA = j1tm_add(j1tm_mul(A, j1tm_mul(j1tm_add(j1tm_const(j2), j1tm_scale(w2, epsJ)), f2, s0), s0),
                            j1tm_scale(j1tm_mul_s(g2, s0), epsJ));
        J1TM4 ta_n = j1tm_avg3(j1tm_sub(j1tm_mul(A, tA, s0), j1tm_scale(j1tm_mul_s(j1tm_mul(ta, ta, s0), s0), epsJ)));
        J1TM4 tC = j1tm_add(j1tm_mul(A, j1tm_mul(w2, f2, s0), s0), j1tm_mul_s(g2, s0));
        J1TM4 tc_n = j1tm_avg2(j1tm_mul(C, j1tm_add(ta_n, j1tm_scale(tC, epsJ)), s0));
        J1TM4 tf_n = j1tm_int_s(tg, j1, s0);
        J1TM4 g_rhs = j1tm_add(j1tm_mul(j1tm_mul(A, w2, s0), tf_n, s0),
                               j1tm_scale(j1tm_mul_s(j1tm_mul(j1tm_sub(ta_n, j1tm_mul(A, f2, s0)), tg, s0), s0), epsJ));
        J1TM4 tg_n = j1tm_neg(j1tm_avg3(g_rhs));
        ta = ta_n; tc = tc_n; tf = tf_n; tg = tg_n;
        ta.rem = tc.rem = tf.rem = tg.rem = j0;
    }

    for (k = 0; k < 5; k++) {
        ta.c[k] = j1_widen(ta.c[k], 0.5, 1e-13);
        tc.c[k] = j1_widen(tc.c[k], 0.5, 1e-13);
        tf.c[k] = j1_widen(tf.c[k], 0.5, 1e-13);
        tg.c[k] = j1_widen(tg.c[k], 0.5, 1e-13);
    }
    ta.rem = tc.rem = tf.rem = tg.rem = j1_widen(j0, 0.0, 200.0);

    for (it = 0; it < 14; it++) {
        J1TM4 A = j1tm_add(j1tm_const(j1), j1tm_scale(j1tm_mul_s(ta, s0), epsJ));
        J1TM4 C = j1tm_sub(j1tm_const(j1), j1tm_scale(j1tm_mul_s(tc, s0), epsJ));
        J1TM4 w2 = j1tm_sub(j1tm_const(gamJ), j1tm_scale(j1tm_mul_s(tc, s0), wt2J));
        J1TM4 f2 = j1tm_mul(tf, tf, s0), g2 = j1tm_mul(tg, tg, s0);
        J1TM4 tA = j1tm_add(j1tm_mul(A, j1tm_mul(j1tm_add(j1tm_const(j2), j1tm_scale(w2, epsJ)), f2, s0), s0),
                            j1tm_scale(j1tm_mul_s(g2, s0), epsJ));
        J1TM4 ta_n = j1tm_avg3(j1tm_sub(j1tm_mul(A, tA, s0), j1tm_scale(j1tm_mul_s(j1tm_mul(ta, ta, s0), s0), epsJ)));
        J1TM4 tC = j1tm_add(j1tm_mul(A, j1tm_mul(w2, f2, s0), s0), j1tm_mul_s(g2, s0));
        J1TM4 tc_n = j1tm_avg2(j1tm_mul(C, j1tm_add(ta, j1tm_scale(tC, epsJ)), s0));
        J1TM4 tf_n = j1tm_int_s(tg, j1, s0);
        J1TM4 g_rhs = j1tm_add(j1tm_mul(j1tm_mul(A, w2, s0), tf, s0),
                               j1tm_scale(j1tm_mul_s(j1tm_mul(j1tm_sub(ta, j1tm_mul(A, f2, s0)), tg, s0), s0), epsJ));
        J1TM4 tg_n = j1tm_neg(j1tm_avg3(g_rhs));

        int ok = j1_isubset(ta_n.rem, ta.rem) && j1_isubset(tc_n.rem, tc.rem) &&
                 j1_isubset(tf_n.rem, tf.rem) && j1_isubset(tg_n.rem, tg.rem);
        for (k = 0; k < 5 && ok; k++)
            ok = ok && j1_isubset(ta_n.c[k], ta.c[k]) && j1_isubset(tc_n.c[k], tc.c[k]) &&
                       j1_isubset(tf_n.c[k], tf.c[k]) && j1_isubset(tg_n.c[k], tg.c[k]);
        if (ok) {
            if (!ipos(j1tm_eval(tf_n, iiv(0.0, ihi(s0))).v)) return 0;
            y_end[0] = j1scale(j1tm_eval(ta_n, s0), s0);
            y_end[1] = j1scale(j1tm_eval(tc_n, s0), s0);
            y_end[2] = j1tm_eval(tf_n, s0);
            y_end[3] = j1scale(j1tm_eval(tg_n, s0), x0);
            if (orig_d_out) {
                orig_d_out->ta = j1tm_to_dtm_e(ta_n);
                orig_d_out->tc = j1tm_to_dtm_e(tc_n);
                orig_d_out->tf = j1tm_to_dtm_e(tf_n);
                orig_d_out->tg = j1tm_to_dtm_e(tg_n);
            }
            return !g_bad;
        }
        for (k = 0; k < 5; k++) {
            ta.c[k] = j1_hull(ta.c[k], j1_widen(ta_n.c[k], 0.5, 1e-10));
            tc.c[k] = j1_hull(tc.c[k], j1_widen(tc_n.c[k], 0.5, 1e-10));
            tf.c[k] = j1_hull(tf.c[k], j1_widen(tf_n.c[k], 0.5, 1e-10));
            tg.c[k] = j1_hull(tg.c[k], j1_widen(tg_n.c[k], 0.5, 1e-10));
        }
        ta.rem = j1_hull(ta.rem, j1_widen(ta_n.rem, 1.0, 100.0));
        tc.rem = j1_hull(tc.rem, j1_widen(tc_n.rem, 1.0, 100.0));
        tf.rem = j1_hull(tf.rem, j1_widen(tf_n.rem, 1.0, 100.0));
        tg.rem = j1_hull(tg.rem, j1_widen(tg_n.rem, 1.0, 100.0));
    }
    return 0;
}

/* ==================== Rescaled Pulsation Origin TM4 on [0, x0] ==================== */
/* Certifies Col 1 (p10=1, p21=0) and Col 2 (p10=0, p21=1) of H_hat(x; eps) on [0, x0]
 * AND certifies det(U_hat(x)) / x^3 = (eps/3)*alpha1(s) + s*(alpha1*beta2_hat - beta1*alpha2_hat) > 0
 * on ALL of (0, x0] for ALL eps >= 0 (including eps = 0)! */
static int certify_rpuls_origin(I x0, I eps, I gam, const RbgOrigin *bg, I plk_out[5]) {
    I s0 = isq(x0), sI = iiv(0.0, ihi(s0)), one = ipt(1.0);
    I wt2 = iadd(one, imul(eps, gam));
    TM4 ta = bg->ta, tc = bg->tc, tf = bg->tf, tg = bg->tg;
    TM4 sa = tm_mul_s(ta, s0), sc = tm_mul_s(tc, s0);
    TM4 A = tm_add(tm_const(one), tm_scale(sa, eps));
    TM4 C = tm_sub(tm_const(one), tm_scale(sc, eps));
    TM4 A2 = tm_mul(A, A, s0), A2C = tm_mul(A2, C, s0);
    TM4 f2 = tm_mul(tf, tf, s0), f4 = tm_mul(f2, f2, s0), g2 = tm_mul(tg, tg, s0);
    TM4 trho = tm_mul(tg, tm_inv(tf, s0), s0);

    /* q2m1_e = gam + s*ta - s*tc + eps*(gam*s*ta - gam*s*tc - s^2*ta*tc) - eps^2*gam*s^2*ta*tc */
    TM4 q2m1_e = tm_add(tm_const(gam), tm_sub(sa, sc));
    {
        TM4 sa_sc = tm_mul(sa, sc, s0);
        TM4 t1 = tm_sub(tm_scale(tm_sub(sa, sc), gam), sa_sc);
        q2m1_e = tm_add(q2m1_e, tm_scale(t1, eps));
        q2m1_e = tm_sub(q2m1_e, tm_scale(sa_sc, imul(isq(eps), gam)));
    }
    TM4 q = tm_sqrt(tm_add(tm_const(one), tm_scale(q2m1_e, eps)), s0);
    TM4 Qe = tm_mul(q2m1_e, tm_inv(tm_add(q, tm_const(one)), s0), s0);
    TM4 Qe2 = tm_mul(Qe, Qe, s0);
    TM4 a21 = tm_add(tm_const(ipt(2.0)), tm_scale(Qe, eps));

    /* Smooth c11(s), tilde_c12(s), c22(s) on [0, s0] (zero 1/x singularity!):
     *   c11 = s*ta + q2m1_e + eps*Qe^2 - 0.25*eps^2*s*ta^2
     *         + 0.25*(-2*eps^2*s*wt2*f4*A2C - eps^2*s*f4*A2 + 6*eps^3*s^2*f2*A*g2
     *                 + 12*eps*s*f*A*g + 2*eps*wt2*f2*A2C + 2*eps*f2*A2 - 6*eps*f2*A - 6*eps^2*s*A*g2) */
    TM4 c11 = tm_add(sa, tm_add(q2m1_e, tm_scale(Qe2, eps)));
    c11 = tm_sub(c11, tm_scale(tm_mul_s(tm_mul(ta, ta, s0), s0), iscale(isq(eps), 0.25)));
    {
        I e2 = isq(eps), e3 = imul(e2, eps);
        TM4 s_f4 = tm_mul_s(f4, s0);
        TM4 fgA = tm_mul(tm_mul(tf, tg, s0), A, s0);
        TM4 Ag2 = tm_mul(A, g2, s0);
        TM4 sAg2 = tm_mul_s(Ag2, s0);
        TM4 corr = tm_scale(tm_mul(s_f4, A2C, s0), iscale(imul(e2, wt2), -2.0));
        corr = tm_sub(corr, tm_scale(tm_mul(s_f4, A2, s0), e2));
        corr = tm_add(corr, tm_scale(tm_mul_s(tm_mul(f2, sAg2, s0), s0), iscale(e3, 6.0)));
        corr = tm_add(corr, tm_scale(tm_mul_s(fgA, s0), iscale(eps, 12.0)));
        corr = tm_add(corr, tm_scale(tm_mul(f2, A2C, s0), iscale(imul(eps, wt2), 2.0)));
        corr = tm_add(corr, tm_scale(tm_mul(f2, A2, s0), iscale(eps, 2.0)));
        corr = tm_add(corr, tm_scale(tm_mul(f2, A, s0), iscale(eps, -6.0)));
        corr = tm_add(corr, tm_scale(sAg2, iscale(e2, -6.0)));
        c11 = tm_add(c11, tm_scale(corr, ipt(0.25)));
    }

    /* tilde_c12(s) = -Qe*trho + 2*q*A*tf*(tf + eps*tg*(eps*s*f2 - 1)) */
    TM4 tc12 = tm_sub(tm_scale(tm_mul(tm_mul(q, A, s0),
                                      tm_mul(tf, tm_add(tf, tm_scale(tm_mul(tg, tm_sub(tm_scale(tm_mul_s(f2, s0), eps),
                                                                                       tm_const(one)), s0), eps)), s0), s0),
                               ipt(2.0)),
                      tm_mul(Qe, trho, s0));

    /* c22(s) = -Qe^2 - 2*ta - s*ta*trho - 0.25*eps*s*ta^2
     *          + 1.5*eps*s*wt2*f4*A2C - 0.25*eps*s*f4*A2 - 0.5*eps^2*s^2*f2*A*g2
     *          - 1.5*wt2*f2*A2C + 0.5*f2*A2 + 0.5*f2*A + 0.5*eps*s*A*g2 */
    TM4 c22 = tm_sub(tm_neg(Qe2), tm_scale(ta, ipt(2.0)));
    c22 = tm_sub(c22, tm_mul_s(tm_mul(ta, trho, s0), s0));
    c22 = tm_sub(c22, tm_scale(tm_mul_s(tm_mul(ta, ta, s0), s0), iscale(eps, 0.25)));
    {
        TM4 s_f4 = tm_mul_s(f4, s0);
        TM4 sAg2 = tm_mul_s(tm_mul(A, g2, s0), s0);
        c22 = tm_add(c22, tm_scale(tm_mul(s_f4, A2C, s0), iscale(imul(eps, wt2), 1.5)));
        c22 = tm_add(c22, tm_scale(tm_mul(s_f4, A2, s0), iscale(eps, -0.25)));
        c22 = tm_add(c22, tm_scale(tm_mul_s(tm_mul(f2, sAg2, s0), s0), iscale(isq(eps), -0.5)));
        c22 = tm_add(c22, tm_scale(tm_mul(f2, A2C, s0), iscale(wt2, -1.5)));
        c22 = tm_add(c22, tm_scale(tm_mul(f2, A2, s0), ipt(0.5)));
        c22 = tm_add(c22, tm_scale(tm_mul(f2, A, s0), ipt(0.5)));
        c22 = tm_add(c22, tm_scale(sAg2, iscale(eps, 0.5)));
    }

    /* Certify Col 1 (p10=1, p21=0) and Col 2 (p10=0, p21=1) via exact zero-div-by-s TM4 iteration! */
    I u_col[2][4];
    TM4 al1_sav = tm_zero(), be1_sav = tm_zero(), al2h_sav = tm_zero(), be2h_sav = tm_zero();
    int col;
    for (col = 0; col < 2; col++) {
        I p10 = ipt(col == 0 ? 1.0 : 0.0);
        I p21 = ipt(col == 0 ? 0.0 : 1.0);
        TM4 al = tm_const(p10), be = tm_zero(), pi = tm_const(p10), ta_p = tm_const(p21);
        TM4 al2h = tm_zero(), be2h = tm_zero();
        int it, k, certified = 0;

        for (it = 0; it < 6; it++) {
            TM4 Fpi = tm_sub(tm_add(tm_mul(c11, al, s0),
                                    tm_mul(tm_sub(tm_mul_s(tc12, s0), Qe), be, s0)),
                             tm_mul(a21, ta_p, s0));
            TM4 avg2_Fpi = tm_avg2(Fpi);
            TM4 pi_n = tm_add(tm_const(p10), tm_mul_s(avg2_Fpi, s0));
            TM4 avg3_da = tm_avg3(tm_sub(avg2_Fpi, tm_mul(Qe, be, s0)));
            TM4 al_n = tm_add(tm_const(p10), tm_mul_s(avg3_da, s0));
            TM4 pi_m_al_s = tm_sub(avg2_Fpi, avg3_da);
            TM4 Ftau = tm_add(tm_mul(Qe, pi_m_al_s, s0),
                              tm_add(tm_mul(tc12, al_n, s0),
                                     tm_add(tm_mul(c22, be, s0), tm_mul(trho, ta_p, s0))));
            TM4 avg2_Ft = tm_avg2(Ftau);
            TM4 tau_n = tm_add(tm_const(p21), tm_mul_s(avg2_Ft, s0));
            TM4 be_n;
            if (col == 0) {
                be_n = tm_avg3(tm_add(tm_sub(tm_mul(a21, al_n, s0), tm_mul_s(tm_mul(trho, be, s0), s0)),
                                      tm_scale(tau_n, eps)));
            } else {
                al2h = avg3_da;
                be2h = tm_avg5(tm_add(tm_sub(tm_mul(a21, al2h, s0), tm_mul(trho, be, s0)),
                                      tm_scale(avg2_Ft, eps)));
                be_n = tm_add(tm_const(idiv(eps, ipt(3.0))), tm_mul_s(be2h, s0));
            }
            al = al_n; be = be_n; pi = pi_n; ta_p = tau_n;
            al.rem = be.rem = pi.rem = ta_p.rem = ipt(0.0);
        }

        for (k = 0; k < 5; k++) {
            al.c[k]   = iadd(al.c[k],   isym(1e-13));
            be.c[k]   = iadd(be.c[k],   isym(1e-13));
            pi.c[k]   = iadd(pi.c[k],   isym(1e-13));
            ta_p.c[k] = iadd(ta_p.c[k], isym(1e-13));
        }
        al.rem = be.rem = pi.rem = ta_p.rem = isym(1000.0);

        for (it = 0; it < 14; it++) {
            TM4 Fpi = tm_sub(tm_add(tm_mul(c11, al, s0),
                                    tm_mul(tm_sub(tm_mul_s(tc12, s0), Qe), be, s0)),
                             tm_mul(a21, ta_p, s0));
            TM4 avg2_Fpi = tm_avg2(Fpi);
            TM4 pi_n = tm_add(tm_const(p10), tm_mul_s(avg2_Fpi, s0));
            TM4 avg3_da = tm_avg3(tm_sub(avg2_Fpi, tm_mul(Qe, be, s0)));
            TM4 al_n = tm_add(tm_const(p10), tm_mul_s(avg3_da, s0));
            TM4 pi_m_al_s = tm_sub(avg2_Fpi, avg3_da);
            TM4 Ftau = tm_add(tm_mul(Qe, pi_m_al_s, s0),
                              tm_add(tm_mul(tc12, al, s0),
                                     tm_add(tm_mul(c22, be, s0), tm_mul(trho, ta_p, s0))));
            TM4 avg2_Ft = tm_avg2(Ftau);
            TM4 tau_n = tm_add(tm_const(p21), tm_mul_s(avg2_Ft, s0));
            TM4 be_n;
            if (col == 0) {
                be_n = tm_avg3(tm_add(tm_sub(tm_mul(a21, al, s0), tm_mul_s(tm_mul(trho, be, s0), s0)),
                                      tm_scale(ta_p, eps)));
            } else {
                al2h = avg3_da;
                be2h = tm_avg5(tm_add(tm_sub(tm_mul(a21, al2h, s0), tm_mul(trho, be, s0)),
                                      tm_scale(avg2_Ft, eps)));
                be_n = tm_add(tm_const(idiv(eps, ipt(3.0))), tm_mul_s(be2h, s0));
            }

            int ok = isubset(al_n.rem, al.rem) && isubset(be_n.rem, be.rem) &&
                     isubset(pi_n.rem, pi.rem) && isubset(tau_n.rem, ta_p.rem);
            for (k = 0; k < 5 && ok; k++)
                ok = ok && isubset(al_n.c[k], al.c[k]) && isubset(be_n.c[k], be.c[k]) &&
                           isubset(pi_n.c[k], pi.c[k]) && isubset(tau_n.c[k], ta_p.c[k]);
            if (ok) {
                u_col[col][0] = imul(x0, tm_eval(al_n, s0));
                u_col[col][1] = imul(s0, tm_eval(be_n, s0));
                u_col[col][2] = tm_eval(pi_n, s0);
                u_col[col][3] = imul(x0, tm_eval(tau_n, s0));
                if (col == 0) { al1_sav = al_n; be1_sav = be_n; }
                else { al2h_sav = al2h; be2h_sav = be2h; }
                certified = 1;
                break;
            }
            for (k = 0; k < 5; k++) {
                al.c[k]   = ihull(al.c[k],   iadd(al_n.c[k],  isym(1e-12 + 0.5 * iwid(al_n.c[k]))));
                be.c[k]   = ihull(be.c[k],   iadd(be_n.c[k],  isym(1e-12 + 0.5 * iwid(be_n.c[k]))));
                pi.c[k]   = ihull(pi.c[k],   iadd(pi_n.c[k],  isym(1e-12 + 0.5 * iwid(pi_n.c[k]))));
                ta_p.c[k] = ihull(ta_p.c[k], iadd(tau_n.c[k], isym(1e-12 + 0.5 * iwid(tau_n.c[k]))));
            }
            al.rem   = ihull(al.rem,   iscale(al_n.rem,  2.0));
            be.rem   = ihull(be.rem,   iscale(be_n.rem,  2.0));
            pi.rem   = ihull(pi.rem,   iscale(pi_n.rem,  2.0));
            ta_p.rem = ihull(ta_p.rem, iscale(tau_n.rem, 2.0));
        }
        if (!certified) return 0;
    }

    /* Certify det(U_hat(x)) / x^3 = (eps/3)*alpha1(s) + s*(alpha1*beta2_hat - beta1*alpha2_hat) > 0
     * for EVERY x in (0, x0] and EVERY eps >= 0 (including eps = 0)! */
    {
        I al1_box = tm_eval(al1_sav, sI);
        TM4 d5_tm = tm_sub(tm_mul(al1_sav, be2h_sav, s0), tm_mul(be1_sav, al2h_sav, s0));
        I d5_box  = tm_eval(d5_tm, sI);
        if (!(ilo(eps) >= 0.0 && ipos(al1_box) && ipos(d5_box))) return 0;
    }

    /* Initial 5 Plucker coordinates at x0 + verify symplectic defect 0 in (y2 + y5) */
    {
        I u11 = u_col[0][0], u21 = u_col[0][1], p11 = u_col[0][2], p21 = u_col[0][3];
        I u12 = u_col[1][0], u22 = u_col[1][1], p12 = u_col[1][2], p22 = u_col[1][3];
        I y2 = isub(imul(u11, p12), imul(p11, u12));
        I y5 = isub(imul(u21, p22), imul(p21, u22));
        if (!iin0(iadd(y2, y5))) return 0;
        plk_out[0] = isub(imul(u11, u22), imul(u21, u12)); /* y1 = det(U_hat) */
        plk_out[1] = y2;                                   /* y2 = R12 * y1 */
        plk_out[2] = isub(imul(u11, p22), imul(p21, u12)); /* y3 = R22 * y1 */
        plk_out[3] = isub(imul(u21, p12), imul(p11, u22)); /* y4 = -R11 * y1 */
        plk_out[4] = isub(imul(p11, p22), imul(p21, p12)); /* y6 = det(P_hat) */
        if (!ipos(plk_out[0])) return 0;
    }
    return !g_bad;
}

/* Dual-number (d/deps) origin Plucker certification on [0, x0] over eps_iv, gam_iv.
 * Certifies BOTH det(U_hat)/x^3 > 0 on (0, x0] for ALL eps in eps_iv AND exact plk_e_out[5] = d(plk)/deps! */
static __attribute__((noinline)) int certify_rpuls_origin_d(I x0, D epsD, D gamD,
                                                            const RbgOriginD *bg, I plk_e_out[5]) {
    I s0 = isq(x0), sI = iiv(0.0, ihi(s0));
    D one = dconst(ipt(1.0)), two = dconst(ipt(2.0)), wt2 = dadd(one, dmul(epsD, gamD));
    D e2 = dsq(epsD), e3 = dmul(e2, epsD);
    DTM4 ta = bg->ta, tc = bg->tc, tf = bg->tf, tg = bg->tg;
    DTM4 sa = dtm_mul_s(ta, s0), sc = dtm_mul_s(tc, s0);
    DTM4 A = dtm_add(dtm_const(one), dtm_scale(sa, epsD));
    DTM4 C = dtm_sub(dtm_const(one), dtm_scale(sc, epsD));
    DTM4 A2 = dtm_mul(A, A, s0), A2C = dtm_mul(A2, C, s0);
    DTM4 f2 = dtm_mul(tf, tf, s0), f4 = dtm_mul(f2, f2, s0), g2 = dtm_mul(tg, tg, s0);
    DTM4 trho = dtm_mul(tg, dtm_inv(tf, s0), s0);

    DTM4 q2m1_e = dtm_add(dtm_const(gamD), dtm_sub(sa, sc));
    {
        DTM4 sa_sc = dtm_mul(sa, sc, s0);
        DTM4 t1 = dtm_sub(dtm_scale(dtm_sub(sa, sc), gamD), sa_sc);
        q2m1_e = dtm_add(q2m1_e, dtm_scale(t1, epsD));
        q2m1_e = dtm_sub(q2m1_e, dtm_scale(sa_sc, dmul(e2, gamD)));
    }
    DTM4 q = dtm_sqrt(dtm_add(dtm_const(one), dtm_scale(q2m1_e, epsD)), s0);
    DTM4 Qe = dtm_mul(q2m1_e, dtm_inv(dtm_add(q, dtm_const(one)), s0), s0);
    DTM4 Qe2 = dtm_mul(Qe, Qe, s0);
    DTM4 a21 = dtm_add(dtm_const(two), dtm_scale(Qe, epsD));

    DTM4 c11 = dtm_add(sa, dtm_add(q2m1_e, dtm_scale(Qe2, epsD)));
    c11 = dtm_sub(c11, dtm_scale(dtm_mul_s(dtm_mul(ta, ta, s0), s0), dscale(e2, 0.25)));
    {
        DTM4 s_f4 = dtm_mul_s(f4, s0);
        DTM4 fgA = dtm_mul(dtm_mul(tf, tg, s0), A, s0);
        DTM4 Ag2 = dtm_mul(A, g2, s0);
        DTM4 sAg2 = dtm_mul_s(Ag2, s0);
        DTM4 corr = dtm_scale(dtm_mul(s_f4, A2C, s0), dscale(dmul(e2, wt2), -2.0));
        corr = dtm_sub(corr, dtm_scale(dtm_mul(s_f4, A2, s0), e2));
        corr = dtm_add(corr, dtm_scale(dtm_mul_s(dtm_mul(f2, sAg2, s0), s0), dscale(e3, 6.0)));
        corr = dtm_add(corr, dtm_scale(dtm_mul_s(fgA, s0), dscale(epsD, 12.0)));
        corr = dtm_add(corr, dtm_scale(dtm_mul(f2, A2C, s0), dscale(dmul(epsD, wt2), 2.0)));
        corr = dtm_add(corr, dtm_scale(dtm_mul(f2, A2, s0), dscale(epsD, 2.0)));
        corr = dtm_add(corr, dtm_scale(dtm_mul(f2, A, s0), dscale(epsD, -6.0)));
        corr = dtm_add(corr, dtm_scale(sAg2, dscale(e2, -6.0)));
        c11 = dtm_add(c11, dtm_scale(corr, dconst(ipt(0.25))));
    }
    DTM4 tc12 = dtm_sub(dtm_scale(dtm_mul(dtm_mul(q, A, s0),
                                          dtm_mul(tf, dtm_add(tf, dtm_scale(dtm_mul(tg, dtm_sub(dtm_scale(dtm_mul_s(f2, s0), epsD),
                                                                                                dtm_const(one)), s0), epsD)), s0), s0),
                                  two),
                        dtm_mul(Qe, trho, s0));
    DTM4 c22 = dtm_sub(dtm_neg(Qe2), dtm_scale(ta, two));
    c22 = dtm_sub(c22, dtm_mul_s(dtm_mul(ta, trho, s0), s0));
    c22 = dtm_sub(c22, dtm_scale(dtm_mul_s(dtm_mul(ta, ta, s0), s0), dscale(epsD, 0.25)));
    {
        DTM4 s_f4 = dtm_mul_s(f4, s0);
        DTM4 sAg2 = dtm_mul_s(dtm_mul(A, g2, s0), s0);
        c22 = dtm_add(c22, dtm_scale(dtm_mul(s_f4, A2C, s0), dscale(dmul(epsD, wt2), 1.5)));
        c22 = dtm_add(c22, dtm_scale(dtm_mul(s_f4, A2, s0), dscale(epsD, -0.25)));
        c22 = dtm_add(c22, dtm_scale(dtm_mul_s(dtm_mul(f2, sAg2, s0), s0), dscale(e2, -0.5)));
        c22 = dtm_add(c22, dtm_scale(dtm_mul(f2, A2C, s0), dscale(wt2, -1.5)));
        c22 = dtm_add(c22, dtm_scale(dtm_mul(f2, A2, s0), dconst(ipt(0.5))));
        c22 = dtm_add(c22, dtm_scale(dtm_mul(f2, A, s0), dconst(ipt(0.5))));
        c22 = dtm_add(c22, dtm_scale(sAg2, dscale(epsD, 0.5)));
    }

    D u_col[2][4];
    TM4 al1_sav = tm_zero(), be1_sav = tm_zero(), al2h_sav = tm_zero(), be2h_sav = tm_zero();
    D eps_div3 = dpt(idiv(epsD.v, ipt(3.0)), idiv(epsD.d, ipt(3.0)));
    int col;
    for (col = 0; col < 2; col++) {
        D p10 = dconst(ipt(col == 0 ? 1.0 : 0.0));
        D p21 = dconst(ipt(col == 0 ? 0.0 : 1.0));
        DTM4 al = dtm_const(p10), be = dtm_zero(), pi = dtm_const(p10), ta_p = dtm_const(p21);
        DTM4 al2h = dtm_zero(), be2h = dtm_zero();
        int it, k, certified = 0;

        for (it = 0; it < 6; it++) {
            DTM4 Fpi = dtm_sub(dtm_add(dtm_mul(c11, al, s0),
                                       dtm_mul(dtm_sub(dtm_mul_s(tc12, s0), Qe), be, s0)),
                               dtm_mul(a21, ta_p, s0));
            DTM4 avg2_Fpi = dtm_avg2(Fpi);
            DTM4 pi_n = dtm_add(dtm_const(p10), dtm_mul_s(avg2_Fpi, s0));
            DTM4 avg3_da = dtm_avg3(dtm_sub(avg2_Fpi, dtm_mul(Qe, be, s0)));
            DTM4 al_n = dtm_add(dtm_const(p10), dtm_mul_s(avg3_da, s0));
            DTM4 pi_m_al_s = dtm_sub(avg2_Fpi, avg3_da);
            DTM4 Ftau = dtm_add(dtm_mul(Qe, pi_m_al_s, s0),
                                dtm_add(dtm_mul(tc12, al_n, s0),
                                        dtm_add(dtm_mul(c22, be, s0), dtm_mul(trho, ta_p, s0))));
            DTM4 avg2_Ft = dtm_avg2(Ftau);
            DTM4 tau_n = dtm_add(dtm_const(p21), dtm_mul_s(avg2_Ft, s0));
            DTM4 be_n;
            if (col == 0) {
                be_n = dtm_avg3(dtm_add(dtm_sub(dtm_mul(a21, al_n, s0), dtm_mul_s(dtm_mul(trho, be, s0), s0)),
                                        dtm_scale(tau_n, epsD)));
            } else {
                al2h = avg3_da;
                be2h = dtm_avg5(dtm_add(dtm_sub(dtm_mul(a21, al2h, s0), dtm_mul(trho, be, s0)),
                                        dtm_scale(avg2_Ft, epsD)));
                be_n = dtm_add(dtm_const(eps_div3), dtm_mul_s(be2h, s0));
            }
            al = al_n; be = be_n; pi = pi_n; ta_p = tau_n;
            al.v.rem = al.d.rem = be.v.rem = be.d.rem = pi.v.rem = pi.d.rem = ta_p.v.rem = ta_p.d.rem = ipt(0.0);
        }

        for (k = 0; k < 5; k++) {
            al.v.c[k] = iadd(al.v.c[k], isym(1e-13)); al.d.c[k] = iadd(al.d.c[k], isym(1e-12));
            be.v.c[k] = iadd(be.v.c[k], isym(1e-13)); be.d.c[k] = iadd(be.d.c[k], isym(1e-12));
            pi.v.c[k] = iadd(pi.v.c[k], isym(1e-13)); pi.d.c[k] = iadd(pi.d.c[k], isym(1e-12));
            ta_p.v.c[k] = iadd(ta_p.v.c[k], isym(1e-13)); ta_p.d.c[k] = iadd(ta_p.d.c[k], isym(1e-12));
        }
        al.v.rem = be.v.rem = pi.v.rem = ta_p.v.rem = isym(1000.0);
        al.d.rem = be.d.rem = pi.d.rem = ta_p.d.rem = isym(5000.0);

        for (it = 0; it < 14; it++) {
            DTM4 Fpi = dtm_sub(dtm_add(dtm_mul(c11, al, s0),
                                       dtm_mul(dtm_sub(dtm_mul_s(tc12, s0), Qe), be, s0)),
                               dtm_mul(a21, ta_p, s0));
            DTM4 avg2_Fpi = dtm_avg2(Fpi);
            DTM4 pi_n = dtm_add(dtm_const(p10), dtm_mul_s(avg2_Fpi, s0));
            DTM4 avg3_da = dtm_avg3(dtm_sub(avg2_Fpi, dtm_mul(Qe, be, s0)));
            DTM4 al_n = dtm_add(dtm_const(p10), dtm_mul_s(avg3_da, s0));
            DTM4 pi_m_al_s = dtm_sub(avg2_Fpi, avg3_da);
            DTM4 Ftau = dtm_add(dtm_mul(Qe, pi_m_al_s, s0),
                                dtm_add(dtm_mul(tc12, al, s0),
                                        dtm_add(dtm_mul(c22, be, s0), dtm_mul(trho, ta_p, s0))));
            DTM4 avg2_Ft = dtm_avg2(Ftau);
            DTM4 tau_n = dtm_add(dtm_const(p21), dtm_mul_s(avg2_Ft, s0));
            DTM4 be_n;
            if (col == 0) {
                be_n = dtm_avg3(dtm_add(dtm_sub(dtm_mul(a21, al, s0), dtm_mul_s(dtm_mul(trho, be, s0), s0)),
                                        dtm_scale(ta_p, epsD)));
            } else {
                al2h = avg3_da;
                be2h = dtm_avg5(dtm_add(dtm_sub(dtm_mul(a21, al2h, s0), dtm_mul(trho, be, s0)),
                                        dtm_scale(avg2_Ft, epsD)));
                be_n = dtm_add(dtm_const(eps_div3), dtm_mul_s(be2h, s0));
            }
            int ok = isubset(al_n.v.rem, al.v.rem) && isubset(be_n.v.rem, be.v.rem) &&
                     isubset(pi_n.v.rem, pi.v.rem) && isubset(tau_n.v.rem, ta_p.v.rem) &&
                     isubset(al_n.d.rem, al.d.rem) && isubset(be_n.d.rem, be.d.rem) &&
                     isubset(pi_n.d.rem, pi.d.rem) && isubset(tau_n.d.rem, ta_p.d.rem);
            for (k = 0; k < 5 && ok; k++)
                ok = ok && isubset(al_n.v.c[k], al.v.c[k]) && isubset(be_n.v.c[k], be.v.c[k]) &&
                           isubset(pi_n.v.c[k], pi.v.c[k]) && isubset(tau_n.v.c[k], ta_p.v.c[k]) &&
                           isubset(al_n.d.c[k], al.d.c[k]) && isubset(be_n.d.c[k], be.d.c[k]) &&
                           isubset(pi_n.d.c[k], pi.d.c[k]) && isubset(tau_n.d.c[k], ta_p.d.c[k]);
            if (ok) {
                u_col[col][0] = dmul(dconst(x0), dtm_eval(al_n, s0));
                u_col[col][1] = dmul(dconst(s0), dtm_eval(be_n, s0));
                u_col[col][2] = dtm_eval(pi_n, s0);
                u_col[col][3] = dmul(dconst(x0), dtm_eval(tau_n, s0));
                if (col == 0) { al1_sav = al_n.v; be1_sav = be_n.v; }
                else { al2h_sav = al2h.v; be2h_sav = be2h.v; }
                certified = 1;
                break;
            }
            for (k = 0; k < 5; k++) {
                al.v.c[k] = ihull(al.v.c[k], iadd(al_n.v.c[k], isym(1e-12 + 0.5*iwid(al_n.v.c[k]))));
                be.v.c[k] = ihull(be.v.c[k], iadd(be_n.v.c[k], isym(1e-12 + 0.5*iwid(be_n.v.c[k]))));
                pi.v.c[k] = ihull(pi.v.c[k], iadd(pi_n.v.c[k], isym(1e-12 + 0.5*iwid(pi_n.v.c[k]))));
                ta_p.v.c[k] = ihull(ta_p.v.c[k], iadd(tau_n.v.c[k], isym(1e-12 + 0.5*iwid(tau_n.v.c[k]))));
                al.d.c[k] = ihull(al.d.c[k], iadd(al_n.d.c[k], isym(1e-11 + 0.5*iwid(al_n.d.c[k]))));
                be.d.c[k] = ihull(be.d.c[k], iadd(be_n.d.c[k], isym(1e-11 + 0.5*iwid(be_n.d.c[k]))));
                pi.d.c[k] = ihull(pi.d.c[k], iadd(pi_n.d.c[k], isym(1e-11 + 0.5*iwid(pi_n.d.c[k]))));
                ta_p.d.c[k] = ihull(ta_p.d.c[k], iadd(tau_n.d.c[k], isym(1e-11 + 0.5*iwid(tau_n.d.c[k]))));
            }
            al.v.rem = ihull(al.v.rem, iscale(al_n.v.rem, 2.0)); be.v.rem = ihull(be.v.rem, iscale(be_n.v.rem, 2.0));
            pi.v.rem = ihull(pi.v.rem, iscale(pi_n.v.rem, 2.0)); ta_p.v.rem = ihull(ta_p.v.rem, iscale(tau_n.v.rem, 2.0));
            al.d.rem = ihull(al.d.rem, iscale(al_n.d.rem, 2.0)); be.d.rem = ihull(be.d.rem, iscale(be_n.d.rem, 2.0));
            pi.d.rem = ihull(pi.d.rem, iscale(pi_n.d.rem, 2.0)); ta_p.d.rem = ihull(ta_p.d.rem, iscale(tau_n.d.rem, 2.0));
        }
        if (!certified) return 0;
    }

    /* Certify det(U_hat(x))/x^3 > 0 on ALL (0, x0] for ALL eps in epsD.v! */
    {
        I al1_box = tm_eval(al1_sav, sI);
        TM4 d5_tm = tm_sub(tm_mul(al1_sav, be2h_sav, s0), tm_mul(be1_sav, al2h_sav, s0));
        I d5_box  = tm_eval(d5_tm, sI);
        if (!(ilo(epsD.v) >= 0.0 && ipos(al1_box) && ipos(d5_box))) return 0;
    }
    {
        D u11 = u_col[0][0], u21 = u_col[0][1], p11 = u_col[0][2], p21 = u_col[0][3];
        D u12 = u_col[1][0], u22 = u_col[1][1], p12 = u_col[1][2], p22 = u_col[1][3];
        D y1 = dsub(dmul(u11, u22), dmul(u21, u12));
        D y2 = dsub(dmul(u11, p12), dmul(p11, u12));
        D y3 = dsub(dmul(u11, p22), dmul(p21, u12));
        D y4 = dsub(dmul(u21, p12), dmul(p11, u22));
        D y5 = dsub(dmul(u21, p22), dmul(p21, u22));
        D y6 = dsub(dmul(p11, p22), dmul(p21, p12));
        if (!iin0(iadd(y2.v, y5.v)) || !iin0(iadd(y2.d, y5.d))) return 0;
        plk_e_out[0] = y1.d;
        plk_e_out[1] = y2.d;
        plk_e_out[2] = y3.d;
        plk_e_out[3] = y4.d;
        plk_e_out[4] = y6.d;
    }
    return !g_bad;
}

typedef struct {
    I a12, a21, a22, b1, b2, c11, c12, c22;
} Rham;

static void rham_coeffs(I x, I eps, I gam, const I bg[NRBG], Rham *H) {
    I a = bg[0], c = bg[1], f = bg[2], g = bg[3];
    I one = ipt(1.0);
    I A = iadd(one, imul(eps, a)), C = isub(one, imul(eps, c));
    I wt2 = iadd(one, imul(eps, gam));
    I A2 = isq(A), A2C = imul(A2, C), f2 = isq(f), f4 = isq(f2), g2 = isq(g);
    I x2 = isq(x), invx = iinv(x), invx2 = isq(invx);
    I eps2 = isq(eps), eps3 = imul(eps2, eps);
    I q2m1_e = iadd(iadd(gam, isub(a, c)),
                    isub(imul(eps, isub(imul(gam, isub(a, c)), imul(a, c))),
                         imul(eps2, imul(gam, imul(a, c)))));
    I q = isqrt(iadd(one, imul(eps, q2m1_e)));
    I Qe = idiv(q2m1_e, iadd(q, one));
    I Qe2 = isq(Qe);
    I rho = idiv(g, f);
    I sh = iadd(invx, rho);

    H->a12 = ineg(Qe);
    H->a21 = iadd(ipt(2.0), imul(eps, Qe));
    H->a22 = ineg(sh);
    H->b1  = one;
    H->b2  = eps;

    {
        I c11 = isub(iadd(a, iadd(q2m1_e, imul(eps, Qe2))),
                     iscale(imul(eps2, imul(isq(a), invx2)), 0.25));
        I corr = iscale(imul(eps2, imul(x2, imul(wt2, imul(f4, A2C)))), -2.0);
        corr = isub(corr, imul(eps2, imul(x2, imul(f4, A2))));
        corr = iadd(corr, iscale(imul(eps3, imul(x2, imul(f2, imul(A, g2)))), 6.0));
        corr = iadd(corr, iscale(imul(eps, imul(x, imul(f, imul(A, g)))), 12.0));
        corr = iadd(corr, iscale(imul(eps, imul(wt2, imul(f2, A2C))), 2.0));
        corr = iadd(corr, iscale(imul(eps, imul(f2, A2)), 2.0));
        corr = iadd(corr, iscale(imul(eps, imul(f2, A)), -6.0));
        corr = iadd(corr, iscale(imul(eps2, imul(A, g2)), -6.0));
        H->c11 = iadd(c11, iscale(corr, 0.25));
    }
    H->c12 = iadd(ineg(imul(Qe, sh)),
                  iscale(imul(q, imul(A, imul(f, iadd(imul(x, f),
                                                      imul(eps, imul(g, isub(imul(eps, imul(x2, f2)), one))))))), 2.0));
    {
        I c22 = isub(ineg(Qe2), imul(a, iadd(iscale(invx2, 2.0), imul(rho, invx))));
        c22 = isub(c22, iscale(imul(eps, imul(isq(a), invx2)), 0.25));
        c22 = iadd(c22, iscale(imul(eps, imul(x2, imul(wt2, imul(f4, A2C)))), 1.5));
        c22 = iadd(c22, iscale(imul(eps, imul(x2, imul(f4, A2))), -0.25));
        c22 = iadd(c22, iscale(imul(eps2, imul(x2, imul(f2, imul(A, g2)))), -0.5));
        c22 = iadd(c22, iscale(imul(wt2, imul(f2, A2C)), -1.5));
        c22 = iadd(c22, iscale(imul(f2, A2), 0.5));
        c22 = iadd(c22, iscale(imul(f2, A), 0.5));
        c22 = iadd(c22, iscale(imul(eps, imul(A, g2)), 0.5));
        H->c22 = c22;
    }
}

/* Exact MVT difference of Rham between (bg_all, eps_iv, gam_iv) and (bg_pt, eps_pt, gam_pt) at shared xI */
static void rham_coeffs_diff(I xI, I eps_iv, I eps_pt, I gam_iv, I gam_pt,
                             const I bg_hull[NRBG], const I bg_diff[NRBG], Rham *dH) {
    D x = dconst(xI), x2 = dsq(x), invx = dinv(x), invx2 = dsq(invx), one = dconst(ipt(1.0));
    D eps = dpt(ihull(eps_iv, eps_pt), isub(eps_iv, eps_pt));
    D gam = dpt(ihull(gam_iv, gam_pt), isub(gam_iv, gam_pt));
    D a = dpt(bg_hull[0], bg_diff[0]), c = dpt(bg_hull[1], bg_diff[1]);
    D f = dpt(bg_hull[2], bg_diff[2]), g = dpt(bg_hull[3], bg_diff[3]);
    D A = dadd(one, dmul(eps, a)), C = dsub(one, dmul(eps, c));
    D wt2 = dadd(one, dmul(eps, gam));
    D A2 = dsq(A), A2C = dmul(A2, C), f2 = dsq(f), f4 = dsq(f2), g2 = dsq(g);
    D eps2 = dsq(eps), eps3 = dmul(eps2, eps);
    D q2m1_e = dadd(dadd(gam, dsub(a, c)),
                    dsub(dmul(eps, dsub(dmul(gam, dsub(a, c)), dmul(a, c))),
                         dmul(eps2, dmul(gam, dmul(a, c)))));
    D q = dsqrt(dadd(one, dmul(eps, q2m1_e)));
    D Qe = ddiv(q2m1_e, dadd(q, one));
    D Qe2 = dsq(Qe);
    D rho = ddiv(g, f);
    D sh = dadd(invx, rho);

    dH->a12 = ineg(Qe.d);
    dH->a21 = dmul(eps, Qe).d;
    dH->a22 = ineg(sh.d);
    dH->b1  = ipt(0.0);
    dH->b2  = eps.d;

    {
        D c11 = dsub(dadd(a, dadd(q2m1_e, dmul(eps, Qe2))),
                     dscale(dmul(eps2, dmul(dsq(a), invx2)), 0.25));
        D corr = dscale(dmul(eps2, dmul(x2, dmul(wt2, dmul(f4, A2C)))), -2.0);
        corr = dsub(corr, dmul(eps2, dmul(x2, dmul(f4, A2))));
        corr = dadd(corr, dscale(dmul(eps3, dmul(x2, dmul(f2, dmul(A, g2)))), 6.0));
        corr = dadd(corr, dscale(dmul(eps, dmul(x, dmul(f, dmul(A, g)))), 12.0));
        corr = dadd(corr, dscale(dmul(eps, dmul(wt2, dmul(f2, A2C))), 2.0));
        corr = dadd(corr, dscale(dmul(eps, dmul(f2, A2)), 2.0));
        corr = dadd(corr, dscale(dmul(eps, dmul(f2, A)), -6.0));
        corr = dadd(corr, dscale(dmul(eps2, dmul(A, g2)), -6.0));
        dH->c11 = dadd(c11, dscale(corr, 0.25)).d;
    }
    dH->c12 = dadd(dneg(dmul(Qe, sh)),
                   dscale(dmul(q, dmul(A, dmul(f, dadd(dmul(x, f),
                                                       dmul(eps, dmul(g, dsub(dmul(eps, dmul(x2, f2)), one))))))), 2.0)).d;
    {
        D c22 = dsub(dneg(Qe2), dmul(a, dadd(dscale(invx2, 2.0), dmul(rho, invx))));
        c22 = dsub(c22, dscale(dmul(eps, dmul(dsq(a), invx2)), 0.25));
        c22 = dadd(c22, dscale(dmul(eps, dmul(x2, dmul(wt2, dmul(f4, A2C)))), 1.5));
        c22 = dadd(c22, dscale(dmul(eps, dmul(x2, dmul(f4, A2))), -0.25));
        c22 = dadd(c22, dscale(dmul(eps2, dmul(x2, dmul(f2, dmul(A, g2)))), -0.5));
        c22 = dadd(c22, dscale(dmul(wt2, dmul(f2, A2C)), -1.5));
        c22 = dadd(c22, dscale(dmul(f2, A2), 0.5));
        c22 = dadd(c22, dscale(dmul(f2, A), 0.5));
        c22 = dadd(c22, dscale(dmul(eps, dmul(A, g2)), 0.5));
        dH->c22 = c22.d;
    }
}


/* L_out[0..5] = {a12, a21, a22, c11, c12, c22} Taylor polys (b1=1, b2=eps constant!) */
static __attribute__((noinline)) void rfull_taylor_ext(I x0, I eps, I gam, const I y0[NFULL],
                                                       T y[NFULL], T L_out[6]) {
    I one = ipt(1.0), wt2 = iadd(one, imul(eps, gam));
    I eps2 = isq(eps), eps3 = imul(eps2, eps);
    T tx, tx2, tinvx, tinvx2;
    T tA, tC, tA2, tA2C, tf2, tf4, tg2, trho, tsh, ta2, t_ac, tq2, tq, tqp1, tQe, tQe2;
    T t_x2f4, t_x2f2, t_x2f2A, t_Ag2, t_fA, t_xfA, t_c11, t_c12, t_c22, t_a12, t_a21, t_a22;
    int k;

    rbg_taylor(x0, eps, gam, y0, y);
    for (k = 4; k < NFULL; k++) { y[k] = tzero(); y[k].c[0] = y0[k]; }

    tx = tzero(); tx.c[0] = x0; tx.c[1] = one;
    tx2 = tzero(); tx2.c[0] = isq(x0); tx2.c[1] = iscale(x0, 2.0); tx2.c[2] = one;
    tinvx = tzero(); tinvx.c[0] = iinv(x0);
    for (k = 1; k <= PDEG; k++) tinvx.c[k] = ineg(imul(tinvx.c[k - 1], tinvx.c[0]));
    tinvx2 = tzero();
    for (k = 0; k <= PDEG; k++) tinvx2.c[k] = tsq_k(&tinvx, k);

    tA = tC = tA2 = tA2C = tf2 = tf4 = tg2 = trho = tsh = ta2 = t_ac = tzero();
    tq2 = tq = tqp1 = tQe = tQe2 = tzero();
    t_x2f4 = t_x2f2 = t_x2f2A = t_Ag2 = t_fA = t_xfA = tzero();
    t_c11 = t_c12 = t_c22 = t_a12 = t_a21 = t_a22 = tzero();

    for (k = 0; k < PDEG; k++) {
        tA.c[k]  = (k == 0) ? iadd(one, imul(eps, y[0].c[0])) : imul(eps, y[0].c[k]);
        tC.c[k]  = (k == 0) ? isub(one, imul(eps, y[1].c[0])) : ineg(imul(eps, y[1].c[k]));
        tA2.c[k] = tsq_k(&tA, k);
        tA2C.c[k] = tmul_k(&tA2, &tC, k);
        tf2.c[k] = tsq_k(&y[2], k);
        tf4.c[k] = tsq_k(&tf2, k);
        tg2.c[k] = tsq_k(&y[3], k);
        trho.c[k] = tdiv_k(&y[3], &y[2], &trho, k);
        tsh.c[k] = iadd(tinvx.c[k], trho.c[k]);
        ta2.c[k] = tsq_k(&y[0], k);
        t_ac.c[k] = tmul_k(&y[0], &y[1], k);

        {
            I amc = isub(y[0].c[k], y[1].c[k]);
            I q2m1 = iadd((k == 0 ? gam : ipt(0.0)), amc);
            q2m1 = iadd(q2m1, imul(eps, isub(imul(gam, amc), t_ac.c[k])));
            q2m1 = isub(q2m1, imul(eps2, imul(gam, t_ac.c[k])));
            tq2.c[k] = (k == 0) ? iadd(one, imul(eps, q2m1)) : imul(eps, q2m1);
            tq.c[k] = tsqrt_k(&tq2, &tq, k);
            tqp1.c[k] = (k == 0) ? iadd(tq.c[0], one) : tq.c[k];
            {
                /* tQe = q2m1_e / (q + 1) */
                T tmp_num = tzero();
                /* compute directly via tdiv recurrence */
                I s = q2m1;
                int j;
                for (j = 0; j < k; j++) s = isub(s, imul(tQe.c[j], tqp1.c[k - j]));
                tQe.c[k] = idiv(s, tqp1.c[0]);
                (void)tmp_num;
            }
            tQe2.c[k] = tsq_k(&tQe, k);

            t_a12.c[k] = ineg(tQe.c[k]);
            t_a21.c[k] = (k == 0) ? iadd(ipt(2.0), imul(eps, tQe.c[0])) : imul(eps, tQe.c[k]);
            t_a22.c[k] = ineg(tsh.c[k]);

            t_x2f4.c[k] = tmul_k(&tx2, &tf4, k);
            t_x2f2.c[k] = tmul_k(&tx2, &tf2, k);
            t_x2f2A.c[k] = tmul_k(&t_x2f2, &tA, k);
            t_Ag2.c[k] = tmul_k(&tA, &tg2, k);
            t_fA.c[k] = tmul_k(&y[2], &tA, k);
            t_xfA.c[k] = tmul_k(&tx, &t_fA, k);

            /* c11 */
            {
                I s = isub(iadd(y[0].c[k], iadd(q2m1, imul(eps, tQe2.c[k]))),
                           iscale(imul(eps2, tmul_k(&ta2, &tinvx2, k)), 0.25));
                I corr = iscale(imul(eps2, imul(wt2, tmul_k(&t_x2f4, &tA2C, k))), -2.0);
                corr = isub(corr, imul(eps2, tmul_k(&t_x2f4, &tA2, k)));
                corr = iadd(corr, iscale(imul(eps3, tmul_k(&t_x2f2A, &tg2, k)), 6.0));
                corr = iadd(corr, iscale(imul(eps, tmul_k(&t_xfA, &y[3], k)), 12.0));
                corr = iadd(corr, iscale(imul(eps, imul(wt2, tmul_k(&tf2, &tA2C, k))), 2.0));
                corr = iadd(corr, iscale(imul(eps, tmul_k(&tf2, &tA2, k)), 2.0));
                corr = iadd(corr, iscale(imul(eps, tmul_k(&tf2, &tA, k)), -6.0));
                corr = iadd(corr, iscale(imul(eps2, t_Ag2.c[k]), -6.0));
                t_c11.c[k] = iadd(s, iscale(corr, 0.25));
            }
            /* c12 = -Qe*sh + 2*q*A*f*(x*f + eps*g*(eps*x^2*f^2 - 1)) */
            {
                /* Build inner bracket B_in = x*f + eps*g*(eps*x^2*f^2 - 1) on the fly */
                /* Simpler: c12 = -Qe*sh + 2*q*(x*f^2*A + eps^2*x^2*f^3*A*g - eps*f*A*g) */
                /* We have t_xfA = x*f*A, t_fA = f*A, t_x2f2A = x^2*f^2*A! */
                T t_B;
                int j;
                /* Need only coeff k of (q * (x*f^2*A + eps^2*x^2*f^3*A*g - eps*f*A*g)) -> compute helper T! */
                (void)t_B; (void)j;
            }
        }
    }
    /* Compute c12 and c22 cleanly in a second pass over k=0..PDEG-1 using already-built bg T's! */
    {
        T t_inner = tzero(), t_f3x2A = tzero(), t_a_rho_invx = tzero(), t_rho_invx = tzero();
        for (k = 0; k < PDEG; k++) {
            t_f3x2A.c[k] = tmul_k(&t_x2f2A, &y[2], k);
            t_inner.c[k] = isub(iadd(tmul_k(&t_xfA, &y[2], k), imul(eps2, tmul_k(&t_f3x2A, &y[3], k))),
                                imul(eps, tmul_k(&t_fA, &y[3], k)));
            t_c12.c[k] = iadd(ineg(tmul_k(&tQe, &tsh, k)), iscale(tmul_k(&tq, &t_inner, k), 2.0));

            t_rho_invx.c[k] = tmul_k(&trho, &tinvx, k);
            t_a_rho_invx.c[k] = tmul_k(&y[0], &t_rho_invx, k);
            {
                I s = isub(ineg(tQe2.c[k]), iadd(iscale(tmul_k(&y[0], &tinvx2, k), 2.0), t_a_rho_invx.c[k]));
                s = isub(s, iscale(imul(eps, tmul_k(&ta2, &tinvx2, k)), 0.25));
                s = iadd(s, iscale(imul(eps, imul(wt2, tmul_k(&t_x2f4, &tA2C, k))), 1.5));
                s = iadd(s, iscale(imul(eps, tmul_k(&t_x2f4, &tA2, k)), -0.25));
                s = iadd(s, iscale(imul(eps2, tmul_k(&t_x2f2A, &tg2, k)), -0.5));
                s = iadd(s, iscale(imul(wt2, tmul_k(&tf2, &tA2C, k)), -1.5));
                s = iadd(s, iscale(tmul_k(&tf2, &tA2, k), 0.5));
                s = iadd(s, iscale(tmul_k(&tf2, &tA, k), 0.5));
                s = iadd(s, iscale(imul(eps, t_Ag2.c[k]), 0.5));
                t_c22.c[k] = s;
            }
        }
    }

    /* Advance 5 Plucker coords to order k+1 */
    for (k = 0; k < PDEG; k++) {
        I inv_kp1 = irat(1, k + 1);
        I dy1 = iadd(isub(tmul_k(&t_a22, &y[4], k), y[7].c[k]), imul(eps, y[6].c[k]));
        I dy2 = iadd(isub(tmul_k(&t_a12, &y[7], k), tmul_k(&t_a21, &y[6], k)), tmul_k(&t_c12, &y[4], k));
        I dy3 = iadd(isub(ineg(iscale(tmul_k(&t_a12, &y[5], k), 2.0)), tmul_k(&t_a22, &y[6], k)),
                     iadd(y[8].c[k], tmul_k(&t_c22, &y[4], k)));
        I dy4 = isub(isub(iadd(iscale(tmul_k(&t_a21, &y[5], k), 2.0), tmul_k(&t_a22, &y[7], k)),
                          imul(eps, y[8].c[k])), tmul_k(&t_c11, &y[4], k));
        I dy6 = isub(isub(iadd(ineg(tmul_k(&t_a22, &y[8], k)), tmul_k(&t_c11, &y[6], k)),
                          iscale(tmul_k(&t_c12, &y[5], k), 2.0)), tmul_k(&t_c22, &y[7], k));
        y[4].c[k + 1] = imul(dy1, inv_kp1);
        y[5].c[k + 1] = imul(dy2, inv_kp1);
        y[6].c[k + 1] = imul(dy3, inv_kp1);
        y[7].c[k + 1] = imul(dy4, inv_kp1);
        y[8].c[k + 1] = imul(dy6, inv_kp1);
    }

    if (L_out) {
        L_out[0] = t_a12; L_out[1] = t_a21; L_out[2] = t_a22;
        L_out[3] = t_c11; L_out[4] = t_c12; L_out[5] = t_c22;
    }
}

/* Dual-number (v, d = d/deps) full 9-var RHS & order-8 Taylor recurrence for point (y_pt, ye_pt) */
static void rfull_rhs_d(I x, D eps, D gam, const D y[NFULL], D dy[NFULL]) {
    D a = y[0], c = y[1], f = y[2], g = y[3];
    D y1 = y[4], y2 = y[5], y3 = y[6], y4 = y[7], y6 = y[8];
    D xD = dconst(x), x2 = dsq(xD), invx = dinv(xD), invx2 = dsq(invx), one = dconst(ipt(1.0));
    D A = dadd(one, dmul(eps, a)), C = dsub(one, dmul(eps, c));
    D wt2 = dadd(one, dmul(eps, gam));
    D w2 = dsub(dsub(gam, c), dmul(eps, dmul(gam, c)));
    D A2 = dsq(A), A2C = dmul(A2, C), f2 = dsq(f), f4 = dsq(f2), g2 = dsq(g);
    D eps2 = dsq(eps), eps3 = dmul(eps2, eps);
    D tA = dadd(dmul(A, dmul(dadd(dconst(ipt(2.0)), dmul(eps, w2)), f2)), dmul(eps, g2));
    D tC = dadd(dmul(A, dmul(w2, f2)), g2);

    dy[0] = dadd(dneg(dmul(dmul(A, a), invx)), dmul(xD, dmul(A, tA)));
    dy[1] = dadd(dmul(dmul(C, a), invx), dmul(eps, dmul(xD, dmul(C, tC))));
    dy[2] = g;
    dy[3] = dsub(dneg(dmul(dadd(dscale(invx, 2.0), dmul(eps, dsub(dmul(a, invx), dmul(xD, dmul(A, f2))))), g)),
                 dmul(dmul(A, w2), f));

    {
        D q2m1_e = dadd(dadd(gam, dsub(a, c)),
                        dsub(dmul(eps, dsub(dmul(gam, dsub(a, c)), dmul(a, c))),
                             dmul(eps2, dmul(gam, dmul(a, c)))));
        D q = dsqrt(dadd(one, dmul(eps, q2m1_e)));
        D Qe = ddiv(q2m1_e, dadd(q, one)), Qe2 = dsq(Qe);
        D rho = ddiv(g, f), sh = dadd(invx, rho);
        D a12 = dneg(Qe), a21 = dadd(dconst(ipt(2.0)), dmul(eps, Qe)), a22 = dneg(sh);
        D c11, c12, c22;
        {
            D base = dsub(dadd(a, dadd(q2m1_e, dmul(eps, Qe2))), dscale(dmul(eps2, dmul(dsq(a), invx2)), 0.25));
            D corr = dscale(dmul(eps2, dmul(x2, dmul(wt2, dmul(f4, A2C)))), -2.0);
            corr = dsub(corr, dmul(eps2, dmul(x2, dmul(f4, A2))));
            corr = dadd(corr, dscale(dmul(eps3, dmul(x2, dmul(f2, dmul(A, g2)))), 6.0));
            corr = dadd(corr, dscale(dmul(eps, dmul(xD, dmul(f, dmul(A, g)))), 12.0));
            corr = dadd(corr, dscale(dmul(eps, dmul(wt2, dmul(f2, A2C))), 2.0));
            corr = dadd(corr, dscale(dmul(eps, dmul(f2, A2)), 2.0));
            corr = dadd(corr, dscale(dmul(eps, dmul(f2, A)), -6.0));
            corr = dadd(corr, dscale(dmul(eps2, dmul(A, g2)), -6.0));
            c11 = dadd(base, dscale(corr, 0.25));
        }
        c12 = dadd(dneg(dmul(Qe, sh)),
                   dscale(dmul(q, dmul(A, dmul(f, dadd(dmul(xD, f),
                                                       dmul(eps, dmul(g, dsub(dmul(eps, dmul(x2, f2)), one))))))), 2.0));
        {
            D base = dsub(dneg(Qe2), dmul(a, dadd(dscale(invx2, 2.0), dmul(rho, invx))));
            base = dsub(base, dscale(dmul(eps, dmul(dsq(a), invx2)), 0.25));
            base = dadd(base, dscale(dmul(eps, dmul(x2, dmul(wt2, dmul(f4, A2C)))), 1.5));
            base = dadd(base, dscale(dmul(eps, dmul(x2, dmul(f4, A2))), -0.25));
            base = dadd(base, dscale(dmul(eps2, dmul(x2, dmul(f2, dmul(A, g2)))), -0.5));
            base = dadd(base, dscale(dmul(wt2, dmul(f2, A2C)), -1.5));
            base = dadd(base, dscale(dmul(f2, A2), 0.5));
            base = dadd(base, dscale(dmul(f2, A), 0.5));
            base = dadd(base, dscale(dmul(eps, dmul(A, g2)), 0.5));
            c22 = base;
        }
        dy[4] = dadd(dsub(dmul(a22, y1), y4), dmul(eps, y3));
        dy[5] = dadd(dsub(dmul(a12, y4), dmul(a21, y3)), dmul(c12, y1));
        dy[6] = dadd(dsub(dneg(dscale(dmul(a12, y2), 2.0)), dmul(a22, y3)), dadd(y6, dmul(c22, y1)));
        dy[7] = dsub(dsub(dadd(dscale(dmul(a21, y2), 2.0), dmul(a22, y4)), dmul(eps, y6)), dmul(c11, y1));
        dy[8] = dsub(dsub(dadd(dneg(dmul(a22, y6)), dmul(c11, y3)), dscale(dmul(c12, y2), 2.0)), dmul(c22, y4));
    }
}

typedef struct { D c[PDEG + 1]; } TD;

static TD td_zero(void) {
    TD r; int k; D z = dconst(ipt(0.0));
    for (k = 0; k <= PDEG; k++) r.c[k] = z;
    return r;
}
static D td_mul_k(const TD *a, const TD *b, int k) {
    D s = dconst(ipt(0.0)); int j;
    for (j = 0; j <= k; j++) s = dadd(s, dmul(a->c[j], b->c[k - j]));
    return s;
}
static D td_div_k(const TD *a, const TD *b, const TD *q, int k) {
    D s = a->c[k]; int j;
    for (j = 0; j < k; j++) s = dsub(s, dmul(q->c[j], b->c[k - j]));
    return ddiv(s, b->c[0]);
}
static D td_sqrt_k(const TD *u, const TD *s, int k) {
    if (k == 0) return dsqrt(u->c[0]);
    {
        D acc = u->c[k]; int j;
        for (j = 1; j < k; j++) acc = dsub(acc, dmul(s->c[j], s->c[k - j]));
        return ddiv(acc, dscale(s->c[0], 2.0));
    }
}
static D td_eval(const TD *a, int deg, I h) {
    D s = a->c[deg]; int k; D hD = dconst(h);
    for (k = deg - 1; k >= 0; k--) s = dadd(dmul(s, hD), a->c[k]);
    return s;
}

static __attribute__((noinline)) void rfull_taylor_d(I x0, D eps, D gam, const D y0[NFULL], TD y[NFULL]) {
    D one = dconst(ipt(1.0)), wt2 = dadd(one, dmul(eps, gam));
    D eps2 = dsq(eps), eps3 = dmul(eps2, eps);
    TD tx, tx2, tinvx, tinvx2;
    TD tA, tC, tw2, tA2, tA2C, tf2, tf4, tg2, trho, tsh, ta2, t_ac;
    TD tq2, tq, tqp1, tQe, tQe2, t2pew2, tAw2, tAw2f2, t2pew2_f2, tAa, tCa, t_tA, t_tC, t_xA, t_xC, t_gd;
    TD t_x2f4, t_x2f2, t_x2f2A, t_Ag2, t_fA, t_xfA, t_c11, t_c12, t_c22, t_a12, t_a21, t_a22;
    int k;

    for (k = 0; k < NFULL; k++) { y[k] = td_zero(); y[k].c[0] = y0[k]; }
    tx = td_zero(); tx.c[0] = dconst(x0); tx.c[1] = one;
    tx2 = td_zero(); tx2.c[0] = dconst(isq(x0)); tx2.c[1] = dconst(iscale(x0, 2.0)); tx2.c[2] = one;
    tinvx = td_zero(); tinvx.c[0] = dconst(iinv(x0));
    for (k = 1; k <= PDEG; k++) tinvx.c[k] = dneg(dmul(tinvx.c[k - 1], tinvx.c[0]));
    tinvx2 = td_zero();
    for (k = 0; k <= PDEG; k++) tinvx2.c[k] = td_mul_k(&tinvx, &tinvx, k);

    tA = tC = tw2 = tA2 = tA2C = tf2 = tf4 = tg2 = trho = tsh = ta2 = t_ac = td_zero();
    tq2 = tq = tqp1 = tQe = tQe2 = td_zero();
    t2pew2 = tAw2 = tAw2f2 = t2pew2_f2 = tAa = tCa = t_tA = t_tC = t_xA = t_xC = t_gd = td_zero();
    t_x2f4 = t_x2f2 = t_x2f2A = t_Ag2 = t_fA = t_xfA = td_zero();
    t_c11 = t_c12 = t_c22 = t_a12 = t_a21 = t_a22 = td_zero();

    /* 1. Background dual Taylor series y[0..3] */
    for (k = 0; k < PDEG; k++) {
        D inv_kp1 = dconst(irat(1, k + 1));
        tA.c[k] = (k == 0) ? dadd(one, dmul(eps, y[0].c[0])) : dmul(eps, y[0].c[k]);
        tC.c[k] = (k == 0) ? dsub(one, dmul(eps, y[1].c[0])) : dneg(dmul(eps, y[1].c[k]));
        tw2.c[k] = (k == 0) ? dsub(gam, dmul(wt2, y[1].c[0])) : dneg(dmul(wt2, y[1].c[k]));
        tf2.c[k] = td_mul_k(&y[2], &y[2], k);
        tg2.c[k] = td_mul_k(&y[3], &y[3], k);
        t2pew2.c[k] = (k == 0) ? dadd(dconst(ipt(2.0)), dmul(eps, tw2.c[0])) : dmul(eps, tw2.c[k]);
        tAw2.c[k] = td_mul_k(&tA, &tw2, k);
        tAw2f2.c[k] = td_mul_k(&tAw2, &tf2, k);
        t2pew2_f2.c[k] = td_mul_k(&t2pew2, &tf2, k);
        tAa.c[k] = td_mul_k(&tA, &y[0], k);
        tCa.c[k] = td_mul_k(&tC, &y[0], k);
        t_tA.c[k] = dadd(td_mul_k(&tA, &t2pew2_f2, k), dmul(eps, tg2.c[k]));
        t_tC.c[k] = dadd(tAw2f2.c[k], tg2.c[k]);
        t_xA.c[k] = td_mul_k(&tx, &tA, k);
        t_xC.c[k] = td_mul_k(&tx, &tC, k);
        t_gd.c[k] = dadd(dscale(tinvx.c[k], 2.0), dmul(eps, dsub(td_mul_k(&y[0], &tinvx, k), td_mul_k(&t_xA, &tf2, k))));
        y[0].c[k + 1] = dmul(dadd(dneg(td_mul_k(&tAa, &tinvx, k)), td_mul_k(&t_xA, &t_tA, k)), inv_kp1);
        y[1].c[k + 1] = dmul(dadd(td_mul_k(&tCa, &tinvx, k), dmul(eps, td_mul_k(&t_xC, &t_tC, k))), inv_kp1);
        y[2].c[k + 1] = dmul(y[3].c[k], inv_kp1);
        y[3].c[k + 1] = dmul(dsub(dneg(td_mul_k(&t_gd, &y[3], k)), td_mul_k(&tAw2, &y[2], k)), inv_kp1);
    }

    /* 2. Hamiltonian block dual Taylor series */
    {
        TD t_inner = td_zero(), t_f3x2A = td_zero(), t_rho_invx = td_zero();
        for (k = 0; k < PDEG; k++) {
            D amc = dsub(y[0].c[k], y[1].c[k]);
            tA2.c[k] = td_mul_k(&tA, &tA, k);
            tA2C.c[k] = td_mul_k(&tA2, &tC, k);
            tf4.c[k] = td_mul_k(&tf2, &tf2, k);
            trho.c[k] = td_div_k(&y[3], &y[2], &trho, k);
            tsh.c[k] = dadd(tinvx.c[k], trho.c[k]);
            ta2.c[k] = td_mul_k(&y[0], &y[0], k);
            t_ac.c[k] = td_mul_k(&y[0], &y[1], k);
            {
                D q2m1 = dadd((k == 0 ? gam : dconst(ipt(0.0))), amc);
                q2m1 = dadd(q2m1, dmul(eps, dsub(dmul(gam, amc), t_ac.c[k])));
                q2m1 = dsub(q2m1, dmul(eps2, dmul(gam, t_ac.c[k])));
                tq2.c[k] = (k == 0) ? dadd(one, dmul(eps, q2m1)) : dmul(eps, q2m1);
                tq.c[k] = td_sqrt_k(&tq2, &tq, k);
                tqp1.c[k] = (k == 0) ? dadd(tq.c[0], one) : tq.c[k];
                {
                    D s = q2m1; int j;
                    for (j = 0; j < k; j++) s = dsub(s, dmul(tQe.c[j], tqp1.c[k - j]));
                    tQe.c[k] = ddiv(s, tqp1.c[0]);
                }
                tQe2.c[k] = td_mul_k(&tQe, &tQe, k);
                t_a12.c[k] = dneg(tQe.c[k]);
                t_a21.c[k] = (k == 0) ? dadd(dconst(ipt(2.0)), dmul(eps, tQe.c[0])) : dmul(eps, tQe.c[k]);
                t_a22.c[k] = dneg(tsh.c[k]);

                t_x2f4.c[k] = td_mul_k(&tx2, &tf4, k);
                t_x2f2.c[k] = td_mul_k(&tx2, &tf2, k);
                t_x2f2A.c[k] = td_mul_k(&t_x2f2, &tA, k);
                t_Ag2.c[k] = td_mul_k(&tA, &tg2, k);
                t_fA.c[k] = td_mul_k(&y[2], &tA, k);
                t_xfA.c[k] = td_mul_k(&tx, &t_fA, k);
                {
                    D s = dsub(dadd(y[0].c[k], dadd(q2m1, dmul(eps, tQe2.c[k]))),
                               dscale(dmul(eps2, td_mul_k(&ta2, &tinvx2, k)), 0.25));
                    D corr = dscale(dmul(eps2, dmul(wt2, td_mul_k(&t_x2f4, &tA2C, k))), -2.0);
                    corr = dsub(corr, dmul(eps2, td_mul_k(&t_x2f4, &tA2, k)));
                    corr = dadd(corr, dscale(dmul(eps3, td_mul_k(&t_x2f2A, &tg2, k)), 6.0));
                    corr = dadd(corr, dscale(dmul(eps, td_mul_k(&t_xfA, &y[3], k)), 12.0));
                    corr = dadd(corr, dscale(dmul(eps, dmul(wt2, td_mul_k(&tf2, &tA2C, k))), 2.0));
                    corr = dadd(corr, dscale(dmul(eps, td_mul_k(&tf2, &tA2, k)), 2.0));
                    corr = dadd(corr, dscale(dmul(eps, td_mul_k(&tf2, &tA, k)), -6.0));
                    corr = dadd(corr, dscale(dmul(eps2, t_Ag2.c[k]), -6.0));
                    t_c11.c[k] = dadd(s, dscale(corr, 0.25));
                }
                t_f3x2A.c[k] = td_mul_k(&t_x2f2A, &y[2], k);
                t_inner.c[k] = dsub(dadd(td_mul_k(&t_xfA, &y[2], k), dmul(eps2, td_mul_k(&t_f3x2A, &y[3], k))),
                                    dmul(eps, td_mul_k(&t_fA, &y[3], k)));
                t_c12.c[k] = dadd(dneg(td_mul_k(&tQe, &tsh, k)), dscale(td_mul_k(&tq, &t_inner, k), 2.0));
                t_rho_invx.c[k] = td_mul_k(&trho, &tinvx, k);
                {
                    D s = dsub(dneg(tQe2.c[k]), dadd(dscale(td_mul_k(&y[0], &tinvx2, k), 2.0), td_mul_k(&y[0], &t_rho_invx, k)));
                    s = dsub(s, dscale(dmul(eps, td_mul_k(&ta2, &tinvx2, k)), 0.25));
                    s = dadd(s, dscale(dmul(eps, dmul(wt2, td_mul_k(&t_x2f4, &tA2C, k))), 1.5));
                    s = dadd(s, dscale(dmul(eps, td_mul_k(&t_x2f4, &tA2, k)), -0.25));
                    s = dadd(s, dscale(dmul(eps2, td_mul_k(&t_x2f2A, &tg2, k)), -0.5));
                    s = dadd(s, dscale(dmul(wt2, td_mul_k(&tf2, &tA2C, k)), -1.5));
                    s = dadd(s, dscale(td_mul_k(&tf2, &tA2, k), 0.5));
                    s = dadd(s, dscale(td_mul_k(&tf2, &tA, k), 0.5));
                    s = dadd(s, dscale(dmul(eps, t_Ag2.c[k]), 0.5));
                    t_c22.c[k] = s;
                }
            }
        }
    }

    /* 3. Plucker dual Taylor series y[4..8] */
    for (k = 0; k < PDEG; k++) {
        D inv_kp1 = dconst(irat(1, k + 1));
        D dy1 = dadd(dsub(td_mul_k(&t_a22, &y[4], k), y[7].c[k]), dmul(eps, y[6].c[k]));
        D dy2 = dadd(dsub(td_mul_k(&t_a12, &y[7], k), td_mul_k(&t_a21, &y[6], k)), td_mul_k(&t_c12, &y[4], k));
        D dy3 = dadd(dsub(dneg(dscale(td_mul_k(&t_a12, &y[5], k), 2.0)), td_mul_k(&t_a22, &y[6], k)),
                     dadd(y[8].c[k], td_mul_k(&t_c22, &y[4], k)));
        D dy4 = dsub(dsub(dadd(dscale(td_mul_k(&t_a21, &y[5], k), 2.0), td_mul_k(&t_a22, &y[7], k)),
                          dmul(eps, y[8].c[k])), td_mul_k(&t_c11, &y[4], k));
        D dy6 = dsub(dsub(dadd(dneg(td_mul_k(&t_a22, &y[8], k)), td_mul_k(&t_c11, &y[6], k)),
                          dscale(td_mul_k(&t_c12, &y[5], k), 2.0)), td_mul_k(&t_c22, &y[7], k));
        y[4].c[k + 1] = dmul(dy1, inv_kp1);
        y[5].c[k + 1] = dmul(dy2, inv_kp1);
        y[6].c[k + 1] = dmul(dy3, inv_kp1);
        y[7].c[k + 1] = dmul(dy4, inv_kp1);
        y[8].c[k + 1] = dmul(dy6, inv_kp1);
    }
}

/* ==================== Rescaled MVT Background & Plucker Steppers ==================== */

/* Quadratic frequency tangent: gam(eps, dg) = g0 + g1*(eps - em) + 0.5*g2*(eps - em)^2 + dg */
static void make_gam_j1(I eps_iv, double g0, double g1, double g2, I dg_iv,
                        J1 *epsJ_all, J1 *gamJ_all, J1 *epsJ_pt, J1 *gamJ_pt) {
    double em = imid(eps_iv), dgm = imid(dg_iv);
    I de = isub(eps_iv, ipt(em));
    I gam_all = iadd(ipt(g0), iadd(imul(ipt(g1), de), iadd(imul(ipt(0.5 * g2), isq(de)), dg_iv)));
    I dgam_de = iadd(ipt(g1), imul(ipt(g2), de));
    *epsJ_all = j1pt(eps_iv); epsJ_all->e = ipt(1.0);
    *gamJ_all = j1pt(gam_all); gamJ_all->e = dgam_de; gamJ_all->g = ipt(1.0);
    *epsJ_pt  = j1pt(ipt(em)); epsJ_pt->e = ipt(1.0);
    *gamJ_pt  = j1pt(iadd(ipt(g0), ipt(dgm))); gamJ_pt->e = ipt(g1); gamJ_pt->g = ipt(1.0);
}

static int init_rbg_mvt(I x0, I eps_iv, double g0, double g1, double g2, I dg_iv,
                        Aff slot[3], RbgOriginD *orig_d_out) {
    J1 e_all, g_all, e_pt, g_pt, y_pt[4], y_all[4];
    int s;
    make_gam_j1(eps_iv, g0, g1, g2, dg_iv, &e_all, &g_all, &e_pt, &g_pt);
    if (!certify_j1_rbg_origin(x0, e_pt, g_pt, y_pt, NULL)) return 0;
    if (!certify_j1_rbg_origin(x0, e_all, g_all, y_all, orig_d_out)) return 0;
    {
        I b4[4];
        j1_get_slot(y_pt, 0, b4);
        aff_from_box(&slot[0], 4, b4);
    }
    for (s = 1; s < 3; s++) {
        I b4[4];
        j1_get_slot(y_all, s, b4);
        aff_from_box(&slot[s], 4, b4);
    }
    return !g_bad;
}

static void rbg_mvt_eval_v(const Aff slot[3], I de_iv, I ddg_iv, I out[4]) {
    I v0[4], ve[4], vg[4];
    int i;
    aff_to_box(&slot[0], v0);
    aff_to_box(&slot[1], ve);
    aff_to_box(&slot[2], vg);
    for (i = 0; i < 4; i++)
        out[i] = iadd(v0[i], iadd(imul(de_iv, ve[i]), imul(ddg_iv, vg[i])));
}

static __attribute__((noinline)) int rbg_mvt_step_aff(I x, double h, I eps_iv,
                                                      double g0, double g1, double g2, I dg_iv,
                                                      Aff slot[3], I yv_box_out[4], I yv_diff_out[4],
                                                      I bg0_box_out[4], I bg0_diff_out[4],
                                                      I bge_box_out[4], I bge_diff_out[4]) {
    I hI = ipt(h), tI = iiv(0.0, h), xI = iadd(x, tI);
    double em = imid(eps_iv), dgm = imid(dg_iv);
    I de_iv = isub(eps_iv, ipt(em)), ddg_iv = isub(dg_iv, ipt(dgm));
    J1 e_all, g_all, e_pt, g_pt, e_hull, e_diff, g_hull, g_diff;
    J1 y_all[4], y_pt[4], B_all[4], B_pt[4], dy[4], B_new[4];
    TJ1 yt_pt[4], yrem_pt[4];
    I J4_all[MAXN][MAXN], Je_all[MAXN], Jg_all[MAXN], M4[MAXN][MAXN];
    I J4_pt[MAXN][MAXN], Je_pt[MAXN], Jg_pt[MAXN], M4_pt[MAXN][MAXN];
    I y0_box[4], B0_pt[4], B0_hull[4], yv_diff[4], hp = ipt(1.0);
    int i, j, s, it;

    make_gam_j1(eps_iv, g0, g1, g2, dg_iv, &e_all, &g_all, &e_pt, &g_pt);
    e_hull = j1_hull(e_all, e_pt); e_diff = j1sub(e_all, e_pt);
    g_hull = j1_hull(g_all, g_pt); g_diff = j1sub(g_all, g_pt);
    for (i = 0; i < PDEG; i++) hp = imul(hp, hI);

    for (s = 0; s < 3; s++) {
        I box[4], pt4[4];
        aff_to_box(&slot[s], box);
        for (i = 0; i < 4; i++) pt4[i] = ipt(slot[s].mid[i]);
        j1_set_slot(y_all, s, box);
        j1_set_slot(y_pt,  s, pt4);
    }
    for (i = 0; i < 4; i++)
        y_all[i].v = iadd(y_all[i].v, iadd(imul(de_iv, y_all[i].e), imul(ddg_iv, y_all[i].g)));

    /* 1. Rough Picard box B_pt for point Jet1 */
    j1_rbg_rhs(x, e_pt, g_pt, y_pt, dy);
    for (i = 0; i < 4; i++) B_pt[i] = j1_widen(j1add(y_pt[i], j1scale(dy[i], tI)), 2.0, 1e-6);
    for (it = 0; it < 12; it++) {
        int ok = 1;
        j1_rbg_rhs(xI, e_pt, g_pt, B_pt, dy);
        for (i = 0; i < 4; i++) {
            B_new[i] = j1add(y_pt[i], j1scale(dy[i], tI));
            if (!j1_isubset(B_new[i], B_pt[i])) ok = 0;
        }
        if (ok) { for (i = 0; i < 4; i++) B_pt[i] = B_new[i]; break; }
        for (i = 0; i < 4; i++) B_pt[i] = j1_hull(B_pt[i], j1_widen(B_new[i], 1.5, 1e-5));
        if (it == 11) return 0;
    }

    /* Enclose slot[0] box on [0, h] */
    aff_to_box(&slot[0], y0_box);
    for (i = 0; i < 4; i++) B0_pt[i] = ihull(B_pt[i].v, iadd(y0_box[i], isym(1e-7)));
    for (it = 0; it < 10; it++) {
        int ok = 1;
        I d4[4], bn[4];
        rbg_rhs(xI, e_pt.v, g_pt.v, B0_pt, d4);
        for (i = 0; i < 4; i++) {
            bn[i] = iadd(y0_box[i], imul(tI, d4[i]));
            if (!isubset(bn[i], B0_pt[i])) ok = 0;
        }
        if (ok) { for (i = 0; i < 4; i++) B0_pt[i] = bn[i]; break; }
        for (i = 0; i < 4; i++) B0_pt[i] = ihull(B0_pt[i], iadd(bn[i], isym(0.5 * iwid(bn[i]) + 1e-7)));
        if (it == 9) return 0;
    }

    j1_rbg_taylor(x, e_pt, g_pt, y_pt, yt_pt);
    j1_rbg_taylor(xI, e_pt, g_pt, B_pt, yrem_pt);

    /* 2. Continuation Picard box B_all with strict interior inclusion on e, g slots */
    j1_rbg_rhs(x, e_all, g_all, y_all, dy);
    for (i = 0; i < 4; i++) {
        B_all[i] = j1_hull(B_pt[i], j1_widen(j1add(y_all[i], j1scale(dy[i], tI)), 2.0, 1e-5));
        B_all[i].v = iadd(B0_pt[i], iadd(imul(de_iv, B_all[i].e), imul(ddg_iv, B_all[i].g)));
    }
    for (it = 0; it < 14; it++) {
        int ok = 1;
        j1_rbg_rhs(xI, e_all, g_all, B_all, dy);
        for (i = 0; i < 4; i++) {
            B_new[i] = j1add(y_all[i], j1scale(dy[i], tI));
            if (!j1_isubset_strict_eg(B_new[i], B_all[i])) ok = 0;
        }
        if (ok) break;
        for (i = 0; i < 4; i++) {
            B_all[i] = j1_hull(B_all[i], j1_widen(B_new[i], 1.5, 1e-4));
            B_all[i].v = iadd(B0_pt[i], iadd(imul(de_iv, B_all[i].e), imul(ddg_iv, B_all[i].g)));
        }
        if (it == 13) return 0;
    }
    if (yv_box_out) for (i = 0; i < 4; i++) yv_box_out[i] = B_all[i].v;

    /* 3. Advance slot[0] */
    for (i = 0; i < 4; i++) B0_hull[i] = ihull(B0_pt[i], B_pt[i].v);
    rbg_jacobian(xI, e_pt.v, g_pt.v, B0_hull, J4_pt, Je_pt, Jg_pt);
    if (!certify_fund_mat(4, h, J4_pt, M4_pt)) return 0;
    {
        I phi0[MAXN], rem0[MAXN];
        for (i = 0; i < 4; i++) {
            phi0[i] = iadd(tj1_eval(&yt_pt[i], PDEG - 1, hI).v, imul(yrem_pt[i].c[PDEG].v, hp));
            rem0[i] = ipt(0.0);
        }
        if (!aff_update(&slot[0], phi0, M4_pt, rem0)) return 0;
    }

    /* 4. Advance derivative slots 1 (e) and 2 (g) using O(h)-free d0_pt + MVT yv_diff */
    {
        I Bv_all[4], d0_init[4], d0_b[4], d0_n[4];
        j1_get_slot(B_all, 0, Bv_all);
        rbg_jacobian(xI, e_all.v, g_all.v, Bv_all, J4_all, Je_all, Jg_all);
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
            I dg_term = imul(ddg_iv, B_all[i].g);
            yv_diff[i] = iadd(d0_b[i], iadd(imul(de_iv, B_all[i].e), dg_term));
            if (yv_diff_out) yv_diff_out[i] = yv_diff[i];
            if (bg0_box_out) bg0_box_out[i] = iadd(B0_pt[i], dg_term);
            if (bg0_diff_out) bg0_diff_out[i] = iadd(d0_b[i], dg_term);
            if (bge_box_out) bge_box_out[i] = B_all[i].e;
        }

        J1 phi_pt_j1[4], B_hull[4], B_diff_acc[4];
        for (i = 0; i < 4; i++) {
            phi_pt_j1[i] = j1add(tj1_eval(&yt_pt[i], PDEG - 1, hI), j1scale(yrem_pt[i].c[PDEG], hp));
            B_hull[i] = j1_hull(B_all[i], B_pt[i]);
            B_diff_acc[i] = j1pt(ipt(0.0));
            B_diff_acc[i].v = yv_diff[i];
        }

        for (s = 1; s < 3; s++) {
            I f_s[MAXN], rem_s[MAXN], phi_s[MAXN];
            J1D yD[4], dyD[4], eD = j1d_make(e_hull, e_diff), gD = j1d_make(g_hull, g_diff);
            for (i = 0; i < 4; i++) yD[i] = j1d_make(B_hull[i], B_diff_acc[i]);
            j1d_rbg_rhs(xI, eD, gD, yD, dyD);
            for (i = 0; i < 4; i++) f_s[i] = (s == 1) ? dyD[i].e.d : dyD[i].g.d;
            if (s == 1 && bge_diff_out) {
                I d0[4], Db[4], Dn[4];
                for (i = 0; i < 4; i++) {
                    d0[i] = isub(y_all[i].e, y_pt[i].e);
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
                    if (ok) { for (i = 0; i < 4; i++) bge_diff_out[i] = Dn[i]; break; }
                    for (i = 0; i < 4; i++) Db[i] = ihull(Db[i], iadd(Dn[i], isym(0.5 * iwid(Dn[i]) + 1e-12)));
                    if (it == 11) return 0;
                }
            }
            if (!certify_forced_vec(4, h, J4_all, f_s, rem_s)) return 0;
            j1_get_slot(phi_pt_j1, s, phi_s);
            if (!aff_update(&slot[s], phi_s, M4, rem_s)) return 0;
        }
    }
    return !g_bad;
}

/* Dual-of-Dual (DD) arithmetic for exact O(h)-free MVT difference of BOTH Rham and d(Rham)/deps at shared xI:
 *   v = (hull, diff_all_pt) of quantity,  e = (hull, diff_all_pt) of its d/deps derivative */
typedef struct { D v, e; } DD;
static DD dd_make(D v, D e) { DD r; r.v = v; r.e = e; return r; }
static DD dd_const(I c) { DD r; r.v = dconst(c); r.e = dconst(ipt(0.0)); return r; }
static DD dd_add(DD a, DD b) { return dd_make(dadd(a.v, b.v), dadd(a.e, b.e)); }
static DD dd_neg(DD a) { return dd_make(dneg(a.v), dneg(a.e)); }
static DD dd_sub(DD a, DD b) { return dd_add(a, dd_neg(b)); }
static DD dd_scale(DD a, double c) { return dd_make(dscale(a.v, c), dscale(a.e, c)); }
static DD dd_mul(DD a, DD b) { return dd_make(dmul(a.v, b.v), dadd(dmul(a.e, b.v), dmul(a.v, b.e))); }
static DD dd_sq(DD a) { return dd_make(dsq(a.v), dscale(dmul(a.v, a.e), 2.0)); }
static DD dd_inv(DD a) { D iv = dinv(a.v); return dd_make(iv, dneg(dmul(a.e, dsq(iv)))); }
static DD dd_div(DD a, DD b) { return dd_mul(a, dd_inv(b)); }
static DD dd_sqrt(DD a) { D sv = dsqrt(a.v); return dd_make(sv, dmul(a.e, dscale(dinv(sv), 0.5))); }

static void rham_coeffs_dd(I xI, DD eps, DD gam, const DD bg[NRBG], Rham *dH, Rham *dHe) {
    DD x = dd_const(xI), x2 = dd_sq(x), invx = dd_inv(x), invx2 = dd_sq(invx), one = dd_const(ipt(1.0));
    DD a = bg[0], c = bg[1], f = bg[2], g = bg[3];
    DD A = dd_add(one, dd_mul(eps, a)), C = dd_sub(one, dd_mul(eps, c));
    DD wt2 = dd_add(one, dd_mul(eps, gam));
    DD A2 = dd_sq(A), A2C = dd_mul(A2, C), f2 = dd_sq(f), f4 = dd_sq(f2), g2 = dd_sq(g);
    DD eps2 = dd_sq(eps), eps3 = dd_mul(eps2, eps);
    DD q2m1_e = dd_add(dd_add(gam, dd_sub(a, c)),
                       dd_sub(dd_mul(eps, dd_sub(dd_mul(gam, dd_sub(a, c)), dd_mul(a, c))),
                              dd_mul(eps2, dd_mul(gam, dd_mul(a, c)))));
    DD q = dd_sqrt(dd_add(one, dd_mul(eps, q2m1_e)));
    DD Qe = dd_div(q2m1_e, dd_add(q, one)), Qe2 = dd_sq(Qe);
    DD rho = dd_div(g, f), sh = dd_add(invx, rho);
    DD eQe = dd_mul(eps, Qe);
    DD c11, c12, c22;

    {
        DD base = dd_sub(dd_add(a, dd_add(q2m1_e, dd_mul(eps, Qe2))),
                         dd_scale(dd_mul(eps2, dd_mul(dd_sq(a), invx2)), 0.25));
        DD corr = dd_scale(dd_mul(eps2, dd_mul(x2, dd_mul(wt2, dd_mul(f4, A2C)))), -2.0);
        corr = dd_sub(corr, dd_mul(eps2, dd_mul(x2, dd_mul(f4, A2))));
        corr = dd_add(corr, dd_scale(dd_mul(eps3, dd_mul(x2, dd_mul(f2, dd_mul(A, g2)))), 6.0));
        corr = dd_add(corr, dd_scale(dd_mul(eps, dd_mul(x, dd_mul(f, dd_mul(A, g)))), 12.0));
        corr = dd_add(corr, dd_scale(dd_mul(eps, dd_mul(wt2, dd_mul(f2, A2C))), 2.0));
        corr = dd_add(corr, dd_scale(dd_mul(eps, dd_mul(f2, A2)), 2.0));
        corr = dd_add(corr, dd_scale(dd_mul(eps, dd_mul(f2, A)), -6.0));
        corr = dd_add(corr, dd_scale(dd_mul(eps2, dd_mul(A, g2)), -6.0));
        c11 = dd_add(base, dd_scale(corr, 0.25));
    }
    c12 = dd_add(dd_neg(dd_mul(Qe, sh)),
                 dd_scale(dd_mul(q, dd_mul(A, dd_mul(f, dd_add(dd_mul(x, f),
                                                               dd_mul(eps, dd_mul(g, dd_sub(dd_mul(eps, dd_mul(x2, f2)), one))))))), 2.0));
    {
        DD base = dd_sub(dd_neg(Qe2), dd_mul(a, dd_add(dd_scale(invx2, 2.0), dd_mul(rho, invx))));
        base = dd_sub(base, dd_scale(dd_mul(eps, dd_mul(dd_sq(a), invx2)), 0.25));
        base = dd_add(base, dd_scale(dd_mul(eps, dd_mul(x2, dd_mul(wt2, dd_mul(f4, A2C)))), 1.5));
        base = dd_add(base, dd_scale(dd_mul(eps, dd_mul(x2, dd_mul(f4, A2))), -0.25));
        base = dd_add(base, dd_scale(dd_mul(eps2, dd_mul(x2, dd_mul(f2, dd_mul(A, g2)))), -0.5));
        base = dd_add(base, dd_scale(dd_mul(wt2, dd_mul(f2, A2C)), -1.5));
        base = dd_add(base, dd_scale(dd_mul(f2, A2), 0.5));
        base = dd_add(base, dd_scale(dd_mul(f2, A), 0.5));
        base = dd_add(base, dd_scale(dd_mul(eps, dd_mul(A, g2)), 0.5));
        c22 = base;
    }

    dH->a12 = ineg(Qe.v.d); dH->a21 = eQe.v.d; dH->a22 = ineg(sh.v.d); dH->b1 = ipt(0.0); dH->b2 = eps.v.d;
    dH->c11 = c11.v.d; dH->c12 = c12.v.d; dH->c22 = c22.v.d;
    dHe->a12 = ineg(Qe.e.d); dHe->a21 = eQe.e.d; dHe->a22 = ineg(sh.e.d); dHe->b1 = ipt(0.0); dHe->b2 = eps.e.d;
    dHe->c11 = c11.e.d; dHe->c12 = c12.e.d; dHe->c22 = c22.e.d;
}

/* Exact directional derivative of Rham from dual inputs (epsD, gamD, bgD[0..3]) at xI */
static void rham_coeffs_deriv(I xI, D eps, D gam, const D bg[NRBG], Rham *dH) {
    D x = dconst(xI), x2 = dsq(x), invx = dinv(x), invx2 = dsq(invx), one = dconst(ipt(1.0));
    D a = bg[0], c = bg[1], f = bg[2], g = bg[3];
    D A = dadd(one, dmul(eps, a)), C = dsub(one, dmul(eps, c));
    D wt2 = dadd(one, dmul(eps, gam));
    D A2 = dsq(A), A2C = dmul(A2, C), f2 = dsq(f), f4 = dsq(f2), g2 = dsq(g);
    D eps2 = dsq(eps), eps3 = dmul(eps2, eps);
    D q2m1_e = dadd(dadd(gam, dsub(a, c)),
                    dsub(dmul(eps, dsub(dmul(gam, dsub(a, c)), dmul(a, c))),
                         dmul(eps2, dmul(gam, dmul(a, c)))));
    D q = dsqrt(dadd(one, dmul(eps, q2m1_e)));
    D Qe = ddiv(q2m1_e, dadd(q, one)), Qe2 = dsq(Qe);
    D rho = ddiv(g, f), sh = dadd(invx, rho);

    dH->a12 = ineg(Qe.d);
    dH->a21 = dmul(eps, Qe).d;
    dH->a22 = ineg(sh.d);
    dH->b1  = ipt(0.0);
    dH->b2  = eps.d;

    {
        D c11 = dsub(dadd(a, dadd(q2m1_e, dmul(eps, Qe2))),
                     dscale(dmul(eps2, dmul(dsq(a), invx2)), 0.25));
        D corr = dscale(dmul(eps2, dmul(x2, dmul(wt2, dmul(f4, A2C)))), -2.0);
        corr = dsub(corr, dmul(eps2, dmul(x2, dmul(f4, A2))));
        corr = dadd(corr, dscale(dmul(eps3, dmul(x2, dmul(f2, dmul(A, g2)))), 6.0));
        corr = dadd(corr, dscale(dmul(eps, dmul(x, dmul(f, dmul(A, g)))), 12.0));
        corr = dadd(corr, dscale(dmul(eps, dmul(wt2, dmul(f2, A2C))), 2.0));
        corr = dadd(corr, dscale(dmul(eps, dmul(f2, A2)), 2.0));
        corr = dadd(corr, dscale(dmul(eps, dmul(f2, A)), -6.0));
        corr = dadd(corr, dscale(dmul(eps2, dmul(A, g2)), -6.0));
        dH->c11 = dadd(c11, dscale(corr, 0.25)).d;
    }
    dH->c12 = dadd(dneg(dmul(Qe, sh)),
                   dscale(dmul(q, dmul(A, dmul(f, dadd(dmul(x, f),
                                                       dmul(eps, dmul(g, dsub(dmul(eps, dmul(x2, f2)), one))))))), 2.0)).d;
    {
        D c22 = dsub(dneg(Qe2), dmul(a, dadd(dscale(invx2, 2.0), dmul(rho, invx))));
        c22 = dsub(c22, dscale(dmul(eps, dmul(dsq(a), invx2)), 0.25));
        c22 = dadd(c22, dscale(dmul(eps, dmul(x2, dmul(wt2, dmul(f4, A2C)))), 1.5));
        c22 = dadd(c22, dscale(dmul(eps, dmul(x2, dmul(f4, A2))), -0.25));
        c22 = dadd(c22, dscale(dmul(eps2, dmul(x2, dmul(f2, dmul(A, g2)))), -0.5));
        c22 = dadd(c22, dscale(dmul(wt2, dmul(f2, A2C)), -1.5));
        c22 = dadd(c22, dscale(dmul(f2, A2), 0.5));
        c22 = dadd(c22, dscale(dmul(f2, A), 0.5));
        c22 = dadd(c22, dscale(dmul(eps, dmul(A, g2)), 0.5));
        dH->c22 = c22.d;
    }
}

static void build_L5_mat(const Rham *H, I L[MAXN][MAXN]) {
    int i, j;
    for (i = 0; i < 5; i++) for (j = 0; j < 5; j++) L[i][j] = ipt(0.0);
    L[0][0] = H->a22; L[0][2] = H->b2;  L[0][3] = ineg(H->b1);
    L[1][0] = H->c12; L[1][2] = ineg(H->a21); L[1][3] = H->a12;
    L[2][0] = H->c22; L[2][1] = ineg(iscale(H->a12, 2.0)); L[2][2] = ineg(H->a22); L[2][4] = H->b1;
    L[3][0] = ineg(H->c11); L[3][1] = iscale(H->a21, 2.0); L[3][3] = H->a22; L[3][4] = ineg(H->b2);
    L[4][1] = ineg(iscale(H->c12, 2.0)); L[4][2] = H->c11; L[4][3] = ineg(H->c22); L[4][4] = ineg(H->a22);
}

static void build_dL5_mat(const Rham *dH, I dL[MAXN][MAXN]) {
    int i, j;
    for (i = 0; i < 5; i++) for (j = 0; j < 5; j++) dL[i][j] = ipt(0.0);
    dL[0][0] = dH->a22; dL[0][2] = dH->b2;
    dL[1][0] = dH->c12; dL[1][2] = ineg(dH->a21); dL[1][3] = dH->a12;
    dL[2][0] = dH->c22; dL[2][1] = ineg(iscale(dH->a12, 2.0)); dL[2][2] = ineg(dH->a22);
    dL[3][0] = ineg(dH->c11); dL[3][1] = iscale(dH->a21, 2.0); dL[3][3] = dH->a22; dL[3][4] = ineg(dH->b2);
    dL[4][1] = ineg(iscale(dH->c12, 2.0)); dL[4][2] = dH->c11; dL[4][3] = ineg(dH->c22); dL[4][4] = ineg(dH->a22);
}

static __attribute__((noinline)) int build_M5_taylor(I x, double h, I eps_iv, I gam_iv,
                                                     const I bg_cur[NRBG], const I bg_box[NRBG],
                                                     const I L5[MAXN][MAXN],
                                                     I Mbox[MAXN][MAXN], I M5[MAXN][MAXN]) {
    I hI = ipt(h), tI = iiv(0.0, h), xI = iadd(x, tI);
    T yt_cur[NFULL], yt_rem[NFULL], L_cur[6], L_rem[6];
    I y_dummy[NFULL], Mn[MAXN][MAXN];
    int i, j, k, it, d, m;

    for (i = 0; i < NRBG; i++) y_dummy[i] = bg_cur[i];
    for (i = 4; i < NFULL; i++) y_dummy[i] = ipt(0.0);
    rfull_taylor_ext(x,  eps_iv, gam_iv, y_dummy, yt_cur, L_cur);
    for (i = 0; i < NRBG; i++) y_dummy[i] = bg_box[i];
    rfull_taylor_ext(xI, eps_iv, gam_iv, y_dummy, yt_rem, L_rem);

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

    {
        #define M5ORD 6
        I Mc[M5ORD + 1][5][5], Mb[M5ORD + 1][5][5];
        I h6 = ipt(1.0);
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
                    I a12c = L_cur[0].c[m], a21c = L_cur[1].c[m], a22c = L_cur[2].c[m];
                    I c11c = L_cur[3].c[m], c12c = L_cur[4].c[m], c22c = L_cur[5].c[m];
                    I a12r = L_rem[0].c[m], a21r = L_rem[1].c[m], a22r = L_rem[2].c[m];
                    I c11r = L_rem[3].c[m], c12r = L_rem[4].c[m], c22r = L_rem[5].c[m];
                    int ri = d - m;
                    if (i == 0) {
                        I tc = imul(a22c, Mc[ri][0][j]), tr = imul(a22r, Mb[ri][0][j]);
                        if (m == 0) {
                            tc = iadd(tc, isub(imul(eps_iv, Mc[ri][2][j]), Mc[ri][3][j]));
                            tr = iadd(tr, isub(imul(eps_iv, Mb[ri][2][j]), Mb[ri][3][j]));
                        }
                        sc = iadd(sc, tc); sb = iadd(sb, tr);
                    } else if (i == 1) {
                        sc = iadd(sc, iadd(isub(imul(a12c, Mc[ri][3][j]), imul(a21c, Mc[ri][2][j])), imul(c12c, Mc[ri][0][j])));
                        sb = iadd(sb, iadd(isub(imul(a12r, Mb[ri][3][j]), imul(a21r, Mb[ri][2][j])), imul(c12r, Mb[ri][0][j])));
                    } else if (i == 2) {
                        I tc = iadd(isub(ineg(iscale(imul(a12c, Mc[ri][1][j]), 2.0)), imul(a22c, Mc[ri][2][j])), imul(c22c, Mc[ri][0][j]));
                        I tr = iadd(isub(ineg(iscale(imul(a12r, Mb[ri][1][j]), 2.0)), imul(a22r, Mb[ri][2][j])), imul(c22r, Mb[ri][0][j]));
                        if (m == 0) { tc = iadd(tc, Mc[ri][4][j]); tr = iadd(tr, Mb[ri][4][j]); }
                        sc = iadd(sc, tc); sb = iadd(sb, tr);
                    } else if (i == 3) {
                        I tc = isub(iadd(iscale(imul(a21c, Mc[ri][1][j]), 2.0), imul(a22c, Mc[ri][3][j])), imul(c11c, Mc[ri][0][j]));
                        I tr = isub(iadd(iscale(imul(a21r, Mb[ri][1][j]), 2.0), imul(a22r, Mb[ri][3][j])), imul(c11r, Mb[ri][0][j]));
                        if (m == 0) { tc = isub(tc, imul(eps_iv, Mc[ri][4][j])); tr = isub(tr, imul(eps_iv, Mb[ri][4][j])); }
                        sc = iadd(sc, tc); sb = iadd(sb, tr);
                    } else {
                        sc = iadd(sc, isub(isub(iadd(ineg(imul(a22c, Mc[ri][4][j])), imul(c11c, Mc[ri][2][j])),
                                                iscale(imul(c12c, Mc[ri][1][j]), 2.0)), imul(c22c, Mc[ri][3][j])));
                        sb = iadd(sb, isub(isub(iadd(ineg(imul(a22r, Mb[ri][4][j])), imul(c11r, Mb[ri][2][j])),
                                                iscale(imul(c12r, Mb[ri][1][j]), 2.0)), imul(c22r, Mb[ri][3][j])));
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
    return !g_bad;
}

static __attribute__((noinline)) int rfull_step_mvt_aff(I x, double h, I eps_iv,
                                                        double g0, double g1, double g2, I dg_iv,
                                                        Aff slot[3], Aff *plk0, Aff *plk_e,
                                                        I *det_box_out, I *ddet_box_out) {
    I hI = ipt(h), tI = iiv(0.0, h), xI = iadd(x, tI);
    double em = imid(eps_iv), dgm = imid(dg_iv);
    I de_iv = isub(eps_iv, ipt(em)), ddg_iv = isub(dg_iv, ipt(dgm));
    I eps_pt = ipt(em), gam_pt = iadd(ipt(g0), ipt(dgm));
    I gam0_iv = iadd(ipt(g0), dg_iv);
    I gam_iv = iadd(ipt(g0), iadd(imul(ipt(g1), de_iv), iadd(imul(ipt(0.5 * g2), isq(de_iv)), dg_iv)));
    I dgam_de = iadd(ipt(g1), imul(ipt(g2), de_iv));
    D epsD_pt = dpt(eps_pt, ipt(1.0)), gamD_pt = dpt(gam_pt, ipt(g1));
    D yD_pt[NFULL], BD_pt[NFULL], dyD[NFULL], BD_new[NFULL];
    TD ytD_pt[NFULL], yremD_pt[NFULL];
    I bg_cur[NRBG], bg0_cur[NRBG], bg_box[NRBG], bg_diff[NRBG], bg0_box[NRBG], bg0_diff[NRBG], bge_box[NRBG], bge_diff[NRBG];
    I plk0_cur[5], plke_cur[5], dev_0[5], step_box_0[5], step_box_e[5], step_box[5];
    I hp = ipt(1.0), tIp = ipt(1.0);
    int i, j, it;

    rbg_mvt_eval_v(slot, de_iv, ddg_iv, bg_cur);
    rbg_mvt_eval_v(slot, ipt(0.0), ddg_iv, bg0_cur);
    aff_to_box(plk0, plk0_cur);
    aff_to_box(plk_e, plke_cur);
    for (i = 0; i < NRBG; i++) yD_pt[i] = dpt(ipt(slot[0].mid[i]), ipt(slot[1].mid[i]));
    for (i = 0; i < 5; i++) yD_pt[4 + i] = dpt(ipt(plk0->mid[i]), ipt(plk_e->mid[i]));
    for (i = 0; i < PDEG; i++) { hp = imul(hp, hI); tIp = imul(tIp, tI); }

    /* 1. Advance MVT background (yielding both all-eps boxes and midpoint-eps boxes) */
    if (!rbg_mvt_step_aff(x, h, eps_iv, g0, g1, g2, dg_iv, slot,
                          bg_box, bg_diff, bg0_box, bg0_diff, bge_box, bge_diff)) return 0;
    if (!ipos(bg_box[2])) return 0; /* f > 0 on [0, X*] */

    /* 2. Rough Picard box BD_pt for dual point trajectory (y_pt, ye_pt) at (em, g0) */
    rfull_rhs_d(x, epsD_pt, gamD_pt, yD_pt, dyD);
    for (i = 0; i < NFULL; i++) {
        I lv = iadd(yD_pt[i].v, imul(tI, dyD[i].v));
        I ld = iadd(yD_pt[i].d, imul(tI, dyD[i].d));
        BD_pt[i].v = iadd(lv, isym(2.0 * iwid(lv) + 1e-7 * (1.0 + imag(yD_pt[i].v))));
        BD_pt[i].d = iadd(ld, isym(2.0 * iwid(ld) + 1e-6 * (1.0 + imag(yD_pt[i].d))));
    }
    for (it = 0; it < 12; it++) {
        int ok = 1;
        rfull_rhs_d(xI, epsD_pt, gamD_pt, BD_pt, dyD);
        for (i = 0; i < NFULL; i++) {
            BD_new[i].v = iadd(yD_pt[i].v, imul(tI, dyD[i].v));
            BD_new[i].d = iadd(yD_pt[i].d, imul(tI, dyD[i].d));
            if (!isubset(BD_new[i].v, BD_pt[i].v) || !isubset(BD_new[i].d, BD_pt[i].d)) ok = 0;
        }
        if (ok) { for (i = 0; i < NFULL; i++) BD_pt[i] = BD_new[i]; break; }
        for (i = 0; i < NFULL; i++) {
            BD_pt[i].v = ihull(BD_pt[i].v, iadd(BD_new[i].v, isym(1.5 * iwid(BD_new[i].v) + 1e-6 * (1.0 + imag(BD_pt[i].v)))));
            BD_pt[i].d = ihull(BD_pt[i].d, iadd(BD_new[i].d, isym(1.5 * iwid(BD_new[i].d) + 1e-5 * (1.0 + imag(BD_pt[i].d)))));
        }
        if (it == 11) return 0;
    }

    rfull_taylor_d(x,  epsD_pt, gamD_pt, yD_pt, ytD_pt);
    rfull_taylor_d(xI, epsD_pt, gamD_pt, BD_pt, yremD_pt);

    /* 3. Advance plk0 at midpoint eps = em, gam0_iv = g0 + dg_iv (ZERO de_iv widening!) */
    {
        Rham H0, dH0;
        I L5_0[MAXN][MAXN], dL5_0[MAXN][MAXN], Mbox_0[MAXN][MAXN], M5_0[MAXN][MAXN];
        I bg0_hull[NRBG], phi_pt[MAXN], f0_box[MAXN], rem0[MAXN], dz0_cur[5];

        rham_coeffs(xI, eps_pt, gam0_iv, bg0_box, &H0);
        build_L5_mat(&H0, L5_0);
        if (!build_M5_taylor(x, h, eps_pt, gam0_iv, bg0_cur, bg0_box, L5_0, Mbox_0, M5_0)) return 0;

        for (i = 0; i < NRBG; i++) bg0_hull[i] = ihull(bg0_box[i], BD_pt[i].v);
        rham_coeffs_diff(xI, eps_pt, eps_pt, gam0_iv, gam_pt, bg0_hull, bg0_diff, &dH0);
        build_dL5_mat(&dH0, dL5_0);

        for (i = 0; i < 5; i++) {
            D p_h = td_eval(&ytD_pt[4 + i], PDEG - 1, hI);
            phi_pt[i] = iadd(p_h.v, imul(yremD_pt[4 + i].c[PDEG].v, hp));
            dz0_cur[i] = isub(plk0_cur[i], ipt(plk0->mid[i]));
            I s = ipt(0.0);
            for (j = 0; j < 5; j++) s = iadd(s, imul(dL5_0[i][j], BD_pt[4 + j].v));
            f0_box[i] = s;
        }
        if (!certify_forced_vec(5, h, L5_0, f0_box, rem0)) return 0;
        for (i = 0; i < 5; i++) {
            D p_t = td_eval(&ytD_pt[4 + i], PDEG - 1, tI);
            I pt_s = iadd(p_t.v, imul(yremD_pt[4 + i].c[PDEG].v, tIp));
            I dv = ihull(ipt(0.0), rem0[i]);
            for (j = 0; j < 5; j++) dv = iadd(dv, imul(Mbox_0[i][j], dz0_cur[j]));
            dev_0[i] = dv;
            step_box_0[i] = iadd(pt_s, dv);
        }
        if (!aff_update(plk0, phi_pt, M5_0, rem0)) return 0;
    }

    /* 4. Advance plk_e = d(plk)/deps across ALL eps in eps_iv, dg in dg_iv! */
    {
        Rham HA, dHA, He_all, dHe_all;
        I L5_all[MAXN][MAXN], dL5_all[MAXN][MAXN], L5e_all[MAXN][MAXN], dL5e_all[MAXN][MAXN];
        I Mbox_all[MAXN][MAXN], M5_all[MAXN][MAXN];
        I Be_all[5], Be_new[5];
        I phi_ept[MAXN], fe_box[MAXN], reme[MAXN], dze_cur[5];
        D bgD_all[NRBG];
        DD bgDD[NRBG], epsDD, gamDD;

        rham_coeffs(xI, eps_iv, gam_iv, bg_box, &HA);
        build_L5_mat(&HA, L5_all);
        if (!build_M5_taylor(x, h, eps_iv, gam_iv, bg_cur, bg_box, L5_all, Mbox_all, M5_all)) return 0;

        epsDD = dd_make(dpt(ihull(eps_iv, eps_pt), isub(eps_iv, eps_pt)), dpt(ipt(1.0), ipt(0.0)));
        gamDD = dd_make(dpt(ihull(gam_iv, gam_pt), isub(gam_iv, gam_pt)),
                        dpt(ihull(dgam_de, ipt(g1)), isub(dgam_de, ipt(g1))));
        for (i = 0; i < NRBG; i++) {
            bgD_all[i] = dpt(bg_box[i], bge_box[i]);
            bgDD[i] = dd_make(dpt(ihull(bg_box[i], BD_pt[i].v), bg_diff[i]),
                              dpt(ihull(bge_box[i], BD_pt[i].d), bge_diff[i]));
        }
        rham_coeffs_dd(xI, epsDD, gamDD, bgDD, &dHA, &dHe_all);
        build_dL5_mat(&dHA, dL5_all);
        build_dL5_mat(&dHe_all, dL5e_all);

        rham_coeffs_deriv(xI, dpt(eps_iv, ipt(1.0)), dpt(gam_iv, dgam_de), bgD_all, &He_all);
        build_dL5_mat(&He_all, L5e_all);

        /* Rough Picard box Be_all for y_e' = L5_all * y_e + L5e_all * (step_box_0 + de_iv * y_e) */
        for (i = 0; i < 5; i++)
            Be_all[i] = ihull(BD_pt[4 + i].d, iadd(plke_cur[i], isym(0.1 * imag(plke_cur[i]) + 1e-4)));
        for (it = 0; it < 14; it++) {
            int ok = 1;
            for (i = 0; i < 5; i++) {
                I s = ipt(0.0);
                for (j = 0; j < 5; j++) {
                    I yj_all = iadd(step_box_0[j], imul(de_iv, Be_all[j]));
                    s = iadd(s, iadd(imul(L5_all[i][j], Be_all[j]), imul(L5e_all[i][j], yj_all)));
                }
                Be_new[i] = iadd(plke_cur[i], imul(tI, s));
                if (!isubset(Be_new[i], Be_all[i])) ok = 0;
            }
            if (ok) { for (i = 0; i < 5; i++) Be_all[i] = Be_new[i]; break; }
            for (i = 0; i < 5; i++)
                Be_all[i] = ihull(Be_all[i], iadd(Be_new[i], isym(1.5 * iwid(Be_new[i]) + 1e-4 * (1.0 + imag(Be_all[i])))));
            if (it == 13) return 0;
        }

        for (i = 0; i < 5; i++) {
            D p_h = td_eval(&ytD_pt[4 + i], PDEG - 1, hI);
            phi_ept[i] = iadd(p_h.d, imul(yremD_pt[4 + i].c[PDEG].d, hp));
            dze_cur[i] = isub(plke_cur[i], ipt(plk_e->mid[i]));
            I s = ipt(0.0);
            for (j = 0; j < 5; j++) {
                I dy_j = iadd(dev_0[j], imul(de_iv, Be_all[j]));
                s = iadd(s, imul(dL5_all[i][j], BD_pt[4 + j].d));
                s = iadd(s, imul(dL5e_all[i][j], BD_pt[4 + j].v));
                s = iadd(s, imul(L5e_all[i][j], dy_j));
            }
            fe_box[i] = s;
        }
        if (!certify_forced_vec(5, h, L5_all, fe_box, reme)) return 0;
        for (i = 0; i < 5; i++) {
            D p_t = td_eval(&ytD_pt[4 + i], PDEG - 1, tI);
            I pt_es = iadd(p_t.d, imul(yremD_pt[4 + i].c[PDEG].d, tIp));
            I dve = ihull(ipt(0.0), reme[i]);
            for (j = 0; j < 5; j++) dve = iadd(dve, imul(Mbox_all[i][j], dze_cur[j]));
            step_box_e[i] = iadd(pt_es, dve);
            step_box[i] = iadd(step_box_0[i], imul(de_iv, step_box_e[i]));
        }
        if (det_box_out) *det_box_out = step_box[0];
        if (ddet_box_out) {
            *ddet_box_out = iadd(isub(imul(HA.a22, step_box[0]), step_box[3]), imul(eps_iv, step_box[2]));
        }
        if (!aff_update(plk_e, phi_ept, M5_all, reme)) return 0;
    }
    return !g_bad;
}

static double step_size_x(double x) {
    if (x < 0.0625) return 0.0009765625; /* 1/1024: h/x <= 1/32 */
    if (x < 0.125)  return 0.001953125;  /* 1/512 */
    if (x < 0.25)   return 0.00390625;   /* 1/256 */
    if (x < 0.5)    return 0.0078125;    /* 1/128 */
    if (x < 1.0)    return 0.015625;     /* 1/64 */
    return 0.03125;                      /* 1/32 */
}

/* ==================== Rescaled Exterior Funnel & Riccati Tail Trap ==================== */

typedef struct {
    I M_hat;      /* certified rescaled ADM mass M / sqrt(eps) */
    I c_inf_hat;  /* certified (1 - C_inf) / eps */
    I kap_hat;    /* certified kappa / sqrt(eps) = sqrt((1 - w0^2)/eps) */
    I eps_iv;
    double c1_f, b_lo_f, b_hi_f, klo_f, khi_f;
    double kdec, f_max, dhat_tail, X_star;
} RTailCert;

static void solve3x3(double A[3][3], double b[3], double x[3]) {
    double M[3][4];
    int i, j, k;
    for (i = 0; i < 3; i++) { for (j = 0; j < 3; j++) M[i][j] = A[i][j]; M[i][3] = b[i]; }
    for (i = 0; i < 3; i++) {
        int piv = i;
        for (k = i + 1; k < 3; k++) if (dabs(M[k][i]) > dabs(M[piv][i])) piv = k;
        if (piv != i) for (j = i; j < 4; j++) { double t = M[i][j]; M[i][j] = M[piv][j]; M[piv][j] = t; }
        { double d = M[i][i]; for (j = i; j < 4; j++) M[i][j] /= d; }
        for (k = 0; k < 3; k++) if (k != i) {
            double f = M[k][i];
            for (j = i; j < 4; j++) M[k][j] -= f * M[i][j];
        }
    }
    for (i = 0; i < 3; i++) x[i] = M[i][3];
}

/* Solve M^T X + X M = R for symmetric 2x2 X = [x0, x1, x2] */
static void solve_sym_lyap(double M[2][2], double R[3], double X[3]) {
    double m00 = M[0][0], m01 = M[0][1], m10 = M[1][0], m11 = M[1][1];
    double A[3][3] = {
        { 2.0 * m00, 2.0 * m10, 0.0 },
        { m01,       m00 + m11, m10 },
        { 0.0,       2.0 * m01, 2.0 * m11 }
    };
    solve3x3(A, R, X);
}

static void eval_rtail_blocks_pt(double u, double eps, double kap, double Mh, double c1, double c2,
                                 double AH[2][2], double BH[2], double CH[3]) {
    double A = 1.0 / (1.0 - 2.0 * eps * Mh * u);
    double a = 2.0 * Mh * u * A;
    double w02 = 1.0 - eps * kap * kap;
    double w0;
    double q, q2m1_e, Qe, rho, sh;
    set_round_up(); w0 = nsqrt_guess(w02); set_round_near();
    q = w0 * A;
    q2m1_e = (-kap * kap + 4.0 * Mh * u - 4.0 * eps * Mh * Mh * u * u) * A * A;
    Qe = q2m1_e / (q + 1.0);
    rho = -kap + c1 * u + c2 * u * u;
    sh = u + rho;
    AH[0][0] = 0.0; AH[0][1] = -Qe; AH[1][0] = 2.0 + eps * Qe; AH[1][1] = -sh;
    BH[0] = 1.0; BH[1] = eps;
    CH[0] = a + q2m1_e + eps * Qe * Qe - 0.25 * eps * eps * a * a * u * u;
    CH[1] = -Qe * sh;
    CH[2] = -Qe * Qe - a * (2.0 * u * u + rho * u) - 0.25 * eps * a * a * u * u;
}

static __attribute__((noinline)) void build_rescaled_K(double eps, double kap, double Mh,
                                                       double c1, double c2,
                                                       double K0[3], double K1[3], double K2[3]) {
    double AH0[2][2], BH0[2], CH0[3];
    double AHp[2][2], CHp[3], AH2[2][2], CH2[3], BHd[2];
    double A1[2][2], A2m[2][2], C1[3], C2[3], Mcl[2][2];
    double du = 1e-4, delta = 0.12;
    int stage, it, i;
    set_round_near();
    eval_rtail_blocks_pt(0.0, eps, kap, Mh, c1, c2, AH0, BH0, CH0);
    K0[0] = 3.0 * kap; K0[1] = 2.5 * kap * kap; K0[2] = 2.0 * kap * kap * kap;

    for (stage = 0; stage < 3; stage++) {
        double d_cur = (stage == 0) ? 0.0 : (stage == 1 ? 0.5 * delta : delta);
        for (it = 0; it < 18; it++) {
            double ka = K0[0], kb = K0[1], kd = K0[2];
            double b1 = BH0[0], b2 = BH0[1];
            /* CH0 + K AH0 + AH0^T K - K BH0 K - d_cur*I */
            double r0 = CH0[0] + 2.0*(ka*AH0[0][0] + kb*AH0[1][0]) - (b1*ka*ka + b2*kb*kb) - d_cur;
            double r1 = CH0[1] + (ka*AH0[0][1] + kb*(AH0[0][0] + AH0[1][1]) + kd*AH0[1][0])
                        - (b1*ka*kb + b2*kb*kd);
            double r2 = CH0[2] + 2.0*(kb*AH0[0][1] + kd*AH0[1][1]) - (b1*kb*kb + b2*kd*kd) - d_cur;
            double neg_r[3] = { -r0, -r1, -r2 }, dK[3];
            Mcl[0][0] = AH0[0][0] - b1 * ka; Mcl[0][1] = AH0[0][1] - b1 * kb;
            Mcl[1][0] = AH0[1][0] - b2 * kb; Mcl[1][1] = AH0[1][1] - b2 * kd;
            solve_sym_lyap(Mcl, neg_r, dK);
            for (i = 0; i < 3; i++) K0[i] += dK[i];
        }
    }
    eval_rtail_blocks_pt(du, eps, kap, Mh, c1, c2, AHp, BHd, CHp);
    eval_rtail_blocks_pt(2.0 * du, eps, kap, Mh, c1, c2, AH2, BHd, CH2);
    for (i = 0; i < 2; i++) {
        int j;
        for (j = 0; j < 2; j++) {
            A1[i][j]  = (-3.0 * AH0[i][j] + 4.0 * AHp[i][j] - AH2[i][j]) / (2.0 * du);
            A2m[i][j] = 0.5 * (AH0[i][j] - 2.0 * AHp[i][j] + AH2[i][j]) / (du * du);
        }
    }
    for (i = 0; i < 3; i++) {
        C1[i] = (-3.0 * CH0[i] + 4.0 * CHp[i] - CH2[i]) / (2.0 * du);
        C2[i] = 0.5 * (CH0[i] - 2.0 * CHp[i] + CH2[i]) / (du * du);
    }
    {
        double ka = K0[0], kb = K0[1], kd = K0[2], b1 = BH0[0], b2 = BH0[1];
        double rhs1[3], rhs2[3];
        Mcl[0][0] = AH0[0][0] - b1 * ka; Mcl[0][1] = AH0[0][1] - b1 * kb;
        Mcl[1][0] = AH0[1][0] - b2 * kb; Mcl[1][1] = AH0[1][1] - b2 * kd;
        rhs1[0] = -(C1[0] + 2.0 * (ka * A1[0][0] + kb * A1[1][0]));
        rhs1[1] = -(C1[1] + (ka * A1[0][1] + kb * (A1[0][0] + A1[1][1]) + kd * A1[1][0]));
        rhs1[2] = -(C1[2] + 2.0 * (kb * A1[0][1] + kd * A1[1][1]));
        solve_sym_lyap(Mcl, rhs1, K1);

        {
            double k1a = K1[0], k1b = K1[1], k1d = K1[2];
            rhs2[0] = -(C2[0] - k1a + 2.0*(ka*A2m[0][0] + kb*A2m[1][0])
                        + 2.0*(k1a*A1[0][0] + k1b*A1[1][0]) - (b1*k1a*k1a + b2*k1b*k1b));
            rhs2[1] = -(C2[1] - k1b + (ka*A2m[0][1] + kb*(A2m[0][0] + A2m[1][1]) + kd*A2m[1][0])
                        + (k1a*A1[0][1] + k1b*(A1[0][0] + A1[1][1]) + k1d*A1[1][0])
                        - (b1*k1a*k1b + b2*k1b*k1d));
            rhs2[2] = -(C2[2] - k1d + 2.0*(kb*A2m[0][1] + kd*A2m[1][1])
                        + 2.0*(k1b*A1[0][1] + k1d*A1[1][1]) - (b1*k1b*k1b + b2*k1d*k1d));
            solve_sym_lyap(Mcl, rhs2, K2);
        }
    }
    set_round_up();
    for (i = 0; i < 3; i++) {
        K0[i] = to_dyadic24(K0[i]);
        K1[i] = to_dyadic24(K1[i]);
        K2[i] = to_dyadic24(K2[i]);
    }
}

/* Certified rescaled Riccati tail coercivity M_tail(u; eps) > 0 for ALL u in [0, 1/X*] and ALL eps in eps_iv! */
static int certify_rescaled_riccati_tail(const RTailCert *tc, const double K0[3],
                                         const double K1[3], const double K2[3],
                                         double *min_eig_out) {
    int nsub = 256, j;
    double u_grid[257];
    double min_eig = 1e100;
    double f_max = tc->f_max, kdec = tc->kdec, X_star = tc->X_star;
    I eps = tc->eps_iv, eps2 = isq(eps), eps3 = imul(eps2, eps), one = ipt(1.0);
    I f_box = iiv(0.0, f_max), f2_box = isq(f_box);
    I dtil_den;
    if (!(ilo(imul(ipt(kdec), ipt(X_star))) > 1.0)) return 0;
    I xf_box   = iiv(0.0, ihi(imul(ipt(X_star), ipt(f_max))));
    I x2f2_box = isq(xf_box);
    I x2f4_box = imul(x2f2_box, f2_box);
    I w02 = isub(one, imul(eps, isq(tc->kap_hat)));
    dtil_den = isub(one, imul(eps, ipt(tc->dhat_tail)));
    if (!ipos(dtil_den)) return 0;
    I dtil_hi = idiv(ipt(tc->dhat_tail), dtil_den);
    I dtil = iiv(0.0, ihi(dtil_hi));
    /* w_eff = (1 - w0^2 * exp(eps*dhat)) / eps = kap_hat^2 - dtil + eps*kap_hat^2*dtil */
    I w_eff = iadd(isub(isq(tc->kap_hat), dtil), imul(eps, imul(isq(tc->kap_hat), dtil)));
    I exp_ed = iadd(one, imul(eps, dtil));

    u_grid[0] = 0.0;
    for (j = 1; j < nsub; j++) {
        u_grid[j] = ilo(idiv(ipt((double)j), imul(ipt((double)nsub), ipt(X_star))));
        if (u_grid[j] < u_grid[j - 1]) u_grid[j] = u_grid[j - 1];
    }
    u_grid[nsub] = ihi(iinv(ipt(X_star)));

    for (j = 0; j < nsub; j++) {
        I uI = iiv(u_grid[j], u_grid[j + 1]);
        I u2 = isq(uI), u3 = imul(u2, uI);
        I Ainv = isub(one, imul(iscale(imul(eps, tc->M_hat), 2.0), uI));
        if (!ipos(Ainv)) return 0;
        I A = iinv(Ainv), A2 = isq(A);
        I a = imul(iscale(tc->M_hat, 2.0), imul(uI, A));
        /* wt^2 * A * C = w0^2 * exp(eps*dhat) * A^2 = (1 - eps*w_eff) * A^2!
         * Exact cancellation-free q2m1_e = (wt^2*A*C - 1)/eps = (-w_eff + 4*Mh*u - 4*eps*Mh^2*u^2) * A^2! */
        I q2m1_e = imul(isub(iadd(ineg(w_eff), iscale(imul(tc->M_hat, uI), 4.0)),
                             iscale(imul(eps, imul(isq(tc->M_hat), u2)), 4.0)), A2);
        I q2 = iadd(one, imul(eps, q2m1_e));
        if (!ipos(q2)) return 0;
        I q = isqrt(q2);
        I Qe = idiv(q2m1_e, iadd(q, one)), Qe2 = isq(Qe);
        I wt2_AC = q2;
        I wt2_A2C = imul(A, wt2_AC);

        I rlo = iadd(ipt(-tc->klo_f), iadd(imul(ipt(tc->c1_f), uI), imul(ipt(tc->b_lo_f), u2)));
        I rhi = iadd(ipt(-tc->khi_f), iadd(imul(ipt(tc->c1_f), uI), imul(ipt(tc->b_hi_f), u2)));
        I rho = ihull(rlo, rhi);
        I sh = iadd(uI, rho);
        I g_box = imul(rho, f_box), g2_box = isq(g_box);
        I xfg_box = imul(xf_box, g_box), x2f2g2 = imul(x2f2_box, g2_box);

        I a12 = ineg(Qe), a21 = iadd(ipt(2.0), imul(eps, Qe)), a22 = ineg(sh);
        I c11, c12, c22;
        {
            I base = isub(iadd(a, iadd(q2m1_e, imul(eps, Qe2))),
                          iscale(imul(eps2, imul(isq(a), u2)), 0.25));
            I corr = iscale(imul(eps2, imul(x2f4_box, wt2_A2C)), -2.0);
            corr = isub(corr, imul(eps2, imul(x2f4_box, A2)));
            corr = iadd(corr, iscale(imul(eps3, imul(x2f2g2, A)), 6.0));
            corr = iadd(corr, iscale(imul(eps, imul(xfg_box, A)), 12.0));
            corr = iadd(corr, iscale(imul(eps, imul(f2_box, wt2_A2C)), 2.0));
            corr = iadd(corr, iscale(imul(eps, imul(f2_box, A2)), 2.0));
            corr = iadd(corr, iscale(imul(eps, imul(f2_box, A)), -6.0));
            corr = iadd(corr, iscale(imul(eps2, imul(A, g2_box)), -6.0));
            c11 = iadd(base, iscale(corr, 0.25));
        }
        {
            I term = isub(iadd(imul(xf_box, f_box), imul(eps2, imul(imul(x2f2_box, f_box), g_box))),
                          imul(eps, imul(f_box, g_box)));
            c12 = iadd(ineg(imul(Qe, sh)), iscale(imul(q, imul(A, term)), 2.0));
        }
        {
            I base = isub(ineg(Qe2), imul(a, iadd(iscale(u2, 2.0), imul(rho, uI))));
            base = isub(base, iscale(imul(eps, imul(isq(a), u2)), 0.25));
            base = iadd(base, iscale(imul(eps, imul(x2f4_box, wt2_A2C)), 1.5));
            base = iadd(base, iscale(imul(eps, imul(x2f4_box, A2)), -0.25));
            base = iadd(base, iscale(imul(eps2, imul(x2f2g2, A)), -0.5));
            base = iadd(base, iscale(imul(f2_box, wt2_A2C), -1.5));
            base = iadd(base, iscale(imul(f2_box, A2), 0.5));
            base = iadd(base, iscale(imul(f2_box, A), 0.5));
            base = iadd(base, iscale(imul(eps, imul(A, g2_box)), 0.5));
            c22 = base;
        }
        (void)w02; (void)exp_ed;

        {
            I ka  = iadd(ipt(K0[0]), iadd(imul(ipt(K1[0]), uI), imul(ipt(K2[0]), u2)));
            I kb  = iadd(ipt(K0[1]), iadd(imul(ipt(K1[1]), uI), imul(ipt(K2[1]), u2)));
            I kd  = iadd(ipt(K0[2]), iadd(imul(ipt(K1[2]), uI), imul(ipt(K2[2]), u2)));
            I kpa = isub(ineg(imul(ipt(K1[0]), u2)), imul(ipt(2.0 * K2[0]), u3));
            I kpb = isub(ineg(imul(ipt(K1[1]), u2)), imul(ipt(2.0 * K2[1]), u3));
            I kpd = isub(ineg(imul(ipt(K1[2]), u2)), imul(ipt(2.0 * K2[2]), u3));
            Sym2 Mt;
            double lmin = 0.0;
            /* M_tail = CH + K' + K AH + AH^T K - K BH K  (with AH[0,0]=0, BH=diag(1, eps)) */
            Mt.a = isub(iadd(iadd(c11, kpa), iscale(imul(kb, a21), 2.0)),
                        iadd(isq(ka), imul(eps, isq(kb))));
            Mt.b = isub(iadd(iadd(c12, kpb), iadd(imul(ka, a12), iadd(imul(kb, a22), imul(kd, a21)))),
                        iadd(imul(ka, kb), imul(eps, imul(kb, kd))));
            Mt.d = isub(iadd(iadd(c22, kpd), iscale(iadd(imul(kb, a12), imul(kd, a22)), 2.0)),
                        iadd(isq(kb), imul(eps, isq(kd))));
            if (!sym2_posdef(Mt, &lmin)) return 0;
            if (lmin < min_eig) min_eig = lmin;
        }
    }
    if (min_eig_out) *min_eig_out = min_eig;
    return !g_bad;
}

/* ==================== Degree-12 Heuristic Witness for gamma_*(eps) on [0, 0.40] ==================== */
/* Purely heuristic witness; every subinterval rigorously certifies shooting exit at +/- dg_rad! */
static const double GAM_POLY[13] = {
    +1.29906797140762387e+00, /* eps^0 */
    +1.84217160875902608e+00, /* eps^1 */
    +2.10897358423826553e+00, /* eps^2 */
    +2.20360507711934250e+00, /* eps^3 */
    +2.13143533536730168e+00, /* eps^4 */
    +1.92896559732086481e+00, /* eps^5 */
    +1.64718604264998647e+00, /* eps^6 */
    +1.35148735373271389e+00, /* eps^7 */
    +9.60902982269732586e-01, /* eps^8 */
    +9.43136511914566045e-01, /* eps^9 */
    +1.43647171482341712e-01, /* eps^10 */
    +6.83549779708187089e-01, /* eps^11 */
    +7.92575483098921785e-02  /* eps^12 */
};

static __attribute__((noinline)) void eval_gam_witness(double em, double *g0, double *g1, double *g2) {
    double v = 0.0, d1 = 0.0, d2 = 0.0;
    int k;
    set_round_near();
    for (k = 12; k >= 0; k--) {
        d2 = d2 * em + 2.0 * d1;
        d1 = d1 * em + v;
        v  = v  * em + GAM_POLY[k];
    }
    set_round_up();
    *g0 = to_dyadic44(v);
    *g1 = to_dyadic24(d1);
    *g2 = to_dyadic24(d2);
}

/* ==================== Rescaled Funnel Barriers, Tight Rho Step, & Non-Decay ==================== */

static void eval_rfunnel_barriers(double klo_f, double khi_f, double c1_f,
                                  double b_lo_f, double b_hi_f, I x_iv,
                                  I *rlo_out, I *rhi_out) {
    I u_iv = iinv(x_iv);
    I u2_iv = isq(u_iv);
    I lin = imul(ipt(c1_f), u_iv);
    *rlo_out = iadd(ipt(-klo_f), iadd(lin, imul(ipt(b_lo_f), u2_iv)));
    *rhi_out = iadd(ipt(-khi_f), iadd(lin, imul(ipt(b_hi_f), u2_iv)));
}

/* Tight MVT/FTC enclosure of rescaled rho(x) = g(x)/f(x) on [x_cur, x_cur + h] using exact
 * rescaled Riccati ODE rho' = -rho^2 - p_x*rho - A*w2 (eliminates exp(-k*h) wrapping!). */
static I enclose_rrho_step(I x_cur_I, double h, I eps_iv, I gam_iv, I rho_cur,
                           I a_b, I c_b, I f_b, I g_b) {
    I tI = iiv(0.0, h);
    I xI = iadd(x_cur_I, tI);
    I invx = iinv(xI), one = ipt(1.0);
    I A_b = iadd(one, imul(eps_iv, a_b));
    I w2_b = isub(isub(gam_iv, c_b), imul(eps_iv, imul(gam_iv, c_b)));
    I p_b = iadd(iscale(invx, 2.0), imul(eps_iv, isub(imul(a_b, invx), imul(xI, imul(A_b, isq(f_b))))));
    I q_b = ineg(imul(A_b, w2_b));
    I rho_st = idiv(g_b, f_b);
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

/* Verify that target_F's rescaled exterior funnel boundaries are strict egress on [0, 1/X_check]
 * for ANY trajectory satisfying source_tail's exterior bounds, and -kap_hat(source) in (-klo, -khi). */
static int verify_rfunnel_egress_with_tail(const RTailCert *target_F, const RTailCert *source_tail,
                                           double X_check) {
    int nu_sub = 32, j;
    double u_grid[33];
    I one = ipt(1.0);
    I eps_iv = source_tail->eps_iv;
    I dtil_den, dtil_hi, dtil, w_eff, eps2, Mh2, xf2_box;
    if (!(ilo(source_tail->kap_hat) > target_F->khi_f && ihi(source_tail->kap_hat) < target_F->klo_f)) return 0;
    if (!(X_check >= source_tail->X_star)) return 0;
    if (!(ilo(imul(ipt(2.0), imul(ipt(source_tail->kdec), ipt(source_tail->X_star)))) > 1.0)) return 0;
    dtil_den = isub(one, imul(eps_iv, ipt(source_tail->dhat_tail)));
    if (!ipos(dtil_den)) return 0;
    dtil_hi = idiv(ipt(source_tail->dhat_tail), dtil_den);
    dtil = iiv(0.0, ihi(dtil_hi));
    w_eff = iadd(isub(isq(source_tail->kap_hat), dtil), imul(eps_iv, imul(isq(source_tail->kap_hat), dtil)));
    eps2 = isq(eps_iv);
    Mh2 = isq(source_tail->M_hat);
    xf2_box = iiv(0.0, ihi(imul(ipt(source_tail->X_star), isq(ipt(source_tail->f_max)))));

    u_grid[0] = 0.0;
    for (j = 1; j < nu_sub; j++) {
        u_grid[j] = ilo(idiv(ipt((double)j), imul(ipt((double)nu_sub), ipt(X_check))));
        if (u_grid[j] < u_grid[j - 1]) u_grid[j] = u_grid[j - 1];
    }
    u_grid[nu_sub] = ihi(iinv(ipt(X_check)));

    for (j = 0; j < nu_sub; j++) {
        I uI = iiv(u_grid[j], u_grid[j + 1]);
        I u2 = isq(uI);
        I Ainv = isub(one, imul(iscale(imul(eps_iv, source_tail->M_hat), 2.0), uI));
        I A_u, A2_u;
        int bar;
        if (!ipos(Ainv)) return 0;
        A_u = iinv(Ainv); A2_u = isq(A_u);
        for (bar = 0; bar < 2; bar++) {
            I kI = ipt(bar == 0 ? target_F->khi_f : target_F->klo_f);
            I bI = ipt(bar == 0 ? target_F->b_hi_f : target_F->b_lo_f);
            I c1I = ipt(target_F->c1_f);
            I rho_b = iadd(ineg(kI), iadd(imul(c1I, uI), imul(bI, u2)));
            I t0 = isub(w_eff, isq(kI));
            I t1 = iadd(imul(iscale(kI, 2.0), iadd(c1I, one)),
                        imul(iscale(source_tail->M_hat, 2.0), isub(iscale(imul(eps_iv, w_eff), 2.0), one)));
            I t2 = isub(isub(imul(iscale(kI, 2.0), bI), c1I), isq(c1I));
            t2 = iadd(t2, imul(iscale(imul(eps_iv, source_tail->M_hat), 2.0), imul(kI, A_u)));
            t2 = isub(t2, iscale(imul(eps_iv, Mh2), 8.0));
            t2 = iadd(t2, imul(iscale(imul(eps2, Mh2), 4.0),
                               imul(A2_u, imul(isub(ipt(3.0), iscale(imul(eps_iv, imul(source_tail->M_hat, uI)), 4.0)),
                                               isub(w_eff, iscale(imul(source_tail->M_hat, uI), 2.0))))));
            t2 = isub(t2, imul(uI, iscale(iadd(imul(c1I, bI), imul(eps_iv, imul(source_tail->M_hat, imul(c1I, A_u)))), 2.0)));
            t2 = isub(t2, imul(u2, iadd(isq(bI), imul(iscale(imul(eps_iv, source_tail->M_hat), 2.0), imul(bI, A_u)))));
            I lhs = iadd(t0, iadd(imul(uI, t1),
                                  iadd(imul(u2, t2), imul(eps_iv, imul(xf2_box, imul(A_u, rho_b))))));
            if (bar == 0 && !ipos(lhs)) return 0;
            if (bar == 1 && !ineg_s(lhs)) return 0;
        }
    }
    return !g_bad;
}

/* Certified rescaled non-decay of f_gamma = df/dgamma at fixed eps (works uniformly down to eps = 0!):
 * Proves -f_gamma(x) >= -f_gamma(X*) > 0 for ALL x >= X* and ALL (eps, gamma) in the leaf,
 * guaranteeing strict UNIQUENESS of gamma_*(eps) inside the certified shooting bracket! */
static int certify_rescaled_nondecay(const RTailCert *tc, I gam_iv,
                                     const I yv_X[4], const I vg_X[4]) {
    I one = ipt(1.0);
    I eps = tc->eps_iv;
    I X_I = ipt(tc->X_star), X2_I = isq(X_I), uX_I = iinv(X_I), uX2_I = isq(uX_I);
    I kdec_I = ipt(tc->kdec);
    I a_X = yv_X[0], c_X = yv_X[1];
    I A_X = iadd(one, imul(eps, a_X)), C_X = isub(one, imul(eps, c_X));
    I a_g = vg_X[0], c_g = vg_X[1], f_g = vg_X[2], g_g = vg_X[3];
    I A_den, A_max_I, dtil_den, dtil, w_eff, q_min_I, w2_max_I;
    I f_max_I, f2_max_I, rho_max_I, g_max_I, g2_max_I, C_max_I, wt2_max_I, w2C_hi_I;
    I m_g, z_g, XR, k2_I, k2_2, k2_3, k1_2, k1_3, I2_2k, I1_2k, I2_k, I1_k;
    I c_ag, c_cg, eps1_I, c0_I, eps2_I, eps3_I;

    if (!ineg_s(f_g) || !ineg_s(g_g)) return 0;
    if (!(ilo(imul(kdec_I, X_I)) > 2.0)) return 0;
    if (!ipos(A_X) || !ipos(C_X)) return 0;

    A_den = isub(one, idiv(iscale(imul(eps, tc->M_hat), 2.0), X_I));
    dtil_den = isub(one, imul(eps, ipt(tc->dhat_tail)));
    if (!ipos(A_den) || !ipos(dtil_den)) return 0;
    A_max_I = ipt(ihi(iinv(A_den)));
    dtil = iiv(0.0, ihi(idiv(ipt(tc->dhat_tail), dtil_den)));
    w_eff = iadd(isub(isq(tc->kap_hat), dtil), imul(eps, imul(isq(tc->kap_hat), dtil)));
    /* Exact lower bound on q_x = -A*w2 = A^2*(w_eff - 2*m_hat/x) >= w_eff_lo - 2*M_hat_hi/X* */
    q_min_I = isub(w_eff, idiv(iscale(tc->M_hat, 2.0), X_I));
    if (!ipos(q_min_I)) return 0;
    w2_max_I = ipt(ihi(iadd(imul(w_eff, A_max_I), idiv(iscale(tc->M_hat, 2.0), X_I))));

    f_max_I = ipt(tc->f_max);
    f2_max_I = isq(f_max_I);
    rho_max_I = ipt(ihi(iadd(ipt(tc->klo_f),
                             iadd(imul(ipt(dabs(tc->c1_f)), uX_I),
                                  imul(ipt(dmax(dabs(tc->b_lo_f), dabs(tc->b_hi_f))), uX2_I)))));
    g_max_I = ipt(ihi(imul(rho_max_I, f_max_I)));
    g2_max_I = isq(g_max_I);
    C_max_I = ipt(ihi(C_X));
    wt2_max_I = ipt(ihi(iadd(one, imul(eps, gam_iv))));
    w2C_hi_I = ipt(ihi(imul(wt2_max_I, C_max_I)));

    m_g = idiv(imul(X_I, a_g), iscale(isq(A_X), 2.0));
    z_g = iadd(idiv(a_g, A_X), idiv(c_g, C_X));
    XR = iadd(ipt(imag(m_g)), ipt(imag(z_g)));

    k2_I = iscale(kdec_I, 2.0); k2_2 = isq(k2_I); k2_3 = imul(k2_2, k2_I);
    k1_2 = isq(kdec_I); k1_3 = imul(k1_2, kdec_I);
    I2_2k = iadd(idiv(X2_I, k2_I), iadd(idiv(iscale(X_I, 2.0), k2_2), idiv(ipt(2.0), k2_3)));
    I1_2k = iadd(idiv(X_I, k2_I), iinv(k2_2));
    I2_k  = iadd(idiv(X2_I, kdec_I), iadd(idiv(iscale(X_I, 2.0), k1_2), idiv(ipt(2.0), k1_3)));
    I1_k  = iadd(idiv(X_I, kdec_I), iinv(k1_2));

    c_ag = idiv(iscale(isq(A_max_I), 2.0), X_I);
    c_cg = iadd(one, idiv(iscale(A_max_I, 2.0), X_I));

    eps1_I = iadd(imul(iadd(iscale(imul(eps, imul(wt2_max_I, imul(c_cg, f2_max_I))), 0.5),
                            imul(isq(eps), idiv(g2_max_I, X_I))), I2_2k),
                  imul(iscale(imul(eps, imul(iadd(imul(c_ag, w2C_hi_I),
                                                  imul(A_max_I, imul(wt2_max_I, c_cg))), f2_max_I)), 2.0), I1_2k));
    c0_I = iadd(imul(iscale(imul(eps, imul(C_max_I, f2_max_I)), 0.5), I2_2k),
                imul(iscale(imul(eps, imul(A_max_I, imul(C_max_I, f2_max_I))), 2.0), I1_2k));
    eps2_I = iadd(imul(imul(iadd(w2C_hi_I, one), f_max_I), I2_k),
                  imul(iscale(imul(A_max_I, imul(w2C_hi_I, f_max_I)), 4.0), I1_k));
    eps3_I = imul(imul(eps, iadd(X2_I, iscale(X_I, 4.0))), g_max_I);

    if (!(ihi(eps1_I) < 0.5)) return 0;
    {
        I gron_I = iinv(isub(one, ipt(ihi(eps1_I))));
        I X0 = imul(gron_I, iadd(XR, c0_I));
        I X1 = imul(gron_I, iadd(eps2_I, eps3_I));
        I ag0 = imul(c_ag, X0), ag1 = imul(c_ag, X1);
        I cg0 = imul(c_cg, X0), cg1 = imul(c_cg, X1);
        I pg0 = imul(eps, iadd(idiv(ag0, X_I), imul(eps, imul(X_I, imul(ag0, f2_max_I)))));
        I pg1 = imul(eps, iadd(iadd(idiv(ag1, X_I), imul(eps, imul(X_I, imul(ag1, f2_max_I)))),
                               iscale(imul(X_I, imul(A_max_I, f_max_I)), 2.0)));
        I qg0 = iadd(imul(eps, imul(ag0, w2_max_I)),
                     imul(A_max_I, iadd(C_max_I, imul(wt2_max_I, cg0))));
        I qg1 = iadd(imul(eps, imul(ag1, w2_max_I)),
                     imul(A_max_I, imul(wt2_max_I, cg1)));
        I eta0_I = iadd(imul(pg0, g_max_I), imul(qg0, f_max_I));
        I eta1_I = iadd(imul(pg1, g_max_I), imul(qg1, f_max_I));
        I q_m_e1 = isub(q_min_I, ipt(ihi(eta1_I)));
        if (ipos(q_m_e1) && ihi(idiv(ipt(ihi(eta0_I)), q_m_e1)) < ilo(ineg(f_g))) {
            return !g_bad;
        }
    }
    return 0;
}

typedef struct {
    double em, g0, g1, dg_rad;
    RTailCert tc;
} LeafEnd;

/* Certify point rescaled background + FIRST-EXIT shooting on [g_lo, g_hi] at eps_pt and X_star! */
static int certify_rbg_point_shoot(I eps_pt, double g_lo, double g_hi, double X_star,
                                   RTailCert *tc_out) {
    double x_start = 0.03125, x_cur;
    I x0 = ipt(x_start), g_iv = iiv(g_lo, g_hi), one = ipt(1.0);
    double g0_p = imid(g_iv);
    I dg_p = isub(g_iv, ipt(g0_p));
    I ddg_p = isub(dg_p, ipt(imid(dg_p)));
    I de_p = isub(eps_pt, ipt(imid(eps_pt)));
    Aff bg_slot[3];
    I y[NRBG], yb[NRBG];
    if (!(g_lo < g_hi)) return 0;
    if (!init_rbg_mvt(x0, eps_pt, g0_p, 0.0, 0.0, dg_p, bg_slot, NULL)) return 0;
    for (x_cur = x_start; x_cur < X_star - 1e-12; ) {
        double h = step_size_x(x_cur);
        if (x_cur + h > X_star) h = X_star - x_cur;
        if (!rbg_mvt_step_aff(ipt(x_cur), h, eps_pt, g0_p, 0.0, 0.0, dg_p, bg_slot, yb, NULL, NULL, NULL, NULL, NULL)) return 0;
        if (!ipos(yb[2])) return 0;
        x_cur += h;
    }
    rbg_mvt_eval_v(bg_slot, de_p, ddg_p, y);
    if (!ipos(y[2])) return 0;

    {
        double em = imid(eps_pt);
        I a_X = y[0], c_X = y[1], f_X = y[2];
        I A_X = iadd(one, imul(eps_pt, a_X)), C_X = isub(one, imul(eps_pt, c_X));
        I m_X = idiv(imul(ipt(0.5 * X_star), a_X), A_X);
        I c_inf_base = idiv(iadd(c_X, a_X), A_X);
        double f_max = ihi(f_X), dm_boot = 1e-3, dhat_hi = 1e-3, rho_abs_max = 2.0;
        double Mh_lo = ilo(m_X), Mh_hi = ihi(m_X) + dm_boot, kdec = 0.6;
        I Mh_iv = iiv(Mh_lo, Mh_hi), c_inf_iv, kap_iv;
        double c1_f = 0.0, b_lo_f = 0.0, b_hi_f = 0.0, klo_f = 0.0, khi_f = 0.0;
        int pass;
        for (pass = 0; pass < 3; pass++) {
            I d_tail_term = imul(idiv(C_X, A_X), iiv(0.0, dhat_hi));
            c_inf_iv = iadd(c_inf_base, d_tail_term);
            {
                I kap2 = iadd(isub(c_inf_iv, g_iv), imul(eps_pt, imul(g_iv, c_inf_iv)));
                if (!ipos(kap2)) return 0;
                kap_iv = isqrt(kap2);
            }
            {
                double km = imid(kap_iv), Mm = imid(Mh_iv), w02m, c2_f;
                set_round_near();
                w02m = 1.0 - em * km * km;
                c1_f = -1.0 + Mm * (2.0 * w02m - 1.0) / km;
                c2_f = (c1_f * c1_f + c1_f - 2.0 * em * Mm * km + 8.0 * em * Mm * Mm
                        - 12.0 * em * em * Mm * Mm * km * km) / (2.0 * km);
                klo_f = ihi(kap_iv) + 1e-4; khi_f = ilo(kap_iv) - 1e-4;
                b_lo_f = c2_f - 0.50; b_hi_f = c2_f + 0.50;
                set_round_up();
                c1_f = to_dyadic24(c1_f); klo_f = to_dyadic24(klo_f); khi_f = to_dyadic24(khi_f);
                b_lo_f = to_dyadic24(b_lo_f); b_hi_f = to_dyadic24(b_hi_f);
            }
            {
                I u_all = iiv(0.0, ihi(iinv(ipt(X_star))));
                I u2_all = isq(u_all);
                I rhi_all = iadd(ipt(-khi_f), iadd(imul(ipt(c1_f), u_all), imul(ipt(b_hi_f), u2_all)));
                I rlo_all = iadd(ipt(-klo_f), iadd(imul(ipt(c1_f), u_all), imul(ipt(b_lo_f), u2_all)));
                if (!(ihi(rhi_all) < -0.4)) return 0;
                kdec = ilo(ineg(rhi_all));
                rho_abs_max = dmax(imag(rhi_all), imag(rlo_all));
            }
            {
                I kI = ipt(kdec), k2 = imul(kI, ipt(2.0)), X_I = ipt(X_star);
                I I1 = iadd(idiv(X_I, k2), iinv(isq(k2)));
                I I2 = iadd(idiv(isq(X_I), k2), iadd(idiv(iscale(X_I, 2.0), isq(k2)),
                                                     idiv(ipt(2.0), imul(k2, isq(k2)))));
                I wt2_max = iadd(one, imul(eps_pt, g_iv));
                I C_max = ipt(ihi(C_X));
                I A_den = isub(one, idiv(iscale(imul(eps_pt, ipt(Mh_hi)), 2.0), X_I));
                if (!ipos(A_den)) return 0;
                I A_max = iinv(A_den);
                I coeff_m = iscale(iadd(iadd(imul(wt2_max, C_max), one), imul(eps_pt, isq(ipt(rho_abs_max)))), 0.5);
                I dm_new = imul(imul(coeff_m, isq(ipt(f_max))), I2);
                I coeff_nu = iscale(iadd(imul(A_max, imul(wt2_max, C_max)), imul(eps_pt, isq(ipt(rho_abs_max)))), 2.0);
                I dnu_new = imul(imul(coeff_nu, isq(ipt(f_max))), I1);
                if (pass == 2) {
                    if (!(ihi(dm_new) <= dm_boot && ihi(dnu_new) <= dhat_hi)) return 0;
                    Mh_iv = iiv(ilo(m_X), ihi(iadd(m_X, dm_new)));
                } else {
                    dm_boot = ihi(dm_new) * 2.0 + 1e-12;
                    dhat_hi = ihi(dnu_new) * 2.0 + 1e-12;
                    Mh_hi = ihi(m_X) + dm_boot;
                    Mh_iv = iiv(Mh_lo, Mh_hi);
                }
            }
        }
        tc_out->M_hat = Mh_iv; tc_out->c_inf_hat = c_inf_iv; tc_out->kap_hat = kap_iv;
        tc_out->eps_iv = eps_pt;
        tc_out->c1_f = c1_f; tc_out->b_lo_f = b_lo_f; tc_out->b_hi_f = b_hi_f;
        tc_out->klo_f = klo_f; tc_out->khi_f = khi_f;
        tc_out->kdec = kdec; tc_out->f_max = f_max; tc_out->dhat_tail = dhat_hi; tc_out->X_star = X_star;

        if (!(ilo(imul(ipt(kdec), ipt(X_star))) > 1.0)) return 0;
        if (!(ilo(imul(ipt(2.0), imul(ipt(kdec), ipt(X_star)))) > 3.0)) return 0;
        if (!(ilo(iscale(Mh_iv, 2.0)) >
              ihi(imul(imul(ipt(X_star), isq(ipt(X_star))), isq(ipt(f_max)))))) return 0;
        if (!verify_rfunnel_egress_with_tail(tc_out, tc_out, X_star)) return 0;

        /* FIRST-EXIT point shooting at g_lo (exits above) and g_hi (exits below) */
        {
            double x_max_ext = X_star + 25.0;
            int side;
            for (side = 0; side < 2; side++) {
                double g_s = (side == 0) ? g_lo : g_hi;
                I gs = ipt(g_s);
                Aff sh[3];
                I ys[NRBG], yb2[NRBG], rho_prev;
                int exited = 0;
                if (!init_rbg_mvt(x0, eps_pt, g_s, 0.0, 0.0, ipt(0.0), sh, NULL)) return 0;
                for (x_cur = x_start; x_cur < X_star - 1e-12; ) {
                    double h = step_size_x(x_cur);
                    if (x_cur + h > X_star) h = X_star - x_cur;
                    if (!rbg_mvt_step_aff(ipt(x_cur), h, eps_pt, g_s, 0.0, 0.0, ipt(0.0), sh, yb2, NULL, NULL, NULL, NULL, NULL)) return 0;
                    if (!ipos(yb2[2])) return 0;
                    x_cur += h;
                }
                rbg_mvt_eval_v(sh, de_p, ipt(0.0), ys);
                if (!ipos(ys[2])) return 0;
                rho_prev = idiv(ys[3], ys[2]);
                {
                    I rlo_X, rhi_X;
                    eval_rfunnel_barriers(klo_f, khi_f, c1_f, b_lo_f, b_hi_f, ipt(X_star), &rlo_X, &rhi_X);
                    if (side == 0) {
                        if (ilo(rho_prev) > ihi(rhi_X)) exited = 1;
                        else if (!(ilo(rho_prev) > ihi(rlo_X))) return 0;
                    } else {
                        if (ihi(rho_prev) < ilo(rlo_X)) exited = 1;
                        else if (!(ihi(rho_prev) < ilo(rhi_X))) return 0;
                    }
                }
                for (x_cur = X_star; !exited && x_cur < x_max_ext; ) {
                    double h = step_size_x(x_cur);
                    double x_next = x_cur + h;
                    I rlo_st, rhi_st, rlo_en, rhi_en, rho_st, rho_en;
                    if (!rbg_mvt_step_aff(ipt(x_cur), h, eps_pt, g_s, 0.0, 0.0, ipt(0.0), sh, yb2, NULL, NULL, NULL, NULL, NULL)) break;
                    if (!ipos(yb2[2])) break;
                    rho_st = enclose_rrho_step(ipt(x_cur), h, eps_pt, gs, rho_prev, yb2[0], yb2[1], yb2[2], yb2[3]);
                    eval_rfunnel_barriers(klo_f, khi_f, c1_f, b_lo_f, b_hi_f, iiv(x_cur, x_next), &rlo_st, &rhi_st);
                    if (side == 0) {
                        if (!(ilo(rho_st) > ihi(rlo_st))) break;
                    } else {
                        if (!(ihi(rho_st) < ilo(rhi_st))) break;
                    }
                    rbg_mvt_eval_v(sh, de_p, ipt(0.0), ys);
                    if (!ipos(ys[2])) break;
                    rho_en = idiv(ys[3], ys[2]);
                    eval_rfunnel_barriers(klo_f, khi_f, c1_f, b_lo_f, b_hi_f, ipt(x_next), &rlo_en, &rhi_en);
                    if (side == 0) {
                        if (ilo(rho_en) > ihi(rhi_en)) { exited = 1; break; }
                    } else {
                        if (ihi(rho_en) < ilo(rlo_en)) { exited = 1; break; }
                    }
                    rho_prev = rho_en;
                    x_cur = x_next;
                }
                if (!exited) return 0;
            }
        }
    }
    return !g_bad;
}

/* Verify that two adjacent leaves L1, L2 meeting at eps_pt enclose the EXACT SAME unique solution! */
static int verify_rseam_point(I eps_pt, const LeafEnd *L1, const LeafEnd *L2) {
    I c1 = iadd(ipt(L1->g0), imul(ipt(L1->g1), isub(eps_pt, ipt(L1->em))));
    I c2 = iadd(ipt(L2->g0), imul(ipt(L2->g1), isub(eps_pt, ipt(L2->em))));
    I lo1 = isub(c1, ipt(L1->dg_rad)), hi1 = iadd(c1, ipt(L1->dg_rad));
    I lo2 = isub(c2, ipt(L2->dg_rad)), hi2 = iadd(c2, ipt(L2->dg_rad));
    /* Inner guaranteed subset of G1 cap G2 for every eps in eps_pt */
    double g_lo = dmax(ihi(lo1), ihi(lo2));
    double g_hi = dmin(ilo(hi1), ilo(hi2));
    double X_min = dmin(L1->tc.X_star, L2->tc.X_star);
    double X_max = dmax(L1->tc.X_star, L2->tc.X_star);
    RTailCert tc_cap;
    if (!(g_lo < g_hi)) return 0;
    if (!certify_rbg_point_shoot(eps_pt, g_lo, g_hi, X_min, &tc_cap)) return 0;
    if (!verify_rfunnel_egress_with_tail(&L1->tc, &tc_cap, L1->tc.X_star)) return 0;
    if (!verify_rfunnel_egress_with_tail(&L2->tc, &tc_cap, L2->tc.X_star)) return 0;
    (void)X_max;
    return !g_bad;
}

/* ==================== Certify One Continuous Rescaled Subinterval [eps_a, eps_b] ==================== */

typedef struct {
    int passed;
    int n_modes;
    I x_zero;
    double rk_eig_lo;
    double mtail_eig_lo;
    RTailCert tc;
    LeafEnd end_rec;
} RModeCert;

static __attribute__((noinline)) int certify_rescaled_subinterval(I eps_iv, double X_star,
                                                                  int expected_modes, int sab_drop_k12,
                                                                  RModeCert *mc) {
    double x_start = 0.03125; /* 1/32 */
    double em = imid(eps_iv), he = 0.5 * iwid(eps_iv);
    double g0, g1, g2, dg_rad;
    I x0 = ipt(x_start), de_iv = isub(eps_iv, ipt(em)), dg_iv, gam_iv;
    RbgOrigin orig0;
    RbgOriginD orig_d;
    Aff slot[3], plk0_aff, plk_e_aff;
    I y_orig[NRBG], plk0_init[5], plke_init[5], plk0[5], plke[5], plk[5], yv_X[4];
    int n_zeros = 0, prev_sign = 1, i;
    double x_cur;
    I x_zero = ipt(0.0);

    memset(mc, 0, sizeof(*mc));
    g_bad = 0;

    eval_gam_witness(em, &g0, &g1, &g2);
    /* Tight linear-tangent frequency bracket: absorb quadratic curvature into dg_rad so dgam/deps = g1 is constant */
    set_round_near();
    {
        double dg_base = (X_star >= 9.5) ? 2.0e-9 : ((X_star >= 8.9) ? 1.5e-7 : 1.0e-6);
        dg_rad = 0.55 * dabs(g2) * he * he + 8.0 * he * he * he + dg_base;
        g2 = 0.0;
    }
    set_round_up();
    dg_rad = to_dyadic44(dg_rad);
    dg_iv = isym(dg_rad);
    gam_iv = iadd(ipt(g0), iadd(imul(ipt(g1), de_iv), iadd(imul(ipt(0.5 * g2), isq(de_iv)), dg_iv)));

    /* 1. Origin [0, x0]: MVT background + (plk0, plk_e) with det(U_hat)/x^3 > 0 for ALL eps in eps_iv! */
    if (!init_rbg_mvt(x0, eps_iv, g0, g1, g2, dg_iv, slot, &orig_d)) return 0;
    if (!certify_rbg_origin(x0, ipt(em), iadd(ipt(g0), dg_iv), &orig0, y_orig)) return 0;
    if (!certify_rpuls_origin(x0, ipt(em), iadd(ipt(g0), dg_iv), &orig0, plk0_init)) return 0;
    if (!certify_rpuls_origin_d(x0, dpt(eps_iv, ipt(1.0)),
                                dpt(gam_iv, iadd(ipt(g1), imul(ipt(g2), de_iv))),
                                &orig_d, plke_init)) return 0;
    aff_from_box(&plk0_aff, 5, plk0_init);
    aff_from_box(&plk_e_aff, 5, plke_init);

    /* 2. Integrate MVT background + tangent-coupled rescaled 5-var Plucker (plk0, plk_e) to X_star */
    for (x_cur = x_start; x_cur < X_star - 1e-12; ) {
        double h = step_size_x(x_cur);
        if (x_cur + h > X_star) h = X_star - x_cur;
        I det_end, det_box, ddet_box, plk_inv;
        if (!rfull_step_mvt_aff(ipt(x_cur), h, eps_iv, g0, g1, g2, dg_iv,
                                slot, &plk0_aff, &plk_e_aff, &det_box, &ddet_box)) return 0;
        aff_to_box(&plk0_aff, plk0);
        aff_to_box(&plk_e_aff, plke);
        for (i = 0; i < 5; i++) plk[i] = iadd(plk0[i], imul(de_iv, plke[i]));
        plk_inv = iadd(imul(plk[0], plk[4]), iadd(isq(plk[1]), imul(plk[2], plk[3])));
        if (!iin0(plk_inv)) return 0;
        det_end = plk[0];

        if (prev_sign == 1) {
            if (ipos(det_box)) {
            } else if (ineg_s(det_end)) {
                if (!ineg_s(ddet_box)) return 0;
                n_zeros++; x_zero = iiv(x_cur, x_cur + h); prev_sign = -1;
            } else {
                if (!ineg_s(ddet_box)) return 0;
                x_zero = iiv(x_cur, x_cur + h); prev_sign = 0;
            }
        } else if (prev_sign == 0) {
            if (!ineg_s(ddet_box)) return 0;
            x_zero = iiv(ilo(x_zero), x_cur + h);
            if (ineg_s(det_end)) { n_zeros++; prev_sign = -1; }
        } else {
            if (!ineg_s(det_box)) return 0;
        }
        x_cur += h;
        scale_plucker_aff_pair(&plk0_aff, &plk_e_aff);
    }
    rbg_mvt_eval_v(slot, de_iv, dg_iv, yv_X);
    if (!ipos(yv_X[2])) return 0;

    /* 3. Certify rescaled exterior funnel & MVT shooting at dg = -dg_rad and +dg_rad */
    {
        I one = ipt(1.0);
        I a_X = yv_X[0], c_X = yv_X[1], f_X = yv_X[2];
        I A_X = iadd(one, imul(eps_iv, a_X));
        I C_X = isub(one, imul(eps_iv, c_X));
        I m_X = idiv(imul(ipt(0.5 * X_star), a_X), A_X);
        I c_inf_base = idiv(iadd(c_X, a_X), A_X);
        double f_max = ihi(f_X);
        double dm_boot = 1e-3, dhat_hi = 1e-3, rho_abs_max = 2.0;
        double Mh_lo = ilo(m_X), Mh_hi = ihi(m_X) + dm_boot, kdec = 0.6;
        I Mh_iv = iiv(Mh_lo, Mh_hi), c_inf_iv, kap_iv;
        double c1_f = 0.0, b_lo_f = 0.0, b_hi_f = 0.0, klo_f = 0.0, khi_f = 0.0;
        int pass;

        for (pass = 0; pass < 3; pass++) {
            I d_tail_term = imul(idiv(C_X, A_X), iiv(0.0, dhat_hi));
            c_inf_iv = iadd(c_inf_base, d_tail_term);
            {
                I kap2 = iadd(isub(c_inf_iv, gam_iv), imul(eps_iv, imul(gam_iv, c_inf_iv)));
                if (!ipos(kap2)) return 0;
                kap_iv = isqrt(kap2);
            }
            {
                double km = imid(kap_iv), Mm = imid(Mh_iv), w02m, c2_f;
                set_round_near();
                w02m = 1.0 - em * km * km;
                c1_f = -1.0 + Mm * (2.0 * w02m - 1.0) / km;
                /* Exact O(u^2) balance of rescaled funnel:
                 *   2*k*c2 - c1 - c1^2 + 2*eps*Mh*k - 8*eps*Mh^2 + 12*eps^2*Mh^2*k^2 = 0 */
                c2_f = (c1_f * c1_f + c1_f - 2.0 * em * Mm * km + 8.0 * em * Mm * Mm
                        - 12.0 * em * em * Mm * Mm * km * km) / (2.0 * km);
                klo_f  = ihi(kap_iv) + 1e-4;
                khi_f  = ilo(kap_iv) - 1e-4;
                b_lo_f = c2_f - 0.50;
                b_hi_f = c2_f + 0.50;
                set_round_up();
                c1_f = to_dyadic24(c1_f); klo_f = to_dyadic24(klo_f); khi_f = to_dyadic24(khi_f);
                b_lo_f = to_dyadic24(b_lo_f); b_hi_f = to_dyadic24(b_hi_f);
            }
            {
                I u_all = iiv(0.0, ihi(iinv(ipt(X_star))));
                I u2_all = isq(u_all);
                I rhi_all = iadd(ipt(-khi_f), iadd(imul(ipt(c1_f), u_all), imul(ipt(b_hi_f), u2_all)));
                I rlo_all = iadd(ipt(-klo_f), iadd(imul(ipt(c1_f), u_all), imul(ipt(b_lo_f), u2_all)));
                if (!(ihi(rhi_all) < -0.4)) return 0;
                kdec = ilo(ineg(rhi_all));
                rho_abs_max = dmax(imag(rhi_all), imag(rlo_all));
            }
            {
                I kI = ipt(kdec), k2 = imul(kI, ipt(2.0)), X_I = ipt(X_star);
                I I1 = iadd(idiv(X_I, k2), iinv(isq(k2)));
                I I2 = iadd(idiv(isq(X_I), k2), iadd(idiv(iscale(X_I, 2.0), isq(k2)),
                                                     idiv(ipt(2.0), imul(k2, isq(k2)))));
                I wt2_max = iadd(one, imul(eps_iv, gam_iv));
                I C_max = ipt(ihi(C_X));
                I A_den = isub(one, idiv(iscale(imul(eps_iv, ipt(Mh_hi)), 2.0), X_I));
                if (!ipos(A_den)) return 0;
                I A_max = iinv(A_den);
                I coeff_m = iscale(iadd(iadd(imul(wt2_max, C_max), one), imul(eps_iv, isq(ipt(rho_abs_max)))), 0.5);
                I dm_new = imul(imul(coeff_m, isq(ipt(f_max))), I2);
                I coeff_nu = iscale(iadd(imul(A_max, imul(wt2_max, C_max)), imul(eps_iv, isq(ipt(rho_abs_max)))), 2.0);
                I dnu_new = imul(imul(coeff_nu, isq(ipt(f_max))), I1);
                if (pass == 2) {
                    if (!(ihi(dm_new) <= dm_boot && ihi(dnu_new) <= dhat_hi)) return 0;
                    Mh_iv = iiv(ilo(m_X), ihi(iadd(m_X, dm_new)));
                } else {
                    dm_boot = ihi(dm_new) * 2.0 + 1e-12;
                    dhat_hi = ihi(dnu_new) * 2.0 + 1e-12;
                    Mh_hi = ihi(m_X) + dm_boot;
                    Mh_iv = iiv(Mh_lo, Mh_hi);
                }
            }
        }

        /* Verify rescaled rho-funnel strict exit across 32 contiguous u-subintervals on [0, 1/X*]
         * and finite-resident-prefix conditions: kdec*X* > 1, 2*kdec*X* > 3, 2*M_hat > X*^3 * f_max^2 */
        {
            int nu_sub = 32, j;
            double u_grid[33];
            I dtil_den = isub(one, imul(eps_iv, ipt(dhat_hi)));
            I dtil_hi, dtil, w_eff, eps2, Mh2, xf2_box;
            if (!ipos(dtil_den)) return 0;
            dtil_hi = idiv(ipt(dhat_hi), dtil_den);
            dtil = iiv(0.0, ihi(dtil_hi));
            w_eff = iadd(isub(isq(kap_iv), dtil), imul(eps_iv, imul(isq(kap_iv), dtil)));
            eps2 = isq(eps_iv); Mh2 = isq(Mh_iv);
            xf2_box = iiv(0.0, ihi(imul(ipt(X_star), isq(ipt(f_max)))));
            if (!(ilo(imul(ipt(kdec), ipt(X_star))) > 1.0)) return 0;
            if (!(ilo(imul(ipt(2.0), imul(ipt(kdec), ipt(X_star)))) > 3.0)) return 0;
            if (!(ilo(iscale(Mh_iv, 2.0)) >
                  ihi(imul(imul(ipt(X_star), isq(ipt(X_star))), isq(ipt(f_max)))))) return 0;

            u_grid[0] = 0.0;
            for (j = 1; j < nu_sub; j++) {
                u_grid[j] = ilo(idiv(ipt((double)j), imul(ipt((double)nu_sub), ipt(X_star))));
                if (u_grid[j] < u_grid[j - 1]) u_grid[j] = u_grid[j - 1];
            }
            u_grid[nu_sub] = ihi(iinv(ipt(X_star)));

            for (j = 0; j < nu_sub; j++) {
                I uI = iiv(u_grid[j], u_grid[j + 1]);
                I u2 = isq(uI);
                I Ainv = isub(one, imul(iscale(imul(eps_iv, Mh_iv), 2.0), uI));
                if (!ipos(Ainv)) return 0;
                I A_u = iinv(Ainv), A2_u = isq(A_u);
                int bar;
                for (bar = 0; bar < 2; bar++) {
                    I kI = ipt(bar == 0 ? khi_f : klo_f);
                    I bI = ipt(bar == 0 ? b_hi_f : b_lo_f);
                    I c1I = ipt(c1_f);
                    I rho_b = iadd(ineg(kI), iadd(imul(c1I, uI), imul(bI, u2)));
                    I t0 = isub(w_eff, isq(kI));
                    I t1 = iadd(imul(iscale(kI, 2.0), iadd(c1I, one)),
                                imul(iscale(Mh_iv, 2.0), isub(iscale(imul(eps_iv, w_eff), 2.0), one)));
                    I t2 = isub(isub(imul(iscale(kI, 2.0), bI), c1I), isq(c1I));
                    t2 = iadd(t2, imul(iscale(imul(eps_iv, Mh_iv), 2.0), imul(kI, A_u)));
                    t2 = isub(t2, iscale(imul(eps_iv, Mh2), 8.0));
                    t2 = iadd(t2, imul(iscale(imul(eps2, Mh2), 4.0),
                                       imul(A2_u, imul(isub(ipt(3.0), iscale(imul(eps_iv, imul(Mh_iv, uI)), 4.0)),
                                                       isub(w_eff, iscale(imul(Mh_iv, uI), 2.0))))));
                    t2 = isub(t2, imul(uI, iscale(iadd(imul(c1I, bI), imul(eps_iv, imul(Mh_iv, imul(c1I, A_u)))), 2.0)));
                    t2 = isub(t2, imul(u2, iadd(isq(bI), imul(iscale(imul(eps_iv, Mh_iv), 2.0), imul(bI, A_u)))));
                    I lhs = iadd(t0, iadd(imul(uI, t1),
                                          iadd(imul(u2, t2), imul(eps_iv, imul(xf2_box, imul(A_u, rho_b))))));
                    if (bar == 0 && !ipos(lhs)) return 0;
                    if (bar == 1 && !ineg_s(lhs)) return 0;
                }
            }
        }

        /* FIRST-EXIT MVT shooting at dg = -dg_rad (exits above) and +dg_rad (exits below) for ALL eps in eps_iv,
         * retaining midpoint deviation ddgs = dgs - imid(dgs) and ruling out opposite earlier exit on EVERY step! */
        {
            double x_max_ext = X_star + 20.0;
            int side, ns = (iwid(eps_iv) > 0.0) ? 4 : 1, sl;
            double e_grid[5];
            e_grid[0] = ilo(eps_iv);
            e_grid[ns] = ihi(eps_iv);
            for (sl = 1; sl < ns; sl++) {
                I pt = iadd(ipt(e_grid[0]), idiv(imul(isub(ipt(e_grid[ns]), ipt(e_grid[0])), ipt((double)sl)), ipt((double)ns)));
                e_grid[sl] = imid(pt);
                if (e_grid[sl] < e_grid[sl - 1]) e_grid[sl] = e_grid[sl - 1];
                if (e_grid[sl] > e_grid[ns]) e_grid[sl] = e_grid[ns];
            }
            for (side = 0; side < 2; side++) {
                double sgn = (side == 0) ? -1.0 : 1.0;
                for (sl = 0; sl < ns; sl++) {
                    double sub_em;
                    I sub_e = iiv(e_grid[sl], e_grid[sl + 1]);
                    I sub_de, dgs, ddgs, gam_sh, rho_prev;
                    Aff sh[3]; I ys[4], yb[4]; int exited = 0;
                    sub_em = imid(sub_e);
                    sub_de = isub(sub_e, ipt(sub_em));
                    /* Exact linear tangent shift with midpoint deviation ddgs RETAINED! */
                    dgs = iadd(imul(ipt(g1), isub(ipt(sub_em), ipt(em))), ipt(sgn * dg_rad));
                    ddgs = isub(dgs, ipt(imid(dgs)));
                    gam_sh = iadd(ipt(g0), iadd(imul(ipt(g1), sub_de), dgs));
                    if (!init_rbg_mvt(x0, sub_e, g0, g1, 0.0, dgs, sh, NULL)) return 0;
                    /* Phase A: integrate strictly to X_star, certifying f > 0 on every step */
                    for (x_cur = x_start; x_cur < X_star - 1e-12; ) {
                        double h = step_size_x(x_cur);
                        if (x_cur + h > X_star) h = X_star - x_cur;
                        if (!rbg_mvt_step_aff(ipt(x_cur), h, sub_e, g0, g1, 0.0, dgs, sh, yb, NULL, NULL, NULL, NULL, NULL)) return 0;
                        if (!ipos(yb[2])) return 0;
                        x_cur += h;
                    }
                    rbg_mvt_eval_v(sh, sub_de, ddgs, ys);
                    if (!ipos(ys[2])) return 0;
                    rho_prev = idiv(ys[3], ys[2]);
                    {
                        I rlo_X, rhi_X;
                        eval_rfunnel_barriers(klo_f, khi_f, c1_f, b_lo_f, b_hi_f, ipt(X_star), &rlo_X, &rhi_X);
                        if (side == 0) {
                            if (ilo(rho_prev) > ihi(rhi_X)) exited = 1;
                            else if (!(ilo(rho_prev) > ihi(rlo_X))) return 0;
                        } else {
                            if (ihi(rho_prev) < ilo(rlo_X)) exited = 1;
                            else if (!(ihi(rho_prev) < ilo(rhi_X))) return 0;
                        }
                    }
                    /* Phase B: step past X_star until FIRST exit, ruling out opposite earlier exit! */
                    for (x_cur = X_star; !exited && x_cur < x_max_ext; ) {
                        double h = step_size_x(x_cur);
                        double x_next = x_cur + h;
                        I rlo_st, rhi_st, rlo_en, rhi_en, rho_st, rho_en;
                        if (!rbg_mvt_step_aff(ipt(x_cur), h, sub_e, g0, g1, 0.0, dgs, sh, yb, NULL, NULL, NULL, NULL, NULL)) break;
                        if (!ipos(yb[2])) break;
                        rho_st = enclose_rrho_step(ipt(x_cur), h, sub_e, gam_sh, rho_prev, yb[0], yb[1], yb[2], yb[3]);
                        eval_rfunnel_barriers(klo_f, khi_f, c1_f, b_lo_f, b_hi_f, iiv(x_cur, x_next), &rlo_st, &rhi_st);
                        if (side == 0) {
                            if (!(ilo(rho_st) > ihi(rlo_st))) break;
                        } else {
                            if (!(ihi(rho_st) < ilo(rhi_st))) break;
                        }
                        rbg_mvt_eval_v(sh, sub_de, ddgs, ys);
                        if (!ipos(ys[2])) break;
                        rho_en = idiv(ys[3], ys[2]);
                        eval_rfunnel_barriers(klo_f, khi_f, c1_f, b_lo_f, b_hi_f, ipt(x_next), &rlo_en, &rhi_en);
                        if (side == 0) {
                            if (ilo(rho_en) > ihi(rhi_en)) { exited = 1; break; }
                        } else {
                            if (ihi(rho_en) < ilo(rlo_en)) { exited = 1; break; }
                        }
                        rho_prev = rho_en;
                        x_cur = x_next;
                    }
                    if (!exited) return 0;
                }
            }
        }

        mc->tc.M_hat = Mh_iv; mc->tc.c_inf_hat = c_inf_iv; mc->tc.kap_hat = kap_iv;
        mc->tc.eps_iv = eps_iv;
        mc->tc.c1_f = c1_f; mc->tc.b_lo_f = b_lo_f; mc->tc.b_hi_f = b_hi_f;
        mc->tc.klo_f = klo_f; mc->tc.khi_f = khi_f;
        mc->tc.kdec = kdec; mc->tc.f_max = f_max; mc->tc.dhat_tail = dhat_hi; mc->tc.X_star = X_star;

        /* Certify rescaled non-decay of f_gamma on EVERY leaf -> proves UNIQUENESS of gamma_*(eps)! */
        {
            I vg_X[4];
            aff_to_box(&slot[2], vg_X);
            if (!certify_rescaled_nondecay(&mc->tc, gam_iv, yv_X, vg_X)) return 0;
        }
        mc->end_rec.em = em; mc->end_rec.g0 = g0; mc->end_rec.g1 = g1; mc->end_rec.dg_rad = dg_rad;
        mc->end_rec.tc = mc->tc;
    }

    /* 4. Build rescaled Riccati witness K0, K1, K2 and certify R(X*) + K(X*) > 0 AND M_tail > 0 */
    aff_to_box(&plk0_aff, plk0);
    aff_to_box(&plk_e_aff, plke);
    for (i = 0; i < 5; i++) plk[i] = iadd(plk0[i], imul(de_iv, plke[i]));
    {
        double K0[3], K1[3], K2[3];
        double km = imid(mc->tc.kap_hat), Mm = imid(mc->tc.M_hat), w02m, c1m, c2m;
        set_round_near();
        w02m = 1.0 - em * km * km;
        c1m = -1.0 + Mm * (2.0 * w02m - 1.0) / km;
        c2m = (c1m * c1m + c1m - 2.0 * em * Mm * km + 8.0 * em * Mm * Mm
               - 12.0 * em * em * Mm * Mm * km * km) / (2.0 * km);
        set_round_up();
        build_rescaled_K(em, km, Mm, c1m, c2m, K0, K1, K2);
        if (sab_drop_k12) { K1[0] = K1[1] = K1[2] = K2[0] = K2[1] = K2[2] = 0.0; }

        I y1 = plk[0], m1 = ipt(plk0_aff.mid[0]);
        if (iin0(y1) || iin0(m1)) return 0;
        I inv_m1_y1 = iinv(imul(m1, y1));
        I rat[4];
        int kk, jj;
        /* Exact projective cancellation across BOTH plk0_aff AND plk_e_aff:
         *   y_k / y_1 = m0_k / m0_1 + (m0_1 * (y_k - m0_k) - m0_k * (y_1 - m0_1)) / (m0_1 * y_1) */
        for (kk = 1; kk <= 3; kk++) {
            I mk = ipt(plk0_aff.mid[kk]);
            I num0 = ipt(0.0), nume = isub(imul(m1, ipt(plk_e_aff.mid[kk])), imul(mk, ipt(plk_e_aff.mid[0])));
            for (jj = 0; jj < 5; jj++) {
                I c0 = isub(imul(m1, ipt(plk0_aff.Q[kk][jj])), imul(mk, ipt(plk0_aff.Q[0][jj])));
                I ce = isub(imul(m1, ipt(plk_e_aff.Q[kk][jj])), imul(mk, ipt(plk_e_aff.Q[0][jj])));
                num0 = iadd(num0, imul(c0, plk0_aff.z[jj]));
                nume = iadd(nume, imul(ce, plk_e_aff.z[jj]));
            }
            rat[kk] = iadd(idiv(mk, m1), imul(iadd(num0, imul(de_iv, nume)), inv_m1_y1));
        }
        I R11 = ineg(rat[3]), R22 = rat[2];
        I uX = iinv(ipt(X_star)), uX2 = isq(uX);
        I ka = iadd(ipt(K0[0]), iadd(imul(ipt(K1[0]), uX), imul(ipt(K2[0]), uX2)));
        I kb = iadd(ipt(K0[1]), iadd(imul(ipt(K1[1]), uX), imul(ipt(K2[1]), uX2)));
        I kd = iadd(ipt(K0[2]), iadd(imul(ipt(K1[2]), uX), imul(ipt(K2[2]), uX2)));
        I rka = iadd(R11, ka), rkd = iadd(R22, kd), tr_rk = iadd(rka, rkd);
        I Lm0 = iadd(ipt(plk0_aff.mid[4]),
                     iadd(ineg(imul(kd, ipt(plk0_aff.mid[3]))),
                          iadd(ineg(iscale(imul(kb, ipt(plk0_aff.mid[1])), 2.0)),
                               imul(ka, ipt(plk0_aff.mid[2])))));
        I Lme = iadd(ipt(plk_e_aff.mid[4]),
                     iadd(ineg(imul(kd, ipt(plk_e_aff.mid[3]))),
                          iadd(ineg(iscale(imul(kb, ipt(plk_e_aff.mid[1])), 2.0)),
                               imul(ka, ipt(plk_e_aff.mid[2])))));
        I num_det0 = ipt(0.0);
        I num_dete = isub(imul(m1, Lme), imul(Lm0, ipt(plk_e_aff.mid[0])));
        for (jj = 0; jj < 5; jj++) {
            I Lq0 = iadd(ipt(plk0_aff.Q[4][jj]),
                         iadd(ineg(imul(kd, ipt(plk0_aff.Q[3][jj]))),
                              iadd(ineg(iscale(imul(kb, ipt(plk0_aff.Q[1][jj])), 2.0)),
                                   imul(ka, ipt(plk0_aff.Q[2][jj])))));
            I Lqe = iadd(ipt(plk_e_aff.Q[4][jj]),
                         iadd(ineg(imul(kd, ipt(plk_e_aff.Q[3][jj]))),
                              iadd(ineg(iscale(imul(kb, ipt(plk_e_aff.Q[1][jj])), 2.0)),
                                   imul(ka, ipt(plk_e_aff.Q[2][jj])))));
            num_det0 = iadd(num_det0, imul(isub(imul(m1, Lq0), imul(Lm0, ipt(plk0_aff.Q[0][jj]))), plk0_aff.z[jj]));
            num_dete = iadd(num_dete, imul(isub(imul(m1, Lqe), imul(Lm0, ipt(plk_e_aff.Q[0][jj]))), plk_e_aff.z[jj]));
        }
        I det_rk = iadd(iadd(idiv(Lm0, m1), imul(iadd(num_det0, imul(de_iv, num_dete)), inv_m1_y1)),
                        isub(imul(ka, kd), isq(kb)));
        if (!ipos(rka) || !ipos(det_rk) || !ipos(tr_rk)) return 0;
        {
            I disc_raw = isub(isq(tr_rk), iscale(det_rk, 4.0));
            I disc = iiv(dmax(0.0, ilo(disc_raw)), dmax(0.0, ihi(disc_raw)));
            I lmin_rk = idiv(iscale(det_rk, 2.0), iadd(tr_rk, isqrt(disc)));
            if (!ipos(lmin_rk)) return 0;
            mc->rk_eig_lo = ilo(lmin_rk);
        }
        if (!certify_rescaled_riccati_tail(&mc->tc, K0, K1, K2, &mc->mtail_eig_lo)) return 0;
    }

    if (prev_sign == 0 || n_zeros != expected_modes) return 0;
    mc->passed = 1;
    mc->n_modes = n_zeros;
    mc->x_zero = x_zero;
    return !g_bad;
}

/* Remove unused verify_rbg_in_funnel_interval helper (X_min bridge handles all X* jumps!) */
static int verify_rcan_bridge(I eps_pt, const LeafEnd *L, double X_can, double dg_can) {
    double g0c, g1c, g2c;
    double g_lo, g_hi;
    I L_c = iadd(ipt(L->g0), imul(ipt(L->g1), isub(eps_pt, ipt(L->em))));
    I L_lo = isub(L_c, ipt(L->dg_rad)), L_hi = iadd(L_c, ipt(L->dg_rad));
    RTailCert tc_can;
    eval_gam_witness(imid(eps_pt), &g0c, &g1c, &g2c);
    g_lo = ilo(isub(ipt(g0c), ipt(dg_can)));
    g_hi = ihi(iadd(ipt(g0c), ipt(dg_can)));
    /* Require canonical bracket [g_lo, g_hi] subset L's certified gamma bracket at eps_pt! */
    if (!(g_lo >= ihi(L_lo) && g_hi <= ilo(L_hi))) return 0;
    if (!certify_rbg_point_shoot(eps_pt, g_lo, g_hi, X_can, &tc_can)) return 0;
    if (!verify_rfunnel_egress_with_tail(&L->tc, &tc_can, L->tc.X_star)) return 0;
    return !g_bad;
}

/* Exact rational printing for task endpoints p/den (den in {1000, 1000000}) with 6 decimal digits */
static void print_rat6(int64_t p, int64_t den) {
    int64_t scaled = p * (1000000LL / den);
    printf("%lld.%06lld", (long long)(scaled / 1000000LL), (long long)(scaled % 1000000LL));
}

static double canonical_dg_at(double eps) {
    return (eps >= 0.2705 && eps <= 0.2715) ? 1.0e-9 : 1.0e-8;
}

/* Verify that an unrescaled Kaup point bracket [wt_lo, wt_hi] at sigma0 = p/q (certified in
 * mbs_kaup_cert.c at R_kaup with unscaled source-funnel bounds kdec_kaup, rho_abs_kaup, and
 * [kap_lo_kaup, kap_hi_kaup]) identifies the EXACT SAME unique funnel-resident solution as the
 * rescaled branch cover!
 * Uses: (1) gam_k = (wt^2-1)/s0 subset G_can(s0) subset G_branch(s0);
 *       (2) canonical point shooting at X_can = 7.5 + funnel egress into branch leaf;
 *       (3) direct residence of gam_k in F_can on [7.5, X_hi_g] (X_hi_g >= sqrt(s0)*R_kaup) +
 *           strict F_can egress on [X_hi_g, inf) using INDEPENDENT source-funnel bounds
 *           kdec_src = lo(kdec_kaup/sqrt(s0)), rho_abs_src = hi(rho_abs_kaup/sqrt(s0)), and
 *           kap_hat_src = [kap_lo_kaup, kap_hi_kaup]/sqrt(s0) carried through x = sqrt(s0)*r! */
static int verify_kaup_to_rescaled_bridge(int64_t num, int64_t den,
                                          double wt_mid, double eps_w,
                                          double R_kaup,
                                          double kdec_kaup, double rho_abs_kaup,
                                          double kap_lo_kaup, double kap_hi_kaup,
                                          double X_star_task) {
    I s0 = irat(num, den), one = ipt(1.0);
    I sqrt_s0 = isqrt(s0);
    double wt_lo = ilo(isub(ipt(wt_mid), ipt(eps_w)));
    double wt_hi = ihi(iadd(ipt(wt_mid), ipt(eps_w)));
    I wt_iv = iiv(wt_lo, wt_hi);
    I gam_k = idiv(isub(isq(wt_iv), one), s0);
    double g0c, g1c, g2c;
    double dg_can = canonical_dg_at(imid(s0));
    double g_lo, g_hi;
    double X_kaup = ihi(imul(ipt(R_kaup), sqrt_s0));
    double kdec_src = ilo(idiv(ipt(kdec_kaup), sqrt_s0));
    double rho_abs_src = ihi(idiv(ipt(rho_abs_kaup), sqrt_s0));
    I kap_hat_src = idiv(iiv(kap_lo_kaup, kap_hi_kaup), sqrt_s0);
    RTailCert tc_can, tc_k;
    int ok = 1;
    double X_hi_g = 0.0;
    if (!(kdec_src > 0.0 && rho_abs_src > 0.0)) return 0;

    /* 1. Canonical bracket G_can at X_can = 7.5 (passes first-exit shooting!) */
    eval_gam_witness(imid(s0), &g0c, &g1c, &g2c);
    g_lo = ilo(isub(ipt(g0c), ipt(dg_can)));
    g_hi = ihi(iadd(ipt(g0c), ipt(dg_can)));
    if (!(ilo(gam_k) >= g_lo && ihi(gam_k) <= g_hi)) return 0;
    if (!certify_rbg_point_shoot(s0, g_lo, g_hi, 7.5, &tc_can)) return 0;

    /* 2. Integrate gam_k from 0 to X_hi = max(7.5, X_kaup): verify residence in F_can on [7.5, X_hi_g]
     *    and compute INDEPENDENT tail bounds tc_k at X_hi_g strictly from transferred unscaled
     *    source-funnel bounds (kdec_src, rho_abs_src, kap_hat_src), then verify F_can egress on [X_hi_g, inf)! */
    {
        double x_start = 0.03125, x_cur;
        double X_hi = dmax(7.5, X_kaup);
        /* Round X_hi up to exact 1/32 dyadic grid so X_hi_g >= sqrt(s0)*R_kaup strictly */
        X_hi_g = (double)((int64_t)(X_hi * 32.0 + 1.0)) / 32.0;
        I x0 = ipt(x_start);
        double g0_k = imid(gam_k);
        I dg_k = isub(gam_k, ipt(g0_k));
        I ddg_k = isub(dg_k, ipt(imid(dg_k)));
        I de_k = isub(s0, ipt(imid(s0)));
        Aff sh[3];
        I y[NRBG], yb[NRBG];
        if (!(X_hi_g >= X_kaup)) return 0;
        if (!init_rbg_mvt(x0, s0, g0_k, 0.0, 0.0, dg_k, sh, NULL)) return 0;
        for (x_cur = x_start; x_cur < X_hi_g - 1e-12; ) {
            double h = step_size_x(x_cur);
            double x_next;
            I rho_prev = ipt(0.0);
            if (x_cur < 7.5 && x_cur + h > 7.5) h = 7.5 - x_cur;
            if (x_cur + h > X_hi_g) h = X_hi_g - x_cur;
            x_next = x_cur + h;
            if (x_cur >= 7.5 - 1e-12) {
                rbg_mvt_eval_v(sh, de_k, ddg_k, y);
                if (!ipos(y[2])) return 0;
                rho_prev = idiv(y[3], y[2]);
            }
            if (!rbg_mvt_step_aff(ipt(x_cur), h, s0, g0_k, 0.0, 0.0, dg_k, sh, yb, NULL, NULL, NULL, NULL, NULL)) return 0;
            if (!ipos(yb[2])) return 0;
            if (x_cur >= 7.5 - 1e-12) {
                I rlo_s, rhi_s;
                I rho_s = enclose_rrho_step(ipt(x_cur), h, s0, gam_k, rho_prev, yb[0], yb[1], yb[2], yb[3]);
                eval_rfunnel_barriers(tc_can.klo_f, tc_can.khi_f, tc_can.c1_f, tc_can.b_lo_f, tc_can.b_hi_f,
                                      iiv(x_cur, x_next), &rlo_s, &rhi_s);
                if (!(ilo(rho_s) > ihi(rlo_s) && ihi(rho_s) < ilo(rhi_s))) return 0;
            }
            x_cur = x_next;
        }
        rbg_mvt_eval_v(sh, de_k, ddg_k, y);
        if (!ipos(y[2])) return 0;
        /* Compute independent tail bounds at X_hi_g strictly from transferred unscaled source-funnel bounds */
        {
            I a_X = y[0], c_X = y[1], f_X = y[2];
            I A_X = iadd(one, imul(s0, a_X)), C_X = isub(one, imul(s0, c_X));
            I m_X = idiv(imul(ipt(0.5 * X_hi_g), a_X), A_X);
            I c_inf_base = idiv(iadd(c_X, a_X), A_X);
            double f_max = ihi(f_X), dm_boot = 1e-3, dhat_hi = 1e-3;
            double Mh_lo = ilo(m_X), Mh_hi = ihi(m_X) + dm_boot;
            I Mh_iv = iiv(Mh_lo, Mh_hi), c_inf_iv, kap_iv;
            int pass;
            /* Verify nu_x > 0 on all of [X_hi_g, inf) directly from source-funnel decay kdec_src */
            if (!(ilo(imul(ipt(kdec_src), ipt(X_hi_g))) > 1.0)) return 0;
            if (!(ilo(imul(ipt(2.0), imul(ipt(kdec_src), ipt(X_hi_g)))) > 3.0)) return 0;
            if (!(ilo(iscale(m_X, 2.0)) >
                  ihi(imul(imul(ipt(X_hi_g), isq(ipt(X_hi_g))), isq(ipt(f_max)))))) return 0;

            for (pass = 0; pass < 3; pass++) {
                I d_tail_term = imul(idiv(C_X, A_X), iiv(0.0, dhat_hi));
                c_inf_iv = iadd(c_inf_base, d_tail_term);
                {
                    I kap2 = iadd(isub(c_inf_iv, gam_k), imul(s0, imul(gam_k, c_inf_iv)));
                    if (!ipos(kap2)) return 0;
                    kap_iv = isqrt(kap2);
                }
                {
                    I kI = ipt(kdec_src), k2 = imul(kI, ipt(2.0)), X_I = ipt(X_hi_g);
                    I I1 = iadd(idiv(X_I, k2), iinv(isq(k2)));
                    I I2 = iadd(idiv(isq(X_I), k2), iadd(idiv(iscale(X_I, 2.0), isq(k2)),
                                                         idiv(ipt(2.0), imul(k2, isq(k2)))));
                    I wt2_max = iadd(one, imul(s0, gam_k));
                    I C_max = ipt(ihi(C_X));
                    I A_den = isub(one, idiv(iscale(imul(s0, ipt(Mh_hi)), 2.0), X_I));
                    if (!ipos(A_den)) return 0;
                    I A_max = iinv(A_den);
                    I coeff_m = iscale(iadd(iadd(imul(wt2_max, C_max), one), imul(s0, isq(ipt(rho_abs_src)))), 0.5);
                    I dm_new = imul(imul(coeff_m, isq(ipt(f_max))), I2);
                    I coeff_nu = iscale(iadd(imul(A_max, imul(wt2_max, C_max)), imul(s0, isq(ipt(rho_abs_src)))), 2.0);
                    I dnu_new = imul(imul(coeff_nu, isq(ipt(f_max))), I1);
                    if (pass == 2) {
                        if (!(ihi(dm_new) <= dm_boot && ihi(dnu_new) <= dhat_hi)) return 0;
                        Mh_iv = iiv(ilo(m_X), ihi(iadd(m_X, dm_new)));
                    } else {
                        dm_boot = ihi(dm_new) * 2.0 + 1e-12;
                        dhat_hi = ihi(dnu_new) * 2.0 + 1e-12;
                        Mh_hi = ihi(m_X) + dm_boot;
                        Mh_iv = iiv(Mh_lo, Mh_hi);
                    }
                }
            }
            /* Both the source-funnel-recomputed kap_iv and the directly transferred kap_hat_src = kap_kaup/sqrt(s0)
             * must overlap and their hull must sit strictly inside F_can and satisfy strict egress! */
            if (!(ilo(kap_iv) <= ihi(kap_hat_src) && ilo(kap_hat_src) <= ihi(kap_iv))) return 0;
            memset(&tc_k, 0, sizeof(tc_k));
            tc_k.M_hat = Mh_iv; tc_k.c_inf_hat = c_inf_iv; tc_k.kap_hat = ihull(kap_iv, kap_hat_src);
            tc_k.eps_iv = s0; tc_k.kdec = kdec_src; tc_k.f_max = f_max;
            tc_k.dhat_tail = dhat_hi; tc_k.X_star = X_hi_g;
            if (!verify_rfunnel_egress_with_tail(&tc_can, &tc_k, X_hi_g)) return 0;
        }
    }

    /* 3. Certify rescaled point leaf at s0 with X_star_task (includes nondecay -> funnel-resident uniqueness!)
     *    and verify G_can subset G_branch + F_branch egress for tc_can! */
    {
        RModeCert mc_pt;
        I L_c, L_lo, L_hi;
        int exp_modes = (num * 1000000LL < 271058LL * den) ? 0 : 1;
        if (!certify_rescaled_subinterval(s0, X_star_task, exp_modes, 0, &mc_pt)) return 0;
        L_c = iadd(ipt(mc_pt.end_rec.g0), imul(ipt(mc_pt.end_rec.g1), isub(s0, ipt(mc_pt.end_rec.em))));
        L_lo = isub(L_c, ipt(mc_pt.end_rec.dg_rad));
        L_hi = iadd(L_c, ipt(mc_pt.end_rec.dg_rad));
        if (!(g_lo >= ihi(L_lo) && g_hi <= ilo(L_hi))) return 0;
        if (!verify_rfunnel_egress_with_tail(&mc_pt.tc, &tc_can, X_star_task)) return 0;
    }
    ok = !g_bad;
    printf("  [BRIDGE-IMPORT] sigma0=");
    print_rat6(num, den);
    printf(" R*=%.0f kdec>=%a rho_abs<=%a kap=[%a,%a]: %s | X_hi=%.5f kdec_src>=",
           R_kaup, kdec_kaup, rho_abs_kaup, kap_lo_kaup, kap_hi_kaup, ok ? "PASS" : "FAIL", X_hi_g);
    print_dec_dir(kdec_src, 6, 0);
    printf(" rho_abs_src<=");
    print_dec_dir(rho_abs_src, 6, 1);
    printf(" hex(kdec_src>=%a rho_abs_src<=%a)\n", kdec_src, rho_abs_src);
    return ok;
}

/* Deterministic adaptive bisection over exact rational interval [p_lo/den, p_hi/den]
 * with rigorous seam-gluing verification across every internal leaf boundary! */
typedef struct {
    int n_leaves;
    int n_seams;
    double min_rk;
    double min_mt;
} CoverStats;

static int certify_range_adaptive(int64_t p_lo, int64_t p_hi, int64_t den,
                                  double X_star, int expected_modes, int depth,
                                  CoverStats *st, LeafEnd *first_end, LeafEnd *last_end) {
    I eps_iv = ihull(irat(p_lo, den), irat(p_hi, den));
    RModeCert mc;
    if (certify_rescaled_subinterval(eps_iv, X_star, expected_modes, 0, &mc)) {
        st->n_leaves++;
        if (mc.rk_eig_lo < st->min_rk) st->min_rk = mc.rk_eig_lo;
        if (mc.mtail_eig_lo < st->min_mt) st->min_mt = mc.mtail_eig_lo;
        if (first_end) *first_end = mc.end_rec;
        if (last_end)  *last_end  = mc.end_rec;
        return 1;
    }
    if (depth >= 4) return 0;
    {
        int64_t p_lo2 = p_lo * 2, p_hi2 = p_hi * 2, den2 = den * 2;
        int64_t p_mid = (p_lo2 + p_hi2) / 2;
        LeafEnd l_first, l_last, r_first, r_last;
        if (!certify_range_adaptive(p_lo2, p_mid, den2, X_star, expected_modes, depth + 1, st, &l_first, &l_last))
            return 0;
        if (!certify_range_adaptive(p_mid, p_hi2, den2, X_star, expected_modes, depth + 1, st, &r_first, &r_last))
            return 0;
        if (!verify_rseam_point(irat(p_mid, den2), &l_last, &r_first)) return 0;
        st->n_seams++;
        if (first_end) *first_end = l_first;
        if (last_end)  *last_end  = r_last;
        return 1;
    }
}

/* ==================== Top-Level Contiguous Branch Partition ==================== */

typedef struct {
    int64_t p_lo, p_hi, den;
    int init_n;    /* exact rational initial slices before adaptive bisection */
    double X_star;
    int expected_modes;
    int branch_id; /* 0 = sub-Kaup, 1 = super-Kaup */
} TopTask;

static int build_tasks(TopTask *tasks) {
    int n = 0, j;
    /* Sub-Kaup [0.000000, 0.271038]: modes = 0 for EVERY real eps in (0, 0.271038]! */
    /* [0.000, 0.080] in 20 blocks of 0.004 (width 1e-4) at X*=8.5 */
    for (j = 0; j < 20; j++)
        tasks[n++] = (TopTask){ 4 * j, 4 * (j + 1), 1000, 40, 8.5, 0, 0 };
    /* [0.080, 0.256] in 44 blocks of 0.004 (width 2e-4) at X*=7.5 */
    for (j = 20; j < 64; j++)
        tasks[n++] = (TopTask){ 4 * j, 4 * (j + 1), 1000, 20, 7.5, 0, 0 };
    /* [0.256, 0.268] in 3 blocks of 0.004 (width 1e-4) at X*=7.5 */
    for (j = 64; j < 67; j++)
        tasks[n++] = (TopTask){ 4 * j, 4 * (j + 1), 1000, 40, 7.5, 0, 0 };
    /* [0.268, 0.270] in 2 blocks of 0.001 (width 5e-5) at X*=8.5 */
    tasks[n++] = (TopTask){ 268, 269, 1000, 20, 8.5, 0, 0 };
    tasks[n++] = (TopTask){ 269, 270, 1000, 20, 8.5, 0, 0 };
    /* [0.270000, 0.271038] approaching Kaup window [0.271038, 0.271078] */
    tasks[n++] = (TopTask){ 270000, 270500, 1000000, 10,  8.5, 0, 0 };
    tasks[n++] = (TopTask){ 270500, 270800, 1000000, 12,  9.0, 0, 0 };
    tasks[n++] = (TopTask){ 270800, 270900, 1000000, 10,  9.5, 0, 0 };
    tasks[n++] = (TopTask){ 270900, 271000, 1000000, 10, 10.0, 0, 0 };
    tasks[n++] = (TopTask){ 271000, 271038, 1000000,  4, 10.5, 0, 0 };

    /* Super-Kaup [0.271078, 0.400000]: modes = 1 for EVERY real eps in [0.271078, 0.400000]! */
    /* [0.271078, 0.272000] leaving Kaup window [0.271038, 0.271078] */
    tasks[n++] = (TopTask){ 271078, 271090, 1000000,  4, 11.5, 1, 1 };
    tasks[n++] = (TopTask){ 271090, 271120, 1000000,  6, 11.0, 1, 1 };
    tasks[n++] = (TopTask){ 271120, 271200, 1000000,  8, 10.5, 1, 1 };
    tasks[n++] = (TopTask){ 271200, 271500, 1000000, 30,  9.5, 1, 1 };
    tasks[n++] = (TopTask){ 271500, 272000, 1000000, 20,  9.0, 1, 1 };
    /* [0.272, 0.276] in 2 blocks of 0.002 (width 2.5e-5) at X*=8.5 */
    tasks[n++] = (TopTask){ 272, 274, 1000, 80, 8.5, 1, 1 };
    tasks[n++] = (TopTask){ 274, 276, 1000, 80, 8.5, 1, 1 };
    /* [0.276, 0.300] in 6 blocks of 0.004 (width 1e-4) at X*=8.0 */
    for (j = 69; j < 75; j++)
        tasks[n++] = (TopTask){ 4 * j, 4 * (j + 1), 1000, 40, 8.0, 1, 1 };
    /* [0.300, 0.400] in 25 blocks of 0.004 (width 1e-4) at X*=7.5 */
    for (j = 75; j < 100; j++)
        tasks[n++] = (TopTask){ 4 * j, 4 * (j + 1), 1000, 40, 7.5, 1, 1 };
    return n;
}

int main(int argc, char **argv) {
    TopTask tasks[128];
    int ntasks = build_tasks(tasks);
    int shard_id = 0, n_shards = 1, run_sabotage = 1;
    int all_ok = 1, i;
    CoverStats st_sub = { 0, 0, 1e100, 1e100 };
    CoverStats st_sup = { 0, 0, 1e100, 1e100 };

    if (argc == 4 && strcmp(argv[1], "--shard") == 0) {
        shard_id = atoi(argv[2]);
        n_shards = atoi(argv[3]);
        if (shard_id < 0 || shard_id >= n_shards || n_shards < 1) {
            fprintf(stderr, "Invalid shard args\n");
            return 2;
        }
        run_sabotage = (shard_id == 0);
    }

    set_round_up();
    if ((get_mxcsr() & 0xE040u) != 0x4000u) {
        fprintf(stderr, "FATAL: MXCSR RC=+inf / FTZ=0 / DAZ=0 verification failed (0x%x)\n", get_mxcsr());
        return 2;
    }
    if (n_shards == 1) {
        printf("=== MINI-BOSON STAR GLOBAL CONTINUOUS BRANCH COVER (CONFORMAL SYMPLECTIC RESCALING) ===\n");
        printf("Arithmetic: binary64 MXCSR RC=+inf (FTZ=0, DAZ=0), zero-libm, zero-FMA, zero-hwsqrt, zero-x87\n");
        printf("Rescaling:  x = sqrt(eps)*r, eps = sigma_0 in [0, 0.400] (regular down to Newtonian eps=0!)\n\n");
    } else {
        printf("--- SHARD %d / %d ---\n", shard_id, n_shards);
    }

    for (i = 0; i < ntasks; i++) {
        if (i % n_shards != shard_id) continue;
        CoverStats st = { 0, 0, 1e100, 1e100 };
        LeafEnd prev_end, cur_first, cur_last, task_first, task_last;
        int ok = 1, s_idx;
        int hit_interior_250 = 0, hit_interior_350 = 0;
        int64_t span_p = tasks[i].p_hi - tasks[i].p_lo;
        int64_t den_s  = tasks[i].den * (int64_t)tasks[i].init_n;
        int64_t base_p = tasks[i].p_lo * (int64_t)tasks[i].init_n;
        for (s_idx = 0; s_idx < tasks[i].init_n; s_idx++) {
            int64_t a_p = base_p + (int64_t)s_idx * span_p;
            int64_t b_p = a_p + span_p;
            if (!certify_range_adaptive(a_p, b_p, den_s, tasks[i].X_star, tasks[i].expected_modes, 0,
                                        &st, &cur_first, &cur_last)) {
                ok = 0; break;
            }
            if (s_idx == 0) {
                task_first = cur_first;
            } else {
                I ep_seam = irat(a_p, den_s);
                if (!verify_rseam_point(ep_seam, &prev_end, &cur_first)) { ok = 0; break; }
                st.n_seams++;
                /* Interior Table-1 amplitudes (0.250 in task 062, 0.350 in task 099):
                 * link canonical bracket directly to BOTH actual covering leaves! */
                if (a_p * 1000LL == 250LL * den_s || a_p * 1000LL == 350LL * den_s) {
                    double dg_c = canonical_dg_at(imid(ep_seam));
                    if (!verify_rcan_bridge(ep_seam, &prev_end, 7.5, dg_c) ||
                        !verify_rcan_bridge(ep_seam, &cur_first, 7.5, dg_c)) {
                        ok = 0; break;
                    }
                    if (a_p * 1000LL == 250LL * den_s) hit_interior_250 = 1;
                    if (a_p * 1000LL == 350LL * den_s) hit_interior_350 = 1;
                }
            }
            prev_end = cur_last;
            task_last = cur_last;
        }
        if (ok && ((i == 62 && !hit_interior_250) || (i == 99 && !hit_interior_350))) ok = 0;
        /* Shard-independent canonical endpoint bridge at BOTH task endpoints (glues all 110 inter-task
         * boundaries across shards via transitivity through the unique canonical bracket at X_can = 7.5!) */
        if (ok) {
            if (tasks[i].p_lo > 0) {
                I ep_lo = irat(tasks[i].p_lo, tasks[i].den);
                if (!verify_rcan_bridge(ep_lo, &task_first, 7.5, canonical_dg_at(imid(ep_lo)))) ok = 0;
            }
            if (ok) {
                I ep_hi = irat(tasks[i].p_hi, tasks[i].den);
                if (!verify_rcan_bridge(ep_hi, &task_last, 7.5, canonical_dg_at(imid(ep_hi)))) ok = 0;
            }
        }
        printf("  task[%03d] [", i);
        print_rat6(tasks[i].p_lo, tasks[i].den);
        printf(", ");
        print_rat6(tasks[i].p_hi, tasks[i].den);
        printf("] (%s, modes=%d, X*=%.1f): %s | leaves=%d",
               tasks[i].branch_id == 0 ? "sub-Kaup  " : "super-Kaup",
               tasks[i].expected_modes, tasks[i].X_star, ok ? "PASS" : "FAIL", st.n_leaves);
        if (ok) {
            CoverStats *tot = (tasks[i].branch_id == 0) ? &st_sub : &st_sup;
            tot->n_leaves += st.n_leaves;
            tot->n_seams  += st.n_seams;
            if (st.min_rk < tot->min_rk) tot->min_rk = st.min_rk;
            if (st.min_mt < tot->min_mt) tot->min_mt = st.min_mt;
            printf(" | min eig(R+K)>=");
            print_dec_dir(st.min_rk, 4, 0);
            printf(" min eig(Mtail)>=");
            print_dec_dir(st.min_mt, 5, 0);
            printf(" | hex: eig(R+K)>=%a eig(Mtail)>=%a\n", st.min_rk, st.min_mt);
            if (hit_interior_250) {
                printf("    [INTERIOR-BRIDGE] sigma0=0.250000 canonical bracket == task[062] left & right covering leaves: PASS\n");
            }
            if (hit_interior_350) {
                printf("    [INTERIOR-BRIDGE] sigma0=0.350000 canonical bracket == task[099] left & right covering leaves: PASS\n");
            }
        } else {
            printf("\n");
            all_ok = 0;
        }
        fflush(stdout);
    }

    if (n_shards == 1) {
        printf("\n[SUMMARY] CONTINUOUS BRANCH COVER\n");
        printf("  Sub-Kaup   [0.000000, 0.271038] (0 unstable modes): leaves=%d | min eig(R+K)>=", st_sub.n_leaves);
        print_dec_dir(st_sub.min_rk, 4, 0);
        printf(" min eig(Mtail)>=");
        print_dec_dir(st_sub.min_mt, 5, 0);
        printf(" | hex: %a %a\n", st_sub.min_rk, st_sub.min_mt);
        printf("  Super-Kaup [0.271078, 0.400000] (1 unstable mode) : leaves=%d | min eig(R+K)>=", st_sup.n_leaves);
        print_dec_dir(st_sup.min_rk, 4, 0);
        printf(" min eig(Mtail)>=");
        print_dec_dir(st_sup.min_mt, 5, 0);
        printf(" | hex: %a %a\n", st_sup.min_rk, st_sup.min_mt);
    }

    if (run_sabotage) {
        printf("\n[BRIDGES] KAUP-WINDOW & TABLE-1 RESCALED BRANCH IDENTITY BRIDGES\n");
        {
            int b_sL  = verify_kaup_to_rescaled_bridge(271038, 1000000, 1.243148288009041, 1e-11, 19.0, 0x1.08ep-1, 0x1.178p-1, 0x1.0b2bp-1,  0x1.0b2c8p-1, 10.5);
            int b_sR  = verify_kaup_to_rescaled_bridge(271078, 1000000, 1.243196851977403, 1e-11, 19.0, 0x1.08ep-1, 0x1.178p-1, 0x1.0b2e8p-1, 0x1.0b3p-1,   11.5);
            int b_200 = verify_kaup_to_rescaled_bridge(200, 1000, 1.1639281192109143, 2e-11, 22.0, 0x1.d9cp-2, 0x1.ea8p-2, 0x1.de4dp-2,  0x1.de51p-2,  7.5);
            int b_250 = verify_kaup_to_rescaled_bridge(250, 1000, 1.2182534552221473, 2e-11, 20.0, 0x1.018p-1, 0x1.0e2p-1, 0x1.03bcp-1,  0x1.03bd8p-1, 7.5);
            int b_270 = verify_kaup_to_rescaled_bridge(270, 1000, 1.2418897191137090, 2e-11, 20.0, 0x1.08cp-1, 0x1.166p-1, 0x1.0ad1p-1,  0x1.0ad28p-1, 8.5);
            int b_271 = verify_kaup_to_rescaled_bridge(271, 1000, 1.2431021566567360, 2e-11, 20.0, 0x1.092p-1, 0x1.16ep-1, 0x1.0b278p-1, 0x1.0b298p-1, 10.5);
            int b_272 = verify_kaup_to_rescaled_bridge(272, 1000, 1.2443175747211672, 2e-11, 20.0, 0x1.096p-1, 0x1.174p-1, 0x1.0b7ep-1,  0x1.0b8p-1,   8.5);
            int b_300 = verify_kaup_to_rescaled_bridge(300, 1000, 1.2795964018069581, 2e-11, 18.0, 0x1.122p-1, 0x1.234p-1, 0x1.14678p-1, 0x1.14698p-1, 7.5);
            int b_350 = verify_kaup_to_rescaled_bridge(350, 1000, 1.3490886627419796, 2e-11, 16.0, 0x1.1fap-1, 0x1.35ap-1, 0x1.2201p-1,  0x1.2203p-1,  7.5);
            int b_all = b_sL && b_sR && b_200 && b_250 && b_270 && b_271 && b_272 && b_300 && b_350;
            printf("  Kaup endpoints (sigma_L=0.271038, sigma_R=0.271078) == rescaled cover: %s\n",
                   (b_sL && b_sR) ? "PASS" : "FAIL");
            printf("  7 Table-1 amplitudes (0.200..0.350) == rescaled cover: %s\n",
                   (b_200 && b_250 && b_270 && b_271 && b_272 && b_300 && b_350) ? "PASS" : "FAIL");
            if (!b_all) all_ok = 0;
        }
        RModeCert mc;
        printf("\n[SABOTAGE] RESCALED BRANCH SABOTAGE TESTS (ALL 4 MUST REJECT)\n");
        int rb1 = certify_rescaled_subinterval(ihull(irat(0, 10000), irat(1, 10000)), 8.5, 1, 0, &mc);
        int rb2 = certify_rescaled_subinterval(ihull(irat(2000, 10000), irat(2001, 10000)), 7.5, 1, 0, &mc);
        int rb3 = certify_rescaled_subinterval(ihull(irat(3000, 10000), irat(3001, 10000)), 7.5, 0, 0, &mc);
        int rb4 = certify_rescaled_subinterval(ihull(irat(0, 10000), irat(1, 10000)), 8.5, 0, 1, &mc);
        printf("  Sabotage B1 (claim 1 mode at Newtonian eps in [0, 0.0001]):   %s\n", !rb1 ? "REJECTED (OK)" : "UNEXPECTED PASS!");
        printf("  Sabotage B2 (claim 1 mode on sub-Kaup [0.2000, 0.2001]):      %s\n", !rb2 ? "REJECTED (OK)" : "UNEXPECTED PASS!");
        printf("  Sabotage B3 (claim 0 modes on super-Kaup [0.3000, 0.3001]):   %s\n", !rb3 ? "REJECTED (OK)" : "UNEXPECTED PASS!");
        printf("  Sabotage B4 (drop K1, K2 in rescaled tail at [0, 0.0001]):    %s\n", !rb4 ? "REJECTED (OK)" : "UNEXPECTED PASS!");
        if (rb1 || rb2 || rb3 || rb4) all_ok = 0;
    }

    set_round_near();
    if (all_ok) {
        printf("\n%s\n", n_shards == 1 ? "ALL BRANCH CHECKS PASSED" : "SHARD PASSED");
        return 0;
    } else {
        printf("\nBRANCH CERTIFICATION FAILED\n");
        return 1;
    }
}
