/* The σ²(R) truth in C and MPFR at 256 bits: truth/power.py's integrals, transcribed, for speed (ADR 004; scripts/oracle/README).
 *
 * σ²(R)/A_s = ∫₀^∞ Δ²(k) W²(kR) d ln k, Δ²(k) = k^(3+n_s) T²(k)/2π², T the Eisenstein-Hu no-wiggle fit; and the slope's integral of
 * Δ²(k) 2W W′ x. Each is taken as truth/power.py takes it: below x = kR = 4 by 24-point Gauss-Legendre over decades of ln k, each
 * piece accepted when it agrees with its halves to 2^-tol; above, the window split exactly into a smooth part N and an oscillating
 * part O; N over s = ln(x/4) in pieces [0,1], [1,2], [2,4], … until one is below 2^-stop of the sum; O over half periods by
 * 16-point Gauss-Legendre, the partial sums extrapolated by Wynn's ε every 4 terms from the 13th until two estimates agree to 2^-tol.
 *
 * Requests on stdin, one a line:  <id> <kind> <tol> <stop> <R> <omega_m> <omega_b> <h> <t_cmb> <n_s>
 *   kind: 0 top hat, 1 Gaussian, 2 sharp k, 3 the top hat's slope integral, 4 and 5 the Gaussian moments with y² and y⁴ (Halofit's
 *   S₁ and S₂). Numbers as decimal texts, read exactly at 256 bits.
 * Replies on stdout:  <id> <value, 80 significant digits>   or   <id> error <why>
 */
#include <mpfr.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define PREC 256
#define R MPFR_RNDN

typedef struct {
    mpfr_t theta2, omh, ag, ks_per_k, power, two_pi2, r;
    int kind;
} Ctx;

static mpfr_t TOL, STOP, PI_, E_, X1_;
static mpfr_t GL24X[24], GL24W[24], GL16X[16], GL16W[16];

static void init(mpfr_t x) { mpfr_init2(x, PREC); }

static void legendre_nodes(int n, mpfr_t *xs, mpfr_t *ws) {
    mpfr_t x, p0, p1, p2, dp, t, step, tiny;
    init(x); init(p0); init(p1); init(p2); init(dp); init(t); init(step); init(tiny);
    mpfr_set_ui_2exp(tiny, 1, -(PREC + 8), R);
    for (int i = 0; i < n; i++) {
        mpfr_set_d(t, (i + 0.75) / (n + 0.5), R);
        mpfr_mul(t, t, PI_, R);
        mpfr_cos(x, t, R);
        for (int it = 0; it < 100; it++) {
            mpfr_set_ui(p0, 1, R);
            mpfr_set(p1, x, R);
            for (int j = 2; j <= n; j++) {
                mpfr_mul(p2, x, p1, R);
                mpfr_mul_ui(p2, p2, 2 * j - 1, R);
                mpfr_mul_ui(t, p0, j - 1, R);
                mpfr_sub(p2, p2, t, R);
                mpfr_div_ui(p2, p2, j, R);
                mpfr_set(p0, p1, R);
                mpfr_set(p1, p2, R);
            }
            mpfr_mul(dp, x, p1, R);
            mpfr_sub(dp, dp, p0, R);
            mpfr_mul_ui(dp, dp, n, R);
            mpfr_sqr(t, x, R);
            mpfr_sub_ui(t, t, 1, R);
            mpfr_div(dp, dp, t, R);
            mpfr_div(step, p1, dp, R);
            mpfr_sub(x, x, step, R);
            mpfr_abs(step, step, R);
            if (mpfr_cmp(step, tiny) < 0) break;
        }
        mpfr_set_ui(p0, 1, R);
        mpfr_set(p1, x, R);
        for (int j = 2; j <= n; j++) {
            mpfr_mul(p2, x, p1, R);
            mpfr_mul_ui(p2, p2, 2 * j - 1, R);
            mpfr_mul_ui(t, p0, j - 1, R);
            mpfr_sub(p2, p2, t, R);
            mpfr_div_ui(p2, p2, j, R);
            mpfr_set(p0, p1, R);
            mpfr_set(p1, p2, R);
        }
        mpfr_mul(dp, x, p1, R);
        mpfr_sub(dp, dp, p0, R);
        mpfr_mul_ui(dp, dp, n, R);
        mpfr_sqr(t, x, R);
        mpfr_sub_ui(t, t, 1, R);
        mpfr_div(dp, dp, t, R);
        init(xs[i]); init(ws[i]);
        mpfr_set(xs[i], x, R);
        mpfr_sqr(t, x, R);
        mpfr_ui_sub(t, 1, t, R);
        mpfr_sqr(p2, dp, R);
        mpfr_mul(t, t, p2, R);
        mpfr_ui_div(ws[i], 2, t, R);
    }
    mpfr_clear(x); mpfr_clear(p0); mpfr_clear(p1); mpfr_clear(p2); mpfr_clear(dp); mpfr_clear(t); mpfr_clear(step); mpfr_clear(tiny);
}

/* Δ²(k)/A_s */
static void delta2(mpfr_t out, const mpfr_t k, Ctx *c) {
    mpfr_t ks, g, q, l0, c0, t, u;
    init(ks); init(g); init(q); init(l0); init(c0); init(t); init(u);
    mpfr_mul(ks, c->ks_per_k, k, R);
    mpfr_pow_ui(t, ks, 4, R);
    mpfr_add_ui(t, t, 1, R);
    mpfr_ui_sub(u, 1, c->ag, R);
    mpfr_div(t, u, t, R);
    mpfr_add(t, t, c->ag, R);
    mpfr_mul(g, c->omh, t, R);                    /* Γ_eff */
    mpfr_mul(q, k, c->theta2, R);
    mpfr_div(q, q, g, R);
    mpfr_mul_ui(l0, E_, 2, R);
    mpfr_set_str(t, "1.8", 10, R);
    mpfr_mul(t, t, q, R);
    mpfr_add(l0, l0, t, R);
    mpfr_log(l0, l0, R);
    mpfr_set_str(t, "62.5", 10, R);
    mpfr_mul(t, t, q, R);
    mpfr_add_ui(t, t, 1, R);
    mpfr_ui_div(c0, 731, t, R);
    mpfr_set_str(t, "14.2", 10, R);
    mpfr_add(c0, c0, t, R);
    mpfr_sqr(t, q, R);
    mpfr_mul(t, t, c0, R);
    mpfr_add(t, t, l0, R);
    mpfr_div(t, l0, t, R);                        /* T */
    mpfr_sqr(t, t, R);
    mpfr_pow(u, k, c->power, R);
    mpfr_mul(out, u, t, R);
    mpfr_div(out, out, c->two_pi2, R);
    mpfr_clear(ks); mpfr_clear(g); mpfr_clear(q); mpfr_clear(l0); mpfr_clear(c0); mpfr_clear(t); mpfr_clear(u);
}

/* W(x) and W′(x): the series below |x| = 1e-6, else the closed forms */
static void tophat(mpfr_t w, mpfr_t dw, const mpfr_t x) {
    mpfr_t s, cs, t, u, ax, lim;
    init(s); init(cs); init(t); init(u); init(ax); init(lim);
    mpfr_abs(ax, x, R);
    mpfr_set_str(lim, "1e-6", 10, R);
    if (mpfr_cmp(ax, lim) < 0) {
        mpfr_t y, pw, term, fact, tiny;
        init(y); init(pw); init(term); init(fact); init(tiny);
        mpfr_sqr(y, x, R);
        mpfr_set_ui(w, 0, R);
        mpfr_set_ui(dw, 0, R);
        mpfr_set_ui(pw, 1, R);
        mpfr_set_ui_2exp(tiny, 1, -300, R);
        for (int k = 0; k < 60; k++) {
            /* c_k = (−1)^k 3(2k + 2)/(2k + 3)! */
            mpfr_fac_ui(fact, 2 * k + 3, R);
            mpfr_set_ui(term, 3 * (2 * k + 2), R);
            mpfr_div(term, term, fact, R);
            if (k & 1) mpfr_neg(term, term, R);
            mpfr_mul(u, term, pw, R);             /* c_k x^2k */
            mpfr_add(w, w, u, R);
            if (k > 0) {                          /* 2k c_k x^(2k−1) */
                mpfr_mul_ui(t, u, 2 * k, R);
                mpfr_div(t, t, x, R);
                mpfr_add(dw, dw, t, R);
            }
            mpfr_abs(u, u, R);
            mpfr_abs(t, w, R);
            mpfr_mul(t, t, tiny, R);
            if (k > 2 && mpfr_cmp(u, t) <= 0) break;
            mpfr_mul(pw, pw, y, R);
        }
        mpfr_clear(y); mpfr_clear(pw); mpfr_clear(term); mpfr_clear(fact); mpfr_clear(tiny);
    } else {
        mpfr_sin_cos(s, cs, x, R);
        mpfr_mul(t, x, cs, R);
        mpfr_sub(t, s, t, R);
        mpfr_mul_ui(t, t, 3, R);
        mpfr_pow_ui(u, x, 3, R);
        mpfr_div(w, t, u, R);
        mpfr_sqr(t, x, R);
        mpfr_sub_ui(t, t, 3, R);
        mpfr_mul(t, t, s, R);
        mpfr_mul(u, x, cs, R);
        mpfr_mul_ui(u, u, 3, R);
        mpfr_add(t, t, u, R);
        mpfr_mul_ui(t, t, 3, R);
        mpfr_pow_ui(u, x, 4, R);
        mpfr_div(dw, t, u, R);
    }
    mpfr_clear(s); mpfr_clear(cs); mpfr_clear(t); mpfr_clear(u); mpfr_clear(ax); mpfr_clear(lim);
}

typedef void (*Fn)(mpfr_t, const mpfr_t, Ctx *);

/* below X1: integrand of u = ln k */
static void f_below(mpfr_t out, const mpfr_t u, Ctx *c) {
    mpfr_t k, x, w, dw, t;
    init(k); init(x); init(w); init(dw); init(t);
    mpfr_exp(k, u, R);
    delta2(out, k, c);
    mpfr_mul(x, k, c->r, R);
    if (c->kind == 2) {                           /* sharp k: weight 1 up to x = 1, the range's end */
    } else if (c->kind == 1 || c->kind == 4 || c->kind == 5) {
        mpfr_sqr(w, x, R);
        mpfr_neg(t, w, R);
        mpfr_exp(t, t, R);
        mpfr_mul(out, out, t, R);
        if (c->kind >= 4) mpfr_mul(out, out, w, R);
        if (c->kind == 5) mpfr_mul(out, out, w, R);
    } else {
        tophat(w, dw, x);
        if (c->kind == 0) {
            mpfr_sqr(t, w, R);
        } else {
            mpfr_mul(t, w, dw, R);
            mpfr_mul(t, t, x, R);
            mpfr_mul_ui(t, t, 2, R);
        }
        mpfr_mul(out, out, t, R);
    }
    mpfr_clear(k); mpfr_clear(x); mpfr_clear(w); mpfr_clear(dw); mpfr_clear(t);
}

/* the smooth tail, over s: Δ²(x/R) N(x) with x = X1 e^s (dx/x = ds) */
static void f_smooth(mpfr_t out, const mpfr_t s, Ctx *c) {
    mpfr_t x, k, t, u;
    init(x); init(k); init(t); init(u);
    mpfr_exp(x, s, R);
    mpfr_mul(x, x, X1_, R);
    mpfr_div(k, x, c->r, R);
    delta2(out, k, c);
    mpfr_sqr(t, x, R);
    mpfr_pow_ui(u, x, 6, R);
    if (c->kind == 0) {                           /* (9/2)(x² + 1)/x⁶ */
        mpfr_add_ui(t, t, 1, R);
        mpfr_mul_ui(t, t, 9, R);
        mpfr_div_ui(t, t, 2, R);
    } else {                                      /* −9(2x² + 3)/x⁶ */
        mpfr_mul_ui(t, t, 2, R);
        mpfr_add_ui(t, t, 3, R);
        mpfr_mul_si(t, t, -9, R);
    }
    mpfr_div(t, t, u, R);
    mpfr_mul(out, out, t, R);
    mpfr_clear(x); mpfr_clear(k); mpfr_clear(t); mpfr_clear(u);
}

/* the oscillating tail, over x: Δ²(x/R) O(x)/x */
static void f_osc(mpfr_t out, const mpfr_t x, Ctx *c) {
    mpfr_t k, s2, c2, t, u, x2;
    init(k); init(s2); init(c2); init(t); init(u); init(x2);
    mpfr_div(k, x, c->r, R);
    delta2(out, k, c);
    mpfr_mul_ui(t, x, 2, R);
    mpfr_sin_cos(s2, c2, t, R);
    mpfr_sqr(x2, x, R);
    if (c->kind == 0) {                           /* (9/2)((x² − 1) cos 2x − 2x sin 2x)/x⁶ */
        mpfr_sub_ui(t, x2, 1, R);
        mpfr_mul(t, t, c2, R);
        mpfr_mul(u, x, s2, R);
        mpfr_mul_ui(u, u, 2, R);
        mpfr_sub(t, t, u, R);
        mpfr_mul_ui(t, t, 9, R);
        mpfr_div_ui(t, t, 2, R);
    } else {                                      /* 9((3 − 4x²) cos 2x + (6x − x³) sin 2x)/x⁶ */
        mpfr_mul_ui(t, x2, 4, R);
        mpfr_ui_sub(t, 3, t, R);
        mpfr_mul(t, t, c2, R);
        mpfr_mul(u, x2, x, R);
        mpfr_neg(u, u, R);
        mpfr_t v;
        init(v);
        mpfr_mul_ui(v, x, 6, R);
        mpfr_add(u, u, v, R);
        mpfr_clear(v);
        mpfr_mul(u, u, s2, R);
        mpfr_add(t, t, u, R);
        mpfr_mul_ui(t, t, 9, R);
    }
    mpfr_pow_ui(u, x, 7, R);
    mpfr_div(t, t, u, R);
    mpfr_mul(out, out, t, R);
    mpfr_clear(k); mpfr_clear(s2); mpfr_clear(c2); mpfr_clear(t); mpfr_clear(u); mpfr_clear(x2);
}

static void gl(mpfr_t out, Fn f, const mpfr_t a, const mpfr_t b, int n, Ctx *c) {
    mpfr_t half, mid, x, v, acc;
    init(half); init(mid); init(x); init(v); init(acc);
    mpfr_sub(half, b, a, R);
    mpfr_div_2ui(half, half, 1, R);
    mpfr_add(mid, a, b, R);
    mpfr_div_2ui(mid, mid, 1, R);
    mpfr_set_ui(acc, 0, R);
    mpfr_t *xs = n == 24 ? GL24X : GL16X, *ws = n == 24 ? GL24W : GL16W;
    for (int i = 0; i < n; i++) {
        mpfr_mul(x, half, xs[i], R);
        mpfr_add(x, x, mid, R);
        f(v, x, c);
        mpfr_mul(v, v, ws[i], R);
        mpfr_add(acc, acc, v, R);
    }
    mpfr_mul(out, acc, half, R);
    mpfr_clear(half); mpfr_clear(mid); mpfr_clear(x); mpfr_clear(v); mpfr_clear(acc);
}

static int gl_adaptive(mpfr_t out, Fn f, const mpfr_t a, const mpfr_t b, const mpfr_t *whole, int depth, Ctx *c) {
    mpfr_t w, mid, left, right, both, d, t;
    init(w); init(mid); init(left); init(right); init(both); init(d); init(t);
    if (whole) mpfr_set(w, *whole, R); else gl(w, f, a, b, 24, c);
    mpfr_add(mid, a, b, R);
    mpfr_div_2ui(mid, mid, 1, R);
    gl(left, f, a, mid, 24, c);
    gl(right, f, mid, b, 24, c);
    mpfr_add(both, left, right, R);
    mpfr_sub(d, both, w, R);
    mpfr_abs(d, d, R);
    mpfr_abs(t, both, R);
    mpfr_mul(t, t, TOL, R);
    mpfr_t floor_;
    init(floor_);
    mpfr_set_ui_2exp(floor_, 1, -600, R);
    mpfr_add(t, t, floor_, R);
    mpfr_clear(floor_);
    int rc = 0;
    if (mpfr_cmp(d, t) <= 0) {
        mpfr_set(out, both, R);
    } else if (depth > 40) {
        rc = 1;
    } else {
        mpfr_t l2, r2;
        init(l2); init(r2);
        rc = gl_adaptive(l2, f, a, mid, (const mpfr_t *)&left, depth + 1, c);
        if (!rc) rc = gl_adaptive(r2, f, mid, b, (const mpfr_t *)&right, depth + 1, c);
        mpfr_add(out, l2, r2, R);
        mpfr_clear(l2); mpfr_clear(r2);
    }
    mpfr_clear(w); mpfr_clear(mid); mpfr_clear(left); mpfr_clear(right); mpfr_clear(both); mpfr_clear(d); mpfr_clear(t);
    return rc;
}

static int small_piece(const mpfr_t piece, const mpfr_t total) {
    mpfr_t a, b;
    init(a); init(b);
    mpfr_abs(a, piece, R);
    mpfr_abs(b, total, R);
    mpfr_mul(b, b, STOP, R);
    int r = mpfr_cmp(a, b) <= 0;
    mpfr_clear(a); mpfr_clear(b);
    return r;
}

/* ∫₀^k_hi f(k) dk/k over u = ln k, decades downward until one is below 2^-stop of the sum */
static int below(mpfr_t out, const mpfr_t k_hi, Ctx *c) {
    mpfr_t hi, lo, step, piece;
    init(hi); init(lo); init(step); init(piece);
    mpfr_log(hi, k_hi, R);
    mpfr_set_ui(step, 10, R);
    mpfr_log(step, step, R);
    mpfr_set_ui(out, 0, R);
    int rc = 1;
    for (int j = 0; j < 400; j++) {
        mpfr_sub(lo, hi, step, R);
        if (gl_adaptive(piece, f_below, lo, hi, NULL, 0, c)) break;
        mpfr_add(out, out, piece, R);
        if (j >= 2 && small_piece(piece, out)) { rc = 0; break; }
        mpfr_set(hi, lo, R);
    }
    mpfr_clear(hi); mpfr_clear(lo); mpfr_clear(step); mpfr_clear(piece);
    return rc;
}

static int smooth_tail(mpfr_t out, Ctx *c) {
    mpfr_t lo, hi, piece;
    init(lo); init(hi); init(piece);
    mpfr_set_ui(lo, 0, R);
    mpfr_set_ui(hi, 1, R);
    int rc = gl_adaptive(out, f_smooth, lo, hi, NULL, 0, c);
    mpfr_set_ui(lo, 1, R);
    for (int j = 0; !rc && j < 60; j++) {
        mpfr_mul_2ui(hi, lo, 1, R);
        if (gl_adaptive(piece, f_smooth, lo, hi, NULL, 0, c)) { rc = 1; break; }
        mpfr_add(out, out, piece, R);
        if (small_piece(piece, out)) break;
        mpfr_set(lo, hi, R);
        if (j == 59) rc = 1;
    }
    mpfr_clear(lo); mpfr_clear(hi); mpfr_clear(piece);
    return rc;
}

/* Wynn's ε over sums[0..n): the last even column's last entry */
static void wynn(mpfr_t best, mpfr_t *sums, int n) {
    mpfr_t *prev = malloc(sizeof(mpfr_t) * (n + 1)), *cur = malloc(sizeof(mpfr_t) * n), *nxt = malloc(sizeof(mpfr_t) * n);
    for (int i = 0; i <= n; i++) { init(prev[i]); mpfr_set_ui(prev[i], 0, R); }
    for (int i = 0; i < n; i++) { init(cur[i]); mpfr_set(cur[i], sums[i], R); init(nxt[i]); }
    int len = n;
    mpfr_set(best, cur[len - 1], R);
    mpfr_t d;
    init(d);
    for (int col = 1; col < n; col++) {
        int nl = len - 1;
        int done = 0;
        for (int i = 0; i < nl; i++) {
            mpfr_sub(d, cur[i + 1], cur[i], R);
            if (mpfr_zero_p(d)) { mpfr_set(best, cur[i + 1], R); done = 1; break; }
            mpfr_ui_div(d, 1, d, R);
            mpfr_add(nxt[i], prev[i + 1], d, R);
        }
        if (done) break;
        for (int i = 0; i < len; i++) mpfr_set(prev[i], cur[i], R);
        for (int i = 0; i < nl; i++) mpfr_set(cur[i], nxt[i], R);
        len = nl;
        if (col % 2 == 0 && len > 0) mpfr_set(best, cur[len - 1], R);
        if (len < 2) break;
    }
    mpfr_clear(d);
    for (int i = 0; i <= n; i++) mpfr_clear(prev[i]);
    for (int i = 0; i < n; i++) { mpfr_clear(cur[i]); mpfr_clear(nxt[i]); }
    free(prev); free(cur); free(nxt);
}

static int osc_tail(mpfr_t out, Ctx *c) {
    enum { MAX = 400 };
    mpfr_t *sums = malloc(sizeof(mpfr_t) * MAX);
    mpfr_t half, a, b, piece, total, est, prev, d, t, floor_;
    init(half); init(a); init(b); init(piece); init(total); init(est); init(prev); init(d); init(t); init(floor_);
    mpfr_div_2ui(half, PI_, 1, R);
    mpfr_set_ui(total, 0, R);
    mpfr_set_ui_2exp(floor_, 1, -400, R);
    int have_prev = 0, rc = 1, n = 0;
    for (int j = 0; j < MAX; j++) {
        mpfr_mul_ui(a, half, j, R);
        mpfr_add(a, a, X1_, R);
        mpfr_add(b, a, half, R);
        gl(piece, f_osc, a, b, 16, c);
        mpfr_add(total, total, piece, R);
        init(sums[n]);
        mpfr_set(sums[n], total, R);
        n++;
        if (j >= 12 && j % 4 == 3) {
            int m = n > 24 ? 24 : n;
            wynn(est, sums + (n - m), m);
            if (have_prev) {
                mpfr_sub(d, est, prev, R);
                mpfr_abs(d, d, R);
                mpfr_abs(t, est, R);
                mpfr_mul(t, t, TOL, R);
                mpfr_add(t, t, floor_, R);
                if (mpfr_cmp(d, t) <= 0) { mpfr_set(out, est, R); rc = 0; break; }
            }
            mpfr_set(prev, est, R);
            have_prev = 1;
        }
    }
    for (int i = 0; i < n; i++) mpfr_clear(sums[i]);
    free(sums);
    mpfr_clear(half); mpfr_clear(a); mpfr_clear(b); mpfr_clear(piece); mpfr_clear(total); mpfr_clear(est); mpfr_clear(prev);
    mpfr_clear(d); mpfr_clear(t); mpfr_clear(floor_);
    return rc;
}

static void ctx_init(Ctx *c, const char *rr, const char *om, const char *ob, const char *h, const char *tc, const char *ns, int kind) {
    mpfr_t omega_m, omega_b, hh, t_cmb, n_s, theta, wm, wb, fb, s, t, u;
    init(c->theta2); init(c->omh); init(c->ag); init(c->ks_per_k); init(c->power); init(c->two_pi2); init(c->r);
    init(omega_m); init(omega_b); init(hh); init(t_cmb); init(n_s); init(theta); init(wm); init(wb); init(fb); init(s); init(t); init(u);
    mpfr_set_str(c->r, rr, 10, R);
    mpfr_set_str(omega_m, om, 10, R);
    mpfr_set_str(omega_b, ob, 10, R);
    mpfr_set_str(hh, h, 10, R);
    mpfr_set_str(t_cmb, tc, 10, R);
    mpfr_set_str(n_s, ns, 10, R);
    c->kind = kind;
    mpfr_mul_ui(t, t_cmb, 10, R);
    mpfr_div_ui(theta, t, 27, R);                 /* T/2.7 */
    mpfr_sqr(c->theta2, theta, R);
    mpfr_mul(wm, omega_m, hh, R);
    mpfr_mul(wm, wm, hh, R);
    mpfr_mul(wb, omega_b, hh, R);
    mpfr_mul(wb, wb, hh, R);
    mpfr_div(fb, omega_b, omega_m, R);
    mpfr_set_str(t, "9.83", 10, R);
    mpfr_div(t, t, wm, R);
    mpfr_log(t, t, R);
    mpfr_set_str(s, "44.5", 10, R);
    mpfr_mul(s, s, t, R);
    mpfr_set_ui(u, 3, R);
    mpfr_div_ui(u, u, 4, R);
    mpfr_pow(t, wb, u, R);
    mpfr_mul_ui(t, t, 10, R);
    mpfr_add_ui(t, t, 1, R);
    mpfr_sqrt(t, t, R);
    mpfr_div(s, s, t, R);                         /* s, Eq. 26 */
    mpfr_mul_ui(t, wm, 431, R);
    mpfr_log(t, t, R);
    mpfr_set_str(u, "0.328", 10, R);
    mpfr_mul(t, t, u, R);
    mpfr_mul(t, t, fb, R);
    mpfr_ui_sub(c->ag, 1, t, R);
    mpfr_set_str(u, "22.3", 10, R);
    mpfr_mul(t, u, wm, R);
    mpfr_log(t, t, R);
    mpfr_set_str(u, "0.38", 10, R);
    mpfr_mul(t, t, u, R);
    mpfr_mul(t, t, fb, R);
    mpfr_mul(t, t, fb, R);
    mpfr_add(c->ag, c->ag, t, R);                 /* α_Γ, Eq. 31 */
    mpfr_mul(c->omh, omega_m, hh, R);
    mpfr_set_str(u, "0.43", 10, R);
    mpfr_mul(c->ks_per_k, u, hh, R);
    mpfr_mul(c->ks_per_k, c->ks_per_k, s, R);
    mpfr_add_ui(c->power, n_s, 3, R);
    mpfr_sqr(c->two_pi2, PI_, R);
    mpfr_mul_ui(c->two_pi2, c->two_pi2, 2, R);
    mpfr_clear(omega_m); mpfr_clear(omega_b); mpfr_clear(hh); mpfr_clear(t_cmb); mpfr_clear(n_s); mpfr_clear(theta); mpfr_clear(wm);
    mpfr_clear(wb); mpfr_clear(fb); mpfr_clear(s); mpfr_clear(t); mpfr_clear(u);
}

static void ctx_clear(Ctx *c) {
    mpfr_clear(c->theta2); mpfr_clear(c->omh); mpfr_clear(c->ag); mpfr_clear(c->ks_per_k); mpfr_clear(c->power);
    mpfr_clear(c->two_pi2); mpfr_clear(c->r);
}

int main(void) {
    mpfr_set_emin(mpfr_get_emin_min());
    mpfr_set_emax(mpfr_get_emax_max());
    init(TOL); init(STOP); init(PI_); init(E_); init(X1_);
    mpfr_const_pi(PI_, R);
    mpfr_set_ui(E_, 1, R);
    mpfr_exp(E_, E_, R);
    mpfr_set_ui(X1_, 4, R);
    legendre_nodes(24, GL24X, GL24W);
    legendre_nodes(16, GL16X, GL16W);
    char line[4096], id[64], rr[256], om[256], ob[256], h[256], tc[256], ns[256];
    int kind, tol, stop;
    while (fgets(line, sizeof line, stdin)) {
        if (sscanf(line, "%63s %d %d %d %255s %255s %255s %255s %255s %255s", id, &kind, &tol, &stop, rr, om, ob, h, tc, ns) != 10) {
            printf("? error unreadable request\n");
            fflush(stdout);
            continue;
        }
        mpfr_set_ui_2exp(TOL, 1, -tol, R);
        mpfr_set_ui_2exp(STOP, 1, -stop, R);
        Ctx c;
        ctx_init(&c, rr, om, ob, h, tc, ns, kind);
        mpfr_t out, part, khi;
        init(out); init(part); init(khi);
        int rc = 0;
        if (kind == 2) {
            mpfr_ui_div(khi, 1, c.r, R);
            rc = below(out, khi, &c);
        } else if (kind == 1 || kind == 4 || kind == 5) {
            mpfr_ui_div(khi, 30, c.r, R);
            rc = below(out, khi, &c);
        } else {
            mpfr_div(khi, X1_, c.r, R);
            rc = below(out, khi, &c);
            if (!rc) rc = smooth_tail(part, &c);
            if (!rc) mpfr_add(out, out, part, R);
            if (!rc) rc = osc_tail(part, &c);
            if (!rc) mpfr_add(out, out, part, R);
        }
        if (rc) printf("%s error no convergence\n", id);
        else mpfr_printf("%s %.80Re\n", id, out);
        fflush(stdout);
        mpfr_clear(out); mpfr_clear(part); mpfr_clear(khi);
        ctx_clear(&c);
    }
    return 0;
}
