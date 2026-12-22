/* The third reference (ADR 004): brahmanda's integrals in __float128, by methods of their own. Measured, never gated, never a golden
 * value's source. scripts/oracle/ref128.py builds and drives it.
 *
 * It shares nothing with the truth but the mathematics, written again here from the definitions:
 * - every finite integral is tanh-sinh (Takahasi & Mori 1974), its step halved until two levels agree to 2^-100, over pieces split
 *   where the integrand changes regime (decades of k, of 1 + z, of a);
 * - σ²(R) and its slope above x = kR = x_t, the larger of 6π and the first multiple of π past R (so that k is above 1 h/Mpc there,
 *   past the turnover), split the top hat's W² (and 2W W′ x) into a smooth part, integrated to infinity in t = x_t/x, and an
 *   oscillating part, summed over half periods and extrapolated by Levin's u-transform (Levin 1973), not Wynn's ε;
 * - Γ(α + 1, x) is the integral itself, and the Sachs-Wolfe difference its closed form.
 * The truth (truth/) takes the top hat's split at x = 4, adaptive Gauss-Legendre and Wynn's ε.
 *
 * Requests on stdin, one a line, numbers as the 16 hex digits of a binary64:
 *   K <C_KM_S> <GYR_S> <JULIAN_YEAR_S>                    the constants, first
 *   <id> <kind> <13 cosmology fields> <arguments>
 *   kind: s0 σ²/A_s top hat (R), s1 Gaussian (R), s2 sharp k (R), d0 the slope's integral (R), m0 m1 m2 the Gaussian moments
 *   S_p/A_s (R), chi comoving distance (z), look lookback time (z), age (z), smd stellar mass density (z), isw (z_min, z_max),
 *   lim C_l (l, z_max), sch Schechter's n(>M) (log_min, log_m0, phi_star, alpha; the fields are ignored)
 * Replies on stdout:  <id> <value as %Qa> <its estimated relative error as %.3Qe>
 */
#include <quadmath.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef __float128 Q;
typedef Q (*Fn)(void *ctx, Q x);

static Q PI, C_KM_S, GYR_S, JULIAN_YEAR_S;
static Q missed;                        /* the request's error estimate: the sum of what its unconverged pieces may be off by */

#define TOL 7.9e-31Q                    /* 2^-100 */
#define TMAX 4.25Q
#define X2 (6 * PI)

/* ── tanh-sinh ─────────────────────────────────────────────────────────────────────────────────────────────────────── */

static Q pair(Fn f, void *ctx, Q a, Q b, Q half, Q t) {
    Q x = PI / 2 * sinhq(t);
    Q ch = coshq(x);
    Q w = PI / 2 * coshq(t) / (ch * ch);
    Q d = 2 * half / (expq(2 * x) + 1);     /* the distance of the node from its end, without cancellation */
    Q s = 0;
    if (a + d != a) s += f(ctx, a + d);
    if (b - d != b) s += f(ctx, b - d);
    return w * s;
}

static Q ts(Fn f, void *ctx, Q a, Q b) {
    Q half = (b - a) / 2;
    if (half == 0) return 0;
    Q h = 0.5Q;
    Q sum = PI / 2 * f(ctx, a + half);
    for (int k = 1; k * h <= TMAX; k++) sum += pair(f, ctx, a, b, half, k * h);
    Q prev = sum * h * half;
    for (int level = 1; level <= 12; level++) {
        h /= 2;
        for (int k = 1; k * h <= TMAX; k += 2) sum += pair(f, ctx, a, b, half, k * h);
        Q est = sum * h * half;
        Q err = fabsq(est - prev);
        if (level >= 3 && err <= TOL * fabsq(est)) return est;
        if (level == 12) missed += err;
        prev = est;
    }
    return prev;
}

/* ∫ over consecutive points, which must rise. */
static Q ts_pieces(Fn f, void *ctx, const Q *p, int n) {
    Q s = 0;
    for (int i = 0; i + 1 < n; i++) s += ts(f, ctx, p[i], p[i + 1]);
    return s;
}

static int cmpq(const void *a, const void *b) {
    Q x = *(const Q *)a, y = *(const Q *)b;
    return x < y ? -1 : x > y;
}

/* ── the cosmology ─────────────────────────────────────────────────────────────────────────────────────────────────── */

typedef struct {
    Q h, om, ob, ok, orad, ns, s8, w0, wa, tc, h0si, rho, ol;
    Q theta2, omh, ag, ks_per_k;        /* Eisenstein & Hu's no-wiggle parts */
} Cosmo;

static void eh_parts(Cosmo *c) {
    Q theta = c->tc / 2.7Q;
    Q wm = c->om * c->h * c->h, wb = c->ob * c->h * c->h, fb = c->ob / c->om;
    Q s = 44.5Q * logq(9.83Q / wm) / sqrtq(1 + 10 * powq(wb, 0.75Q));
    c->theta2 = theta * theta;
    c->omh = c->om * c->h;
    c->ag = 1 - 0.328Q * logq(431 * wm) * fb + 0.38Q * logq(22.3Q * wm) * fb * fb;
    c->ks_per_k = 0.43Q * c->h * s;
}

/* T(k), Eisenstein & Hu (1998) Eqs. 26-31, k in h/Mpc. */
static Q transfer(const Cosmo *c, Q k) {
    Q ks = c->ks_per_k * k;
    Q ks2 = ks * ks;
    Q gamma = c->omh * (c->ag + (1 - c->ag) / (1 + ks2 * ks2));
    Q q = k * c->theta2 / gamma;
    Q l0 = logq(2 * M_Eq + 1.8Q * q);
    Q c0 = 14.2Q + 731 / (1 + 62.5Q * q);
    return l0 / (l0 + c0 * q * q);
}

/* Δ²(k)/A_s = k^(3 + n_s) T²/2π². */
static Q delta2(const Cosmo *c, Q k) {
    if (k == 0) return 0;
    Q t = transfer(c, k);
    return powq(k, 3 + c->ns) * t * t / (2 * PI * PI);
}

/* E² = Ω_r(1+z)⁴ + Ω_m(1+z)³ + Ω_k(1+z)² + Ω_Λ (1+z)^(3(1 + w₀ + w_a)) e^(−3 w_a z/(1+z)), as a function of 1 + z. */
static Q e2(const Cosmo *c, Q opz) {
    Q de = 1;
    if (c->w0 != -1 || c->wa != 0) de = powq(opz, 3 * (1 + c->w0 + c->wa)) * expq(-3 * c->wa * (opz - 1) / opz);
    return ((c->orad * opz + c->om) * opz + c->ok) * opz * opz + c->ol * de;
}

/* Carroll, Press & Turner (1992): (5/2) x/(x^(4/7) − y + (1 + x/2)(1 + y/70)), with x = Ω_m(z), and y all of
   E² but matter and curvature (R27). */
static Q cpt92(const Cosmo *c, Q opz) {
    Q whole = e2(c, opz), x = c->om * opz * opz * opz / whole;
    Q y = 1 - x - c->ok * opz * opz / whole;
    return 2.5Q * x / (powq(x, 4 / 7.0Q) - y + (1 + x / 2) * (1 + y / 70));
}

/* ── the windows ───────────────────────────────────────────────────────────────────────────────────────────────────── */

/* W(x) = 3(sin x − x cos x)/x³ and W′, by their series below x = 1/2: W = 3 Σ_{n≥1} (−1)^(n+1) 2n x^(2n−2)/(2n+1)!. */
static void tophat(Q x, Q *w, Q *dw) {
    if (x < 0.5Q) {
        Q x2 = x * x, term = 1, sw = 0, sd = 0, pw = 1, pd = x;
        for (int n = 1; n < 40; n++) {
            Q fact = 1;
            for (int i = 2; i <= 2 * n + 1; i++) fact *= i;
            term = (n % 2 ? 1 : -1) * 2.0Q * n / fact;
            sw += term * pw;
            if (n >= 2) {
                sd += term * (2 * n - 2) * pd;
                pd *= x2;
            }
            pw *= x2;
            if (fabsq(term * pw) < 1e-40Q) break;
        }
        *w = 3 * sw;
        *dw = 3 * sd;
        return;
    }
    Q s = sinq(x), co = cosq(x), x2 = x * x;
    *w = 3 * (s - x * co) / (x2 * x);
    *dw = 3 * ((x2 - 3) * s + 3 * x * co) / (x2 * x2);
}

/* ── σ²(R), its slope, the moments ─────────────────────────────────────────────────────────────────────────────────── */

typedef struct {
    const Cosmo *c;
    Q r, x0;
    int kind;                           /* 0 W², 1 e^(−y²) (the Gaussian), 2 nothing (sharp k), 3 2W W′ x, 4 y² e^(−y²), 5 y⁴ e^(−y²) */
} Sig;

/* The integrand over k, d ln k = dk/k. */
static Q sig_low(void *p, Q k) {
    Sig *s = p;
    if (k == 0) return 0;
    Q x = k * s->r, w, dw, y2 = x * x;
    Q d = delta2(s->c, k) / k;
    switch (s->kind) {
    case 0: tophat(x, &w, &dw); return d * w * w;
    case 3: tophat(x, &w, &dw); return d * 2 * w * dw * x;
    case 1: return d * expq(-y2);
    case 4: return d * y2 * expq(-y2);
    case 5: return d * y2 * y2 * expq(-y2);
    default: return d;
    }
}

/* The smooth part's integrand over t, x = x_t/t: Δ²(x/R) N(x)/t. */
static Q sig_smooth(void *p, Q t) {
    Sig *s = p;
    if (t == 0) return 0;
    Q x = s->x0 / t, x2 = x * x, x6 = x2 * x2 * x2;
    Q n = s->kind == 0 ? 4.5Q * (x2 + 1) / x6 : -9 * (2 * x2 + 3) / x6;
    return delta2(s->c, x / s->r) * n / t;
}

/* The oscillating part's integrand over x: Δ²(x/R) O(x)/x. */
static Q sig_osc(void *p, Q x) {
    Sig *s = p;
    Q x2 = x * x, x6 = x2 * x2 * x2, c2 = cosq(2 * x), s2 = sinq(2 * x);
    Q o = s->kind == 0 ? 4.5Q * ((x2 - 1) * c2 - 2 * x * s2) / x6 : 9 * ((3 - 4 * x2) * c2 + (6 * x - x2 * x) * s2) / x6;
    return delta2(s->c, x / s->r) * o / x;
}

/* Levin's u-transform of the partial sums S_0 … S_n with terms a_j, β = 1: the estimates for k = 2, 3, … until two agree. */
static Q levin(const Q *sums, const Q *terms, int n, Q *err) {
    Q prev = sums[n - 1], best = prev;
    *err = 1;
    for (int k = 2; k < n - 1; k++) {
        Q num = 0, den = 0, binom = 1;
        for (int j = 0; j <= k; j++) {
            Q omega = (2 + j) * terms[1 + j];         /* (β + n) a_n, n = 1 + j */
            Q f = binom * powq((Q)(2 + j) / (2 + k), k - 1) / omega;
            if (j % 2) f = -f;
            num += f * sums[1 + j];
            den += f;
            binom = binom * (k - j) / (j + 1);
        }
        Q est = num / den;
        Q e = fabsq(est - prev) / fabsq(est);
        if (e < *err) {
            *err = e;
            best = est;
        }
        prev = est;
    }
    return best;
}

#define HALVES 48

static Q sigma_integral(const Cosmo *c, Q r, int kind) {
    Q xt = r > X2 ? ceilq(r / PI) * PI : X2;                 /* the tail's start: k = x_t/R above 1 h/Mpc */
    Sig s = {c, r, xt, kind};
    static Q pts[1200];
    int n = 0;
    Q top = kind == 2 ? 1 / r : kind == 1 || kind >= 4 ? 13 / r : xt / r;
    pts[n++] = 0;
    for (int j = -12; j < 6; j++) {
        Q k = powq(10, j);
        if (k < top) pts[n++] = k;
    }
    if (kind == 0 || kind == 3)
        for (int j = 1; j * PI / 2 < xt && n < 1100; j++) pts[n++] = j * PI / 2 / r;
    if (kind == 1 || kind >= 4)
        for (int j = 1; j < 13; j++) pts[n++] = j / r;
    pts[n++] = top;
    qsort(pts, n, sizeof(Q), cmpq);
    int m = 1;
    for (int i = 1; i < n; i++)
        if (pts[i] > pts[m - 1]) pts[m++] = pts[i];
    Q low = ts_pieces(sig_low, &s, pts, m);
    if (kind != 0 && kind != 3) return low;
    Q tp[40];
    int nt = 0;
    tp[nt++] = 0;
    for (int j = 30; j >= 1; j--) tp[nt++] = powq(10, -j);
    tp[nt++] = 1;
    Q smooth = ts_pieces(sig_smooth, &s, tp, nt);
    Q sums[HALVES], terms[HALVES], acc = 0, err;
    for (int j = 0; j < HALVES; j++) {
        terms[j] = ts(sig_osc, &s, xt + j * PI / 2, xt + (j + 1) * PI / 2);
        acc += terms[j];
        sums[j] = acc;
    }
    Q osc = levin(sums, terms, HALVES, &err);
    Q total = low + smooth + osc;
    missed += err * fabsq(osc);
    return total;
}

/* ── distances, times, the stellar mass density, the Sachs-Wolfe difference ─────────────────────────────────────────── */

typedef struct {
    const Cosmo *c;
    int power;
} Bg;

static Q over_e(void *p, Q z) {
    Bg *b = p;
    Q opz = 1 + z, e = sqrtq(e2(b->c, opz));
    return b->power ? 1 / (opz * e) : 1 / e;
}

static Q over_e_z(const Cosmo *c, Q z, int power) {
    Bg b = {c, power};
    Q pts[64];
    int n = 0;
    pts[n++] = 0;
    for (Q edge = 10; edge - 1 < z && n < 60; edge *= 10) pts[n++] = edge - 1;
    pts[n++] = z;
    return ts_pieces(over_e, &b, pts, n);
}

static Q age_f(void *p, Q a) {
    const Cosmo *c = p;
    if (a == 0) return 0;
    return 1 / (a * sqrtq(e2(c, 1 / a)));
}

static Q age(const Cosmo *c, Q z) {
    Q a = 1 / (1 + z), pts[64];
    int n = 0;
    pts[n++] = 0;
    for (int k = 40; k >= 1; k--) {
        Q edge = powq(10, -k);
        if (edge < a) pts[n++] = edge;
    }
    pts[n++] = a;
    return ts_pieces(age_f, (void *)c, pts, n) / (c->h0si * GYR_S);
}

static Q sfr(Q z) {
    Q opz = 1 + z;
    return 0.015Q * powq(opz, 2.7Q) / (1 + powq(opz / 2.9Q, 5.6Q));
}

static Q smd_f(void *p, Q z) {
    const Cosmo *c = p;
    return sfr(z) / ((1 + z) * c->h0si * JULIAN_YEAR_S * sqrtq(e2(c, 1 + z)));
}

static Q smd(const Cosmo *c, Q z) {
    Q pts[8];
    int n = 0;
    pts[n++] = z;
    for (int s = 1; s <= 4; s *= 2)
        if (s > z) pts[n++] = s;
    pts[n++] = 10;
    return ts_pieces(smd_f, (void *)c, pts, n);
}

/* 2[Φ(z_min) − Φ(z_max)], Φ = (1 + z) D(z)/D(0) = cpt92(z)/cpt92(0). */
static Q isw(const Cosmo *c, Q z0, Q z1) {
    return 2 * (cpt92(c, 1 + z0) - cpt92(c, 1 + z1)) / cpt92(c, 1);
}

/* ── Limber's C_l ──────────────────────────────────────────────────────────────────────────────────────────────────── */

typedef struct {
    const Cosmo *c;
    Q lh, a_s, g0, c_h0;
} Lim;

static Q lim_f(void *p, Q z) {
    Lim *L = p;
    const Cosmo *c = L->c;
    if (z == 0) return 0;
    Q chi = L->c_h0 * over_e_z(c, z, 0);
    Q k = L->lh / chi / c->h;
    Q t = transfer(c, k);
    Q d = cpt92(c, 1 + z) / (1 + z) / L->g0;
    Q pk = L->a_s * powq(k, c->ns) * t * t * d * d / (c->h * c->h * c->h);
    return pk / (chi * chi) * L->c_h0 / sqrtq(e2(c, 1 + z));
}

static Q limber(const Cosmo *c, Q l, Q z_max) {
    Lim L = {c, l + 0.5Q, c->s8 * c->s8 / sigma_integral(c, 8, 0), cpt92(c, 1), C_KM_S / (100 * c->h)};
    Q pts[48];
    int n = 0;
    pts[n++] = 0;
    for (int j = 40; j >= 1; j--) pts[n++] = z_max * powq(2, -j);
    pts[n++] = z_max;
    Q chi_max = L.c_h0 * over_e_z(c, z_max, 0);
    return ts_pieces(lim_f, &L, pts, n) / (chi_max * chi_max);
}

/* ── Schechter's n(>M): φ* Γ(α + 1, x_min) = φ* ∫_x_min^∞ x^α e^(−x) dx ─────────────────────────────────────────────── */

static Q sch_f(void *p, Q x) {
    Q alpha = *(Q *)p;
    return powq(x, alpha) * expq(-x);
}

static Q schechter(Q log_min, Q log_m0, Q phi_star, Q alpha) {
    Q x = powq(10, log_min - log_m0), pts[80];
    int n = 0;
    pts[n++] = x;
    for (Q e = x * 2; e < 1; e *= 2) pts[n++] = e;
    for (Q e = 1; e <= 512; e *= 2)
        if (e > x) pts[n++] = e;
    if (x >= 512) pts[n++] = x + 512;
    return phi_star * ts_pieces(sch_f, &alpha, pts, n);
}

/* ── the requests ──────────────────────────────────────────────────────────────────────────────────────────────────── */

static Q word(char **p) {
    char *end;
    uint64_t u = strtoull(*p, &end, 16);
    *p = end;
    double d;
    memcpy(&d, &u, 8);
    return d;
}

int main(void) {
    PI = M_PIq;
    char line[4096];
    while (fgets(line, sizeof line, stdin)) {
        char *p = line, id[64], kind[8];
        int used;
        if (line[0] == 'K') {
            p++;
            C_KM_S = word(&p);
            GYR_S = word(&p);
            JULIAN_YEAR_S = word(&p);
            continue;
        }
        if (sscanf(p, "%63s %7s%n", id, kind, &used) != 2) continue;
        p += used;
        Cosmo c;
        Q *f = &c.h;
        for (int i = 0; i < 13; i++) f[i] = word(&p);
        if (strcmp(kind, "sch") != 0) eh_parts(&c);
        Q a = word(&p), b = word(&p), v = 0;
        missed = 0;
        if (kind[0] == 's' && kind[1] != 'c' && kind[1] != 'm') v = sigma_integral(&c, a, kind[1] - '0');
        else if (!strcmp(kind, "d0")) v = sigma_integral(&c, a, 3);
        else if (kind[0] == 'm') v = sigma_integral(&c, a, kind[1] == '0' ? 1 : kind[1] == '1' ? 4 : 5);
        else if (!strcmp(kind, "chi")) v = C_KM_S / (100 * c.h) * over_e_z(&c, a, 0);
        else if (!strcmp(kind, "look")) v = over_e_z(&c, a, 1) / (c.h0si * GYR_S);
        else if (!strcmp(kind, "age")) v = age(&c, a);
        else if (!strcmp(kind, "smd")) v = smd(&c, a);
        else if (!strcmp(kind, "isw")) v = isw(&c, a, b);
        else if (!strcmp(kind, "lim")) v = limber(&c, a, b);
        else if (!strcmp(kind, "sch")) {
            Q phi_star = word(&p), alpha = word(&p);     /* one at a time: C leaves the order of arguments open */
            v = schechter(a, b, phi_star, alpha);
        }
        else {
            printf("%s error unknown kind %s\n", id, kind);
            continue;
        }
        char text[128], err[64];
        quadmath_snprintf(text, sizeof text, "%Qa", v);
        quadmath_snprintf(err, sizeof err, "%.3Qe", v == 0 ? missed : missed / fabsq(v));
        printf("%s %s %s\n", id, text, err);
        fflush(stdout);
    }
    return 0;
}
