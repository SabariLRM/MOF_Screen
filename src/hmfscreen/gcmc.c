/* Grand canonical Monte Carlo of a rigid guest with several conformers in a rigid periodic framework. Energies in kelvin.
   Host-guest: the sum of widom.c, with the reciprocal potential read from the coefficients of a periodic cubic spline.
   Guest-guest: truncated Lennard-Jones and damped, force-shifted Coulomb (Fennell and Gezelter 2006, 10.1063/1.2206581).
   Insertions come from a list of placements whose density relative to uniform placement is known (sampling.c), and that
   density is divided out again, so the list decides the speed and not the answer. */
#include "widom.c"
#include "sampling.c"
#include <stdint.h>
#include <string.h>

typedef struct {
    int nk, ng, nt; const double *g, *q, *eps4, *sig2, *e4, *s2;                       /* conformers, atoms, host types; coordinates, charges, Lennard-Jones terms */
    const double *h, *hi; const int *nb; const double *lo; double w; const int *start; const double *a; const int *t; double rc, ke; const int *m; const double *phi;
    const double *H, *HI; double *ewald, *dsf;                                         /* supercell and its inverse; pair tables in r^2 */
} Sys;

static uint64_t S0, S1;
static inline double rnd(void) { uint64_t a = S0, b = S1; S0 = b; a ^= a << 23; S1 = a ^ b ^ (a >> 17) ^ (b >> 26); return ((S1 + b) >> 11) * 0x1.0p-53; }
static inline double read_table(const double *t, double r2) { double f = r2 / STEP; int l = (int)f; f -= l; return t[l] + f * (t[l + 1] - t[l]); }

static void place(const Sys *S, int k, const double *p, const double *R, double *X)
{
    const double *g = S->g + 3 * S->ng * k;
    for (int a = 0; a < S->ng; a++) for (int d = 0; d < 3; d++) X[3*a+d] = p[d] + R[3*d]*g[3*a] + R[3*d+1]*g[3*a+1] + R[3*d+2]*g[3*a+2];
}

static double host(const Sys *S, int k, const double *X)
{
    double e = 0, Y[192], s[192]; const double *q = S->q + S->ng * k, *eps = S->eps4 + S->ng * S->nt * k, *sig = S->sig2 + S->ng * S->nt * k;
    for (int a = 0; a < S->ng; a++) {
        const double *c = X + 3*a; double *f = s + 3*a;
        for (int d = 0; d < 3; d++) { f[d] = c[0]*S->hi[d] + c[1]*S->hi[3+d] + c[2]*S->hi[6+d]; f[d] -= floor(f[d]); }
        for (int d = 0; d < 3; d++) Y[3*a+d] = f[0]*S->h[d] + f[1]*S->h[3+d] + f[2]*S->h[6+d];
    }
    for (int pass = 0; pass < 2; pass++) {                       /* near neighbours first, to drop overlaps */
        double r = pass ? S->rc : S->w; e = 0;
        for (int a = 0; a < S->ng; a++) {
            const double *p = Y + 3*a; int b0[3], b1[3];
            for (int d = 0; d < 3; d++) { b0[d] = bin(p[d] - r, S->lo[d], S->w, S->nb[d]); b1[d] = bin(p[d] + r, S->lo[d], S->w, S->nb[d]); }
            for (int ix = b0[0]; ix <= b1[0]; ix++) for (int iy = b0[1]; iy <= b1[1]; iy++) {
                int row = (ix * S->nb[1] + iy) * S->nb[2];
                for (int j = S->start[row + b0[2]]; j < S->start[row + b1[2] + 1]; j++) {
                    double dx = S->a[4*j]-p[0], dy = S->a[4*j+1]-p[1], dz = S->a[4*j+2]-p[2], r2 = dx*dx + dy*dy + dz*dz; int i = a * S->nt + S->t[j];
                    if (r2 >= r * r) continue;
                    if (r2 < 1) return INFINITY;
                    if (eps[i] > 0) { double s6 = sig[i] / r2; s6 = s6 * s6 * s6; e += eps[i] * s6 * (s6 - 1); }
                    if (pass) e += S->ke * q[a] * S->a[4*j+3] * read_table(S->ewald, r2);
                }
            }
            if (e > 1e5) return INFINITY;
        }
    }
    for (int a = 0; a < S->ng; a++) {
        double W[3][4], v = 0; int I[3][4];
        for (int d = 0; d < 3; d++) {
            double p = s[3*a+d] * S->m[d], t = p - floor(p); int i = (int)floor(p) - 1;
            W[d][0] = (1-t)*(1-t)*(1-t)/6; W[d][1] = 2./3 - t*t + t*t*t/2; W[d][3] = t*t*t/6; W[d][2] = 1 - W[d][0] - W[d][1] - W[d][3];
            for (int n = 0; n < 4; n++) I[d][n] = ((i + n) % S->m[d] + S->m[d]) % S->m[d];
        }
        for (int x = 0; x < 4; x++) for (int y = 0; y < 4; y++) { const double *c = S->phi + (I[0][x] * S->m[1] + I[1][y]) * S->m[2]; v += W[0][x] * W[1][y] * (W[2][0]*c[I[2][0]] + W[2][1]*c[I[2][1]] + W[2][2]*c[I[2][2]] + W[2][3]*c[I[2][3]]); }
        e += q[a] * v;
    }
    return e;
}

/* One molecule with all others. The supercell is two cutoffs wide (to 1%), so rounding the fractional distance finds the one image that can lie inside the cutoff. */
static double others(const Sys *S, int n, const double *X, const int *kind, int skip, int k, const double *Y)
{
    int ng = S->ng, all = S->nk * ng; double e = 0, rc2 = S->rc * S->rc; const double *H = S->H, *I = S->HI, *q = S->q + ng * k;
    for (int j = 0; j < n; j++) {
        if (j == skip) continue;
        const double *Z = X + 3 * ng * j, *qj = S->q + ng * kind[j];
        for (int a = 0; a < ng; a++) {
            const double *eps = S->e4 + (k * ng + a) * all + kind[j] * ng, *sig = S->s2 + (k * ng + a) * all + kind[j] * ng;
            for (int b = 0; b < ng; b++) {
                double d0 = Y[3*a]-Z[3*b], d1 = Y[3*a+1]-Z[3*b+1], d2 = Y[3*a+2]-Z[3*b+2];
                double f0 = d0*I[0] + d1*I[3] + d2*I[6], f1 = d0*I[1] + d1*I[4] + d2*I[7], f2 = d0*I[2] + d1*I[5] + d2*I[8]; f0 -= rint(f0); f1 -= rint(f1); f2 -= rint(f2);
                d0 = f0*H[0] + f1*H[3] + f2*H[6]; d1 = f0*H[1] + f1*H[4] + f2*H[7]; d2 = f0*H[2] + f1*H[5] + f2*H[8];
                double r2 = d0*d0 + d1*d1 + d2*d2; if (r2 >= rc2) continue;
                if (r2 < 1) return INFINITY;
                if (eps[b] > 0) { double s6 = sig[b] / r2; s6 = s6 * s6 * s6; e += eps[b] * s6 * (s6 - 1); }
                e += S->ke * q[a] * qj[b] * read_table(S->dsf, r2);
            }
        }
        if (e > 1e5) return INFINITY;
    }
    return e;
}

static double log_density(const Sys *S, int ns, const double *C, const double *Q, double sx, double sw, double flat, double unit, const double *p, const double *R)
{ double o; clouds(1, p, R, ns, C, Q, S->h, S->hi, sx, sw, 49 * sx * sx, &o); return log(flat + unit * o); }

static void tables(Sys *S, double alpha, double damp)
{
    int m = (int)(S->rc * S->rc / STEP) + 3; double c = S->rc, ec = erfc(damp * c) / c, fc = ec / c + 2 * damp / sqrt(M_PI) * exp(-damp * damp * c * c) / c; S->ewald = malloc(m * sizeof(double)); S->dsf = malloc(m * sizeof(double));
    for (int i = 0; i < m; i++) { double r = sqrt((i ? i : 1) * STEP); S->ewald[i] = erfc(alpha * r) / r; S->dsf[i] = erfc(damp * r) / r - ec + fc * (r - c); }
}

/* Energies of given arrangements, for the tests: of each molecule with the host, and of all pairs. */
void check(Sys *S, double alpha, double damp, int n, const double *pos, const double *rot, const int *kind, double *uh, double *ug)
{
    double *X = malloc(3 * S->ng * n * sizeof *X); tables(S, alpha, damp); *ug = 0;
    for (int i = 0; i < n; i++) { place(S, kind[i], pos + 3*i, rot + 9*i, X + 3*S->ng*i); uh[i] = host(S, kind[i], X + 3*S->ng*i); *ug += others(S, i, X, kind, -1, kind[i], X + 3*S->ng*i); }
    free(S->ewald); free(S->dsf); free(X);
}

/* lnz[k]: log of fugacity x supercell volume / kT for conformer k. Pools: for each conformer `total` draws, of which `ok[k]` did not overlap with the host and are
   listed from offset off[k] on, with their host energy and log density. Sites and unit: see sampling.py. Returns the number of molecules left; trace gets N, host-guest and
   guest-guest energy every `every` steps.
   The number of molecules stays between nmin and nmax. eta[N] biases it, so that rare numbers are visited too. stat[N] sums the acceptance probabilities without that bias:
   of insertions, their count, of removals, their count. Their ratios give the odds of N+1 against N whatever the bias (transition-matrix Monte Carlo, 10.1063/1.1572463). */
int gcmc(Sys *S, double alpha, double damp, double T, const double *lnz, int cells0, int cells1, int cells2, int total, const int *ok, const int *off, const double *P, const double *Q, const double *U, const double *L,
         int ns, const double *C, const double *Cr, double sx, double sw, double flat, double unit, int64_t steps, int64_t every, uint64_t seed, int nmin, int nmax, const double *eta, double *stat, int n, double *pos, double *rot, int *kind, double *trace, int64_t *count)
{
    int ng = S->ng, nk = S->nk, mult[3] = {cells0, cells1, cells2}; double *X = malloc(3 * ng * nmax * sizeof *X), *uh = malloc(nmax * sizeof *uh), Y[192], p[3], R[9]; tables(S, alpha, damp);
    S0 = seed * 0x9E3779B97F4A7C15ull + 1; S1 = seed ^ 0xD1B54A32D192ED03ull; for (int i = 0; i < 64; i++) rnd();
    for (int i = 0; i < n; i++) { place(S, kind[i], pos + 3*i, rot + 9*i, X + 3*ng*i); uh[i] = host(S, kind[i], X + 3*ng*i); }
#define DENSITY(k, x, r) log_density(S, ns, C + 3*ns*(k), Cr + 9*ns*(k), sx, sw, flat, unit, x, r)
#define KEEP(i, k, u) do { memcpy(X + 3*ng*(i), Y, 3*ng*sizeof *Y); memcpy(pos + 3*(i), p, sizeof p); memcpy(rot + 9*(i), R, sizeof R); kind[i] = k; uh[i] = u; } while (0)
    for (int64_t s = 0; s < steps; s++) {
        double c = rnd(); int what = c < 0.25 ? 0 : c < 0.35 ? 1 : c < 0.5 ? 2 : c < 0.75 ? 3 : 4, i = n ? (int)(rnd() * n) : -1, k = 0; double u = 0, a = 0; count[2*what]++;
        if (what < 3 && !n) goto record;
        if (what == 0) {                                        /* shift and turn a little */
            double w[3], t = 0, K[9]; k = kind[i]; for (int d = 0; d < 3; d++) { p[d] = pos[3*i+d] + 0.6 * (rnd() - 0.5); w[d] = 0.6 * (rnd() - 0.5); t += w[d]*w[d]; }
            t = sqrt(t) + 1e-12; for (int d = 0; d < 3; d++) w[d] /= t;
            double co = cos(t), si = sin(t), v = 1 - co; double M[9] = {co + w[0]*w[0]*v, w[0]*w[1]*v - w[2]*si, w[0]*w[2]*v + w[1]*si, w[1]*w[0]*v + w[2]*si, co + w[1]*w[1]*v, w[1]*w[2]*v - w[0]*si, w[2]*w[0]*v - w[1]*si, w[2]*w[1]*v + w[0]*si, co + w[2]*w[2]*v}; memcpy(K, rot + 9*i, sizeof K);
            for (int r = 0; r < 3; r++) for (int q = 0; q < 3; q++) R[3*r+q] = M[3*r]*K[q] + M[3*r+1]*K[3+q] + M[3*r+2]*K[6+q];
        } else if (what == 1) {                                 /* another conformer in the same place */
            if (nk == 1) goto record;
            k = (kind[i] + 1 + (int)(rnd() * (nk - 1))) % nk; memcpy(p, pos + 3*i, sizeof p); memcpy(R, rot + 9*i, sizeof R); a = lnz[k] - lnz[kind[i]];
        } else if (what < 4) {                                  /* 2: take one out and put it elsewhere; 3: add one */
            k = (int)(rnd() * nk); int j = (int)(rnd() * total); if (what == 3) stat[4*n+1]++; if (j >= ok[k]) goto record;
            j += off[k]; int z[3]; for (int d = 0; d < 3; d++) z[d] = (int)(rnd() * mult[d]);
            for (int d = 0; d < 3; d++) p[d] = P[3*j+d] + z[0]*S->h[d] + z[1]*S->h[3+d] + z[2]*S->h[6+d];
            memcpy(R, Q + 9*j, sizeof R); u = U[j]; a = lnz[k] - L[j];
            if (what == 3) a += log((double)nk / (n + 1)); else a += DENSITY(kind[i], pos + 3*i, rot + 9*i) - lnz[kind[i]];
        } else {                                                /* remove one */
            stat[4*n+3]++; if (!n) goto record;
            a = log((double)n / nk) - lnz[kind[i]] + DENSITY(kind[i], pos + 3*i, rot + 9*i) + (uh[i] + others(S, n, X, kind, i, kind[i], X + 3*ng*i)) / T;
            stat[4*n+2] += a < 0 ? exp(a) : 1;
            if (n > nmin && log(rnd()) < a + eta[n-1] - eta[n]) { count[9]++; n--; if (i != n) { memcpy(X + 3*ng*i, X + 3*ng*n, 3*ng*sizeof *X); memcpy(pos + 3*i, pos + 3*n, sizeof p); memcpy(rot + 9*i, rot + 9*n, sizeof R); kind[i] = kind[n]; uh[i] = uh[n]; } }
            goto record;
        }
        place(S, k, p, R, Y); if (what < 2) u = host(S, k, Y);
        if (isfinite(u)) {
            double g = others(S, n, X, kind, what == 3 ? -1 : i, k, Y);
            if (isfinite(g)) {
                a -= (u + g) / T; if (what != 3) a += (uh[i] + others(S, n, X, kind, i, kind[i], X + 3*ng*i)) / T;
                else { stat[4*n] += a < 0 ? exp(a) : 1; if (n == nmax) goto record; a += eta[n+1] - eta[n]; }
                if (log(rnd()) < a) { count[2*what+1]++; if (what == 3) { i = n++; } KEEP(i, k, u); }
            }
        }
record:
        if ((s + 1) % every == 0) {
            double h = 0, g = 0; for (int j = 0; j < n; j++) { h += uh[j]; g += others(S, j, X, kind, -1, kind[j], X + 3*ng*j); }
            double *o = trace + 3 * ((s + 1) / every - 1); o[0] = n; o[1] = h; o[2] = g;
        }
    }
    free(X); free(uh); free(S->ewald); free(S->dsf); return n;
}
