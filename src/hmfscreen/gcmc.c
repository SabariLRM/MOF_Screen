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
    const double *H, *HI; double *ewald;                                               /* supercell and its inverse; pair table in r^2 */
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

/* The guests in the pore, atom after atom, so that the pair sum below runs over plain arrays: fractional coordinates in the supercell, k_e times charge, and the
   square root of 4 epsilon and half sigma, whose product and sum are the mixed Lennard-Jones terms. */
typedef struct { int ng; double *x, *y, *z, *q, *e, *s; double metric[6], damp, ec, fc, erf[14]; } Pore;

static Pore open_pore(const Sys *S, int most, double damp)
{
    Pore P = {.ng = S->ng, .damp = damp}; double **a[6] = {&P.x, &P.y, &P.z, &P.q, &P.e, &P.s}, c = S->rc, f = 1; const double *H = S->H; for (int i = 0; i < 6; i++) *a[i] = malloc((most + 1) * S->ng * sizeof(double));
    for (int i = 0, n = 0; i < 3; i++) for (int j = i; j < 3; j++, n++) P.metric[n] = (i == j ? 1 : 2) * (H[3*i]*H[3*j] + H[3*i+1]*H[3*j+1] + H[3*i+2]*H[3*j+2]);
    P.ec = erfc(damp * c) / c; P.fc = P.ec / c + 2 * damp / sqrt(M_PI) * exp(-damp * damp * c * c) / c;
    for (int n = 0; n < 14; n++) { P.erf[n] = (n % 2 ? -1 : 1) * 2 * damp / sqrt(M_PI) * f / (2 * n + 1); f *= damp * damp / (n + 1); }      /* erf(damp r) / r as a series in r^2: exact to 1e-10 for damp r up to 1.2 */
    return P;
}
static void close_pore(Pore *P) { free(P->x); free(P->y); free(P->z); free(P->q); free(P->e); free(P->s); }

/* Write a molecule's atoms at place i, or copy those at place j to place i. */
static void enter(const Sys *S, Pore *P, int i, int k, const double *Y)
{
    int ng = P->ng, o = i * ng, all = S->nk * ng; const double *I = S->HI;
    for (int a = 0; a < ng; a++) {
        const double *c = Y + 3*a; int t = (k * ng + a) * all + k * ng + a;
        P->x[o+a] = c[0]*I[0] + c[1]*I[3] + c[2]*I[6]; P->y[o+a] = c[0]*I[1] + c[1]*I[4] + c[2]*I[7]; P->z[o+a] = c[0]*I[2] + c[1]*I[5] + c[2]*I[8];
        P->q[o+a] = S->q[ng*k+a]; P->e[o+a] = sqrt(S->e4[t]); P->s[o+a] = 0.5 * sqrt(S->s2[t]);
    }
}
static void copy(Pore *P, int i, int j) { int n = P->ng; double *a[6] = {P->x, P->y, P->z, P->q, P->e, P->s}; for (int k = 0; k < 6; k++) memcpy(a[k] + n*i, a[k] + n*j, n * sizeof(double)); }

/* One atom with the atoms from..to-1. The supercell is two cutoffs wide (to 1%), so rounding the fractional distance finds the one image that can lie inside the cutoff. */
static double atom(const Pore *restrict P, double rc, double ke, int from, int to, double x, double y, double z, double q, double ea, double sa, double *overlaps)
{
    const double *restrict X = P->x, *restrict Y = P->y, *restrict Z = P->z, *restrict Q = P->q, *restrict E = P->e, *restrict G = P->s, *m = P->metric, *c = P->erf; double sum = 0, close = 0, rc2 = rc * rc, ec = P->ec, fc = P->fc;
    double m0 = m[0], m1 = m[1], m2 = m[2], m3 = m[3], m4 = m[4], m5 = m[5], c0 = c[0], c1 = c[1], c2 = c[2], c3 = c[3], c4 = c[4], c5 = c[5], c6 = c[6], c7 = c[7], c8 = c[8], c9 = c[9], c10 = c[10], c11 = c[11], c12 = c[12], c13 = c[13]; q *= ke;
    for (int b = from; b < to; b++) {
        double f = x - X[b], g = y - Y[b], h = z - Z[b]; f -= rint(f); g -= rint(g); h -= rint(h);
        double r2 = f * (m0*f + m1*g + m2*h) + g * (m3*g + m4*h) + m5*h*h, near = r2 < 1 ? 1 : r2, u = 1 / near, v = sqrt(u), s = sa + G[b], s6 = s * s * u; s6 = s6 * s6 * s6; close += r2 < 1 ? 1.0 : 0.0;
        double smooth = c0 + near*(c1 + near*(c2 + near*(c3 + near*(c4 + near*(c5 + near*(c6 + near*(c7 + near*(c8 + near*(c9 + near*(c10 + near*(c11 + near*(c12 + near*c13))))))))))));
        double w = ea * E[b] * s6 * (s6 - 1) + q * Q[b] * (v - smooth - ec + fc * (near * v - rc)); sum += r2 < rc2 ? w : 0;
    }
    *overlaps += close; return sum;
}

/* One molecule with all others. */
static double others(const Sys *S, const Pore *P, int n, int skip, int k, const double *Y)
{
    int ng = S->ng, all = S->nk * ng, cut = skip < 0 || skip > n ? n : skip; double e = 0, overlaps = 0; const double *I = S->HI;
    for (int a = 0; a < ng; a++) {
        const double *c = Y + 3*a; int t = (k * ng + a) * all + k * ng + a; double x = c[0]*I[0] + c[1]*I[3] + c[2]*I[6], y = c[0]*I[1] + c[1]*I[4] + c[2]*I[7], z = c[0]*I[2] + c[1]*I[5] + c[2]*I[8], q = S->q[ng*k+a], ea = sqrt(S->e4[t]), sa = 0.5 * sqrt(S->s2[t]);
        e += atom(P, S->rc, S->ke, 0, cut * ng, x, y, z, q, ea, sa, &overlaps); if (cut < n) e += atom(P, S->rc, S->ke, (cut + 1) * ng, n * ng, x, y, z, q, ea, sa, &overlaps);
        if (overlaps > 0 || e > 1e5) return INFINITY;
    }
    return e;
}

static double log_density(const Sys *S, int ns, const double *C, const double *Q, double sx, double sw, double flat, double unit, const double *p, const double *R)
{ double o; clouds(1, p, R, ns, C, Q, S->h, S->hi, sx, sw, 49 * sx * sx, &o); return log(flat + unit * o); }

static void tables(Sys *S, double alpha)
{
    int m = (int)(S->rc * S->rc / STEP) + 3; S->ewald = malloc(m * sizeof(double));
    for (int i = 0; i < m; i++) { double r = sqrt((i ? i : 1) * STEP); S->ewald[i] = erfc(alpha * r) / r; }
}

/* Energies of given arrangements, for the tests: of each molecule with the host, and of all pairs. */
void check(Sys *S, double alpha, double damp, int n, const double *pos, const double *rot, const int *kind, double *uh, double *ug)
{
    double Y[192]; Pore P = open_pore(S, n, damp); tables(S, alpha); *ug = 0;
    for (int i = 0; i < n; i++) { place(S, kind[i], pos + 3*i, rot + 9*i, Y); uh[i] = host(S, kind[i], Y); *ug += others(S, &P, i, -1, kind[i], Y); enter(S, &P, i, kind[i], Y); }
    free(S->ewald); close_pore(&P);
}

/* What a trial placement needs: the pore, the lists of placements and the fugacities. See gcmc() below. */
typedef struct { const Sys *S; const Pore *G; double T; const double *lnz; int total; const int *ok, *off, *mult; const double *P, *Q, *U, *L; } Lists;
typedef struct { int k; double p[3], R[9], Y[192], u; } Trial;

/* `count` random placements beside every molecule but `skip`. Each has the weight it would need to be accepted alone; the sum of the weights, begun at `sum`, is returned,
   and `out` is one of the placements, drawn by weight. */
static double tries(const Lists *l, int n, int skip, int count, double sum, Trial *out)
{
    const Sys *S = l->S; int nk = S->nk; Trial x; if (out) out->k = -1;
    for (int t = 0; t < count; t++) {
        x.k = (int)(rnd() * nk); int j = (int)(rnd() * l->total); if (j >= l->ok[x.k]) continue;
        j += l->off[x.k]; int z[3]; for (int d = 0; d < 3; d++) z[d] = (int)(rnd() * l->mult[d]);
        for (int d = 0; d < 3; d++) x.p[d] = l->P[3*j+d] + z[0]*S->h[d] + z[1]*S->h[3+d] + z[2]*S->h[6+d];
        memcpy(x.R, l->Q + 9*j, sizeof x.R); place(S, x.k, x.p, x.R, x.Y); double g = others(S, l->G, n, skip, x.k, x.Y); if (!isfinite(g)) continue;
        x.u = l->U[j]; double w = nk * exp(l->lnz[x.k] - l->L[j] - (x.u + g) / l->T); sum += w; if (out && rnd() * sum < w) *out = x;
    }
    return sum;
}

/* lnz[k]: log of fugacity x supercell volume / kT for conformer k. Pools: for each conformer `total` draws, of which `ok[k]` did not overlap with the host and are
   listed from offset off[k] on, with their host energy and log density. Sites and unit: see sampling.py. Returns the number of molecules left; trace gets N, host-guest and
   guest-guest energy every `every` steps.
   Insertions, removals and reinsertions look at `ntry` placements at once and take one by its weight. The way back is weighted with as many, of which the molecule's own
   place is one (Frenkel and Smit's configurational bias for a rigid molecule), so ntry decides the speed and not the answer; 1 is the ordinary move.
   The number of molecules stays between nmin and nmax. eta[N] biases it, so that rare numbers are visited too. stat[N] sums the acceptance probabilities without that bias:
   of insertions, their count, of removals, their count. Their ratios give the odds of N+1 against N whatever the bias (transition-matrix Monte Carlo, 10.1063/1.1572463). */
int gcmc(Sys *S, double alpha, double damp, double T, const double *lnz, int cells0, int cells1, int cells2, int total, const int *ok, const int *off, const double *P, const double *Q, const double *U, const double *L,
         int ns, const double *C, const double *Cr, double sx, double sw, double flat, double unit, int64_t steps, int64_t every, uint64_t seed, int ntry, int nmin, int nmax, const double *eta, double *stat, int n, double *pos, double *rot, int *kind, double *trace, int64_t *count)
{
    int ng = S->ng, nk = S->nk, mult[3] = {cells0, cells1, cells2}; double *X = malloc(3 * ng * nmax * sizeof *X), *uh = malloc(nmax * sizeof *uh), Y[192], p[3], R[9]; Pore G = open_pore(S, nmax, damp); tables(S, alpha); Lists l = {S, &G, T, lnz, total, ok, off, mult, P, Q, U, L}; Trial x;
    S0 = seed * 0x9E3779B97F4A7C15ull + 1; S1 = seed ^ 0xD1B54A32D192ED03ull; for (int i = 0; i < 64; i++) rnd();
    for (int i = 0; i < n; i++) { place(S, kind[i], pos + 3*i, rot + 9*i, X + 3*ng*i); uh[i] = host(S, kind[i], X + 3*ng*i); enter(S, &G, i, kind[i], X + 3*ng*i); }
#define DENSITY(k, x, r) log_density(S, ns, C + 3*ns*(k), Cr + 9*ns*(k), sx, sw, flat, unit, x, r)
#define OWN(i) (nk * exp(lnz[kind[i]] - DENSITY(kind[i], pos + 3*(i), rot + 9*(i)) - (uh[i] + others(S, &G, n, i, kind[i], X + 3*ng*(i))) / T))
#define TAKE(i) do { memcpy(Y, x.Y, 3*ng*sizeof *Y); memcpy(p, x.p, sizeof p); memcpy(R, x.R, sizeof R); KEEP(i, x.k, x.u); } while (0)
#define KEEP(i, k, u) do { memcpy(X + 3*ng*(i), Y, 3*ng*sizeof *Y); memcpy(pos + 3*(i), p, sizeof p); memcpy(rot + 9*(i), R, sizeof R); kind[i] = k; uh[i] = u; enter(S, &G, i, k, Y); } while (0)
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
        } else if (what == 2) {                                 /* take one out and put it elsewhere */
            double w = tries(&l, n, i, ntry, 0, &x); if (x.k < 0) goto record;
            if (rnd() * tries(&l, n, i, ntry - 1, OWN(i), NULL) < w) { count[2*what+1]++; TAKE(i); }
            goto record;
        } else if (what == 3) {                                 /* add one */
            double w = tries(&l, n, -1, ntry, 0, &x) / ntry / (n + 1); stat[4*n+1]++; stat[4*n] += w < 1 ? w : 1; if (n == nmax || x.k < 0) goto record;
            if (log(rnd()) < log(w) + eta[n+1] - eta[n]) { count[2*what+1]++; i = n++; TAKE(i); }
            goto record;
        } else {                                                /* remove one */
            stat[4*n+3]++; if (!n) goto record;
            double w = n * ntry / tries(&l, n, i, ntry - 1, OWN(i), NULL); stat[4*n+2] += w < 1 ? w : 1;
            if (n > nmin && log(rnd()) < log(w) + eta[n-1] - eta[n]) { count[9]++; n--; if (i != n) { memcpy(X + 3*ng*i, X + 3*ng*n, 3*ng*sizeof *X); memcpy(pos + 3*i, pos + 3*n, sizeof p); memcpy(rot + 9*i, rot + 9*n, sizeof R); kind[i] = kind[n]; uh[i] = uh[n]; copy(&G, i, n); } }
            goto record;
        }
        place(S, k, p, R, Y); u = host(S, k, Y);
        if (isfinite(u)) {
            double g = others(S, &G, n, i, k, Y);
            if (isfinite(g)) { a += (uh[i] - u + others(S, &G, n, i, kind[i], X + 3*ng*i) - g) / T; if (log(rnd()) < a) { count[2*what+1]++; KEEP(i, k, u); } }
        }
record:
        if ((s + 1) % every == 0) {
            double h = 0, g = 0; for (int j = 0; j < n; j++) { h += uh[j]; g += others(S, &G, j, -1, kind[j], X + 3*ng*j); }
            double *o = trace + 3 * ((s + 1) / every - 1); o[0] = n; o[1] = h; o[2] = g;
        }
    }
    free(X); free(uh); free(S->ewald); close_pore(&G); return n;
}
