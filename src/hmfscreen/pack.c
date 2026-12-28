/* Random sequential packing of a rigid molecule (several conformers) in a rigid framework.
   A trial is kept if no atom pair, with the framework or with a molecule already placed, is
   closer than the sum of the two radii. Stops after `stop` failures in a row. */
#include <math.h>
#include <stdint.h>
#include <stdlib.h>

static uint64_t S[2];
static double rnd(void) { uint64_t a = S[0], b = S[1], r = a + b; b ^= a; S[0] = ((a << 24) | (a >> 40)) ^ b ^ (b << 16); S[1] = (b << 37) | (b >> 27); return (r >> 11) * 0x1.0p-53; }
static int bin(double x, double lo, double w, int n) { int i = (int)floor((x - lo) / w); return i < 0 ? 0 : i >= n ? n - 1 : i; }

int pack(int ng, int nc, const double *g, const double *rg, const double *h, const double *hi, const int *mult,
         const int *nb, const double *lo, double w, const int *start, const double *a, const double *ra,
         uint64_t seed, int stop, int maxmol, double *out)
{
    double H[9], D[9]; int m[3], n = 0; S[0] = seed * 0x9E3779B97F4A7C15ULL + 1; S[1] = seed ^ 0xBF58476D1CE4E5B9ULL; for (int i = 0; i < 20; i++) rnd();
    for (int d = 0; d < 3; d++) for (int k = 0; k < 3; k++) { H[3*d+k] = h[3*d+k] * mult[d]; D[3*k+d] = hi[3*k+d] / mult[d]; }
    for (int d = 0; d < 3; d++) { double p = 1 / sqrt(D[d]*D[d] + D[3+d]*D[3+d] + D[6+d]*D[6+d]); m[d] = (int)(p / 3.41); }          /* bins at least two carbon radii wide */
    int *head = malloc(sizeof(int) * m[0] * m[1] * m[2]), *next = malloc(sizeof(int) * maxmol * ng); double *F = malloc(sizeof(double) * 3 * maxmol * ng);
    for (int i = 0; i < m[0] * m[1] * m[2]; i++) head[i] = -1;
    for (int fail = 0; fail < stop && n < maxmol; fail++) {
        double c[3], q[4], R[9], s = 0; const double *G = g + 3 * ng * (int)(rnd() * nc);
        for (int d = 0; d < 3; d++) c[d] = rnd();
        do { s = 0; for (int d = 0; d < 4; d++) { q[d] = 2 * rnd() - 1; s += q[d] * q[d]; } } while (s > 1 || s < 1e-6);
        s = 2 / s; double W = q[0], X = q[1], Y = q[2], Z = q[3];
        R[0] = 1-s*(Y*Y+Z*Z); R[1] = s*(X*Y-Z*W); R[2] = s*(X*Z+Y*W); R[3] = s*(X*Y+Z*W); R[4] = 1-s*(X*X+Z*Z); R[5] = s*(Y*Z-X*W); R[6] = s*(X*Z-Y*W); R[7] = s*(Y*Z+X*W); R[8] = 1-s*(X*X+Y*Y);
        double *f = F + 3 * ng * n; int ok = 1;
        for (int k = 0; k < ng && ok; k++) {                     /* against the framework, in the unit cell */
            double x[3], u[3], p[3];
            for (int d = 0; d < 3; d++) x[d] = c[0]*H[d] + c[1]*H[3+d] + c[2]*H[6+d] + R[3*d]*G[3*k] + R[3*d+1]*G[3*k+1] + R[3*d+2]*G[3*k+2];
            for (int d = 0; d < 3; d++) { f[3*k+d] = x[0]*D[d] + x[1]*D[3+d] + x[2]*D[6+d]; f[3*k+d] -= floor(f[3*k+d]); u[d] = f[3*k+d] * mult[d]; u[d] -= floor(u[d]); }
            for (int d = 0; d < 3; d++) p[d] = u[0]*h[d] + u[1]*h[3+d] + u[2]*h[6+d];
            int b0[3], b1[3]; for (int d = 0; d < 3; d++) { b0[d] = bin(p[d] - w, lo[d], w, nb[d]); b1[d] = bin(p[d] + w, lo[d], w, nb[d]); }
            for (int i = b0[0]; i <= b1[0] && ok; i++) for (int j = b0[1]; j <= b1[1] && ok; j++) {
                int row = (i * nb[1] + j) * nb[2];
                for (int t = start[row + b0[2]]; t < start[row + b1[2] + 1]; t++) {
                    double dx = a[4*t]-p[0], dy = a[4*t+1]-p[1], dz = a[4*t+2]-p[2], r = ra[t] + rg[k]; if (dx*dx + dy*dy + dz*dz < r * r) { ok = 0; break; }
                }
            }
        }
        for (int k = 0; k < ng && ok; k++) {                     /* against molecules already placed, in the supercell */
            int b[3]; for (int d = 0; d < 3; d++) { b[d] = (int)(f[3*k+d] * m[d]); if (b[d] >= m[d]) b[d] = m[d] - 1; }
            for (int i = -1; i < 2 && ok; i++) for (int j = -1; j < 2 && ok; j++) for (int l = -1; l < 2 && ok; l++)
                for (int t = head[(((b[0]+i+m[0]) % m[0]) * m[1] + (b[1]+j+m[1]) % m[1]) * m[2] + (b[2]+l+m[2]) % m[2]]; t >= 0; t = next[t]) {
                    double u[3], x[3]; for (int d = 0; d < 3; d++) { u[d] = F[3*t+d] - f[3*k+d]; u[d] -= rint(u[d]); }
                    for (int d = 0; d < 3; d++) x[d] = u[0]*H[d] + u[1]*H[3+d] + u[2]*H[6+d];
                    double r = rg[t % ng] + rg[k]; if (x[0]*x[0] + x[1]*x[1] + x[2]*x[2] < r * r) { ok = 0; break; }
                }
        }
        if (!ok) continue;
        for (int k = 0; k < ng; k++) {
            int b[3]; for (int d = 0; d < 3; d++) { b[d] = (int)(f[3*k+d] * m[d]); if (b[d] >= m[d]) b[d] = m[d] - 1; }
            int e = (b[0] * m[1] + b[1]) * m[2] + b[2]; next[n * ng + k] = head[e]; head[e] = n * ng + k;
            for (int d = 0; d < 3; d++) out[3*(n*ng+k)+d] = f[3*k]*H[d] + f[3*k+1]*H[3+d] + f[3*k+2]*H[6+d];
        }
        n++; fail = -1;
    }
    free(head); free(next); free(F); return n;
}
