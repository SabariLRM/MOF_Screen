/* Random placements of a rigid molecule (several conformers) in a periodic framework, until `want` of them overlap nothing.
   Two atoms overlap if they are closer than the sum of their radii less `allow`. Conformers take turns in batches, up to
   `most` attempts each. Returns how many fitted. tried[c]: attempts of each conformer.
   which: conformer of each placement that fitted. at: its centre (fractional) and rotation matrix. */
#include <math.h>
#include <stdint.h>

static uint64_t S[2];
static double rnd(void) { uint64_t a = S[0], b = S[1], r = a + b; b ^= a; S[0] = ((a << 24) | (a >> 40)) ^ b ^ (b << 16); S[1] = (b << 37) | (b >> 27); return (r >> 11) * 0x1.0p-53; }
static int bin(double x, double lo, double w, int n) { int i = (int)floor((x - lo) / w); return i < 0 ? 0 : i >= n ? n - 1 : i; }

int place(int ng, int nc, const double *g, const double *rg, const double *h, const double *hi, const int *nb, const double *lo, double w,
          const int *start, const double *a, const double *ra, double allow, uint64_t seed, long most, long batch, int want, int64_t *tried, int *which, double *at)
{
    S[0] = seed * 0x9E3779B97F4A7C15ULL + 1; S[1] = seed ^ 0xBF58476D1CE4E5B9ULL; for (int i = 0; i < 20; i++) rnd(); int found = 0;
    for (int c = 0; c < nc; c++) tried[c] = 0;
    for (long done = 0; done < most; done += batch)
        for (int c = 0; c < nc; c++) for (long n = 0; n < batch; n++) {
            double f[3], q[4], R[9], s; const double *G = g + 3 * ng * c; tried[c]++;
            for (int d = 0; d < 3; d++) f[d] = rnd();
            do { s = 0; for (int d = 0; d < 4; d++) { q[d] = 2 * rnd() - 1; s += q[d] * q[d]; } } while (s > 1 || s < 1e-6);
            s = 2 / s; double W = q[0], X = q[1], Y = q[2], Z = q[3];
            R[0] = 1-s*(Y*Y+Z*Z); R[1] = s*(X*Y-Z*W); R[2] = s*(X*Z+Y*W); R[3] = s*(X*Y+Z*W); R[4] = 1-s*(X*X+Z*Z); R[5] = s*(Y*Z-X*W); R[6] = s*(X*Z-Y*W); R[7] = s*(Y*Z+X*W); R[8] = 1-s*(X*X+Y*Y);
            int ok = 1;
            for (int k = 0; k < ng && ok; k++) {
                double x[3], u[3], p[3]; int b0[3], b1[3];
                for (int d = 0; d < 3; d++) x[d] = f[0]*h[d] + f[1]*h[3+d] + f[2]*h[6+d] + R[3*d]*G[3*k] + R[3*d+1]*G[3*k+1] + R[3*d+2]*G[3*k+2];
                for (int d = 0; d < 3; d++) { u[d] = x[0]*hi[d] + x[1]*hi[3+d] + x[2]*hi[6+d]; u[d] -= floor(u[d]); }
                for (int d = 0; d < 3; d++) { p[d] = u[0]*h[d] + u[1]*h[3+d] + u[2]*h[6+d]; b0[d] = bin(p[d] - w, lo[d], w, nb[d]); b1[d] = bin(p[d] + w, lo[d], w, nb[d]); }
                for (int i = b0[0]; i <= b1[0] && ok; i++) for (int j = b0[1]; j <= b1[1] && ok; j++) {
                    int row = (i * nb[1] + j) * nb[2];
                    for (int t = start[row + b0[2]]; t < start[row + b1[2] + 1]; t++) {
                        double dx = a[3*t]-p[0], dy = a[3*t+1]-p[1], dz = a[3*t+2]-p[2], r = ra[t] + rg[k] - allow; if (dx*dx + dy*dy + dz*dz < r * r) { ok = 0; break; }
                    }
                }
            }
            if (!ok) continue;
            for (int d = 0; d < 3; d++) at[12*found+d] = f[d];
            for (int d = 0; d < 9; d++) at[12*found+3+d] = R[d];
            which[found++] = c; if (found == want) return found;
        }
    return found;
}
