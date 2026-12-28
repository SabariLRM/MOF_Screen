/* Energy of a rigid guest at many trial positions in a periodic framework, in kelvin:
   truncated Lennard-Jones plus the real-space Ewald term. The caller adds the reciprocal term.
   Framework atoms arrive replicated to cover the cutoff around the unit cell and sorted into bins.
   erfc(alpha r)/r is read from a table in r^2, step 0.01 A^2, and computed directly below 1 A. */
#include <math.h>
#include <stdlib.h>

#define STEP 0.01

static inline int bin(double x, double lo, double w, int n) { int i = (int)floor((x - lo) / w); return i < 0 ? 0 : i >= n ? n - 1 : i; }

void energies(int n, const double *pos, const double *rot, int ng, const double *g, const double *gq,
              const double *eps4, const double *sig2, int nt, const double *h, const double *hi,
              const int *nb, const double *lo, double w, const int *start, const double *a, const int *t,
              double rc, double alpha, double umax, double ke, double *u, double *x)
{
    int m = (int)(rc * rc / STEP) + 3; double *tab = malloc(m * sizeof *tab);
    for (int i = 1; i < m; i++) { double r = sqrt(i * STEP); tab[i] = erfc(alpha * r) / r; }
    for (int i = 0; i < n; i++) {
        double e = 0; double *X = x + 3 * ng * i; const double *R = rot + 9 * i;
        for (int k = 0; k < ng; k++) {                       /* place the atom and wrap it into the unit cell */
            double c[3], s[3];
            for (int d = 0; d < 3; d++) c[d] = pos[3*i+d] + R[3*d]*g[3*k] + R[3*d+1]*g[3*k+1] + R[3*d+2]*g[3*k+2];
            for (int d = 0; d < 3; d++) { s[d] = c[0]*hi[d] + c[1]*hi[3+d] + c[2]*hi[6+d]; s[d] -= floor(s[d]); }
            for (int d = 0; d < 3; d++) X[3*k+d] = s[0]*h[d] + s[1]*h[3+d] + s[2]*h[6+d];
        }
        for (int pass = 0; pass < 2 && e <= umax; pass++) {  /* 0: near neighbours only, to drop overlaps; 1: everything */
            double r = pass ? rc : w; e = 0;
            for (int k = 0; k < ng && e <= umax; k++) {
                const double *p = X + 3*k; int b0[3], b1[3];
                for (int d = 0; d < 3; d++) { b0[d] = bin(p[d] - r, lo[d], w, nb[d]); b1[d] = bin(p[d] + r, lo[d], w, nb[d]); }
                for (int ix = b0[0]; ix <= b1[0]; ix++) for (int iy = b0[1]; iy <= b1[1]; iy++) {
                    int row = (ix * nb[1] + iy) * nb[2];
                    for (int j = start[row + b0[2]]; j < start[row + b1[2] + 1]; j++) {
                        double dx = a[4*j]-p[0], dy = a[4*j+1]-p[1], dz = a[4*j+2]-p[2], r2 = dx*dx + dy*dy + dz*dz;
                        if (r2 >= r * r) continue;
                        int p2 = k * nt + t[j];
                        if (eps4[p2] > 0) { double s6 = sig2[p2] / r2; s6 = s6 * s6 * s6; e += eps4[p2] * s6 * (s6 - 1); }
                        if (pass) {
                            double v;
                            if (r2 > 1) { double f = r2 / STEP; int l = (int)f; f -= l; v = tab[l] + f * (tab[l+1] - tab[l]); }
                            else { double q = sqrt(r2); v = erfc(alpha * q) / q; }
                            e += ke * gq[k] * a[4*j+3] * v;
                        }
                    }
                }
            }
        }
        u[i] = e > umax ? INFINITY : e;
    }
    free(tab);
}
