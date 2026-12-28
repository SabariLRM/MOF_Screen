/* Density of a mixture of clouds in position and orientation, relative to uniform placement.
   P: n centres, Q: n rotation matrices (row-major), C and S the same for m sites, h and hi the cell and its inverse (rows are vectors).
   out[i] = sum over sites of exp(-r^2 / 2 sx^2 - t^2 / 2 sw^2) * t^2 / (2 (1 - cos t)), r to the nearest image, t the angle between the
   orientations; the last factor turns a density in rotation vectors into one relative to the invariant measure. Pairs beyond sqrt(cut2) are skipped. */
#include <math.h>
void clouds(int n, const double *P, const double *Q, int m, const double *C, const double *S, const double *h, const double *hi, double sx, double sw, double cut2, double *out)
{
    double a = 1 / (2 * sx * sx), b = 1 / (2 * sw * sw);
    for (int i = 0; i < n; i++) {
        const double *p = P + 3 * i, *q = Q + 9 * i; double sum = 0;
        for (int k = 0; k < m; k++) {
            double d[3], f[3], x[3], r2 = 0, tr = 0;
            for (int j = 0; j < 3; j++) d[j] = p[j] - C[3 * k + j];
            for (int j = 0; j < 3; j++) { f[j] = d[0] * hi[j] + d[1] * hi[3 + j] + d[2] * hi[6 + j]; f[j] -= rint(f[j]); }
            for (int j = 0; j < 3; j++) { x[j] = f[0] * h[j] + f[1] * h[3 + j] + f[2] * h[6 + j]; r2 += x[j] * x[j]; }
            if (r2 > cut2) continue;
            for (int j = 0; j < 9; j++) tr += q[j] * S[9 * k + j];
            double c = (tr - 1) / 2; c = c > 1 ? 1 : c < -1 ? -1 : c;
            double t = acos(c), g = t > 1e-4 ? t * t / (2 * (1 - c)) : 1;
            sum += g * exp(-a * r2 - b * t * t);
        }
        out[i] = sum;
    }
}
