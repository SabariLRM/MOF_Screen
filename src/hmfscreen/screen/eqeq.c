/* The part of EQeq's matrix (Wilmer, Kim and Snurr, 10.1021/jz3008485) that is summed over images in real space, without the factor lambda k/2:
   sum over images of erfc(r/eta)/r + exp(-(a r)^2)(2a - a^2 r - 1/r),  a = sqrt(J_i J_j)/k, and for i = j also -2/(eta sqrt(pi)).
   The list of images holds t and -t, so the sum is the same for ij and ji and is computed once. */
#include <math.h>
#include <stdlib.h>
#define POINTS 4096
#define END 6.5                       /* erfc(6.5) is 4e-20 */

static void fill(double (*p)[2]) { for (int i = 0; i <= POINTS; i++) { double x = END * i / POINTS; p[i][0] = erfc(x); p[i][1] = -2 / sqrt(M_PI) * exp(-x * x) * END / POINTS; } }

/* erfc(x/scale)/r from its values and slopes on a grid; the cubic between two points is right to 1e-14 */
static inline double coulomb(double r, double scale, double (*p)[2]) {
    double x = r * scale; if (x >= POINTS) return 0;
    int i = (int)x; double t = x - i, u = 1 - t; const double *a = p[i], *b = p[i + 1];
    return (u * u * (1 + 2 * t) * a[0] + t * u * u * a[1] + t * t * (3 - 2 * t) * b[0] - t * t * u * b[1]) / r;
}

void images(int n, const double *pos, int nt, const double *T, const double *J, double eta, double k, double cut, double *A) {
    double (*p)[2] = malloc(sizeof(double[POINTS + 1][2])), scale = POINTS / (END * eta), far = cut * cut; fill(p);
    for (int i = 0; i < n; i++)
        for (int j = i; j < n; j++) {
            double a = sqrt(J[i] * J[j]) / k, x = pos[3 * i] - pos[3 * j], y = pos[3 * i + 1] - pos[3 * j + 1], z = pos[3 * i + 2] - pos[3 * j + 2], s = 0;
            for (int t = 0; t < nt; t++) {
                double u = x + T[3 * t], v = y + T[3 * t + 1], w = z + T[3 * t + 2], r2 = u * u + v * v + w * w;
                if (r2 < 1e-20 || r2 > far) continue;
                double r = sqrt(r2), g = a * a * r2; s += coulomb(r, scale, p);
                if (g < 45) s += exp(-g) * (2 * a - a * a * r - 1 / r);
            }
            if (i == j) s -= 2 / (eta * sqrt(M_PI));
            A[(size_t)i * n + j] = A[(size_t)j * n + i] = s;
        }
    free(p);
}
