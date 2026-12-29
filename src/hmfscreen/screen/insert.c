/* The sums of ../widom.c, arranged for speed: energy in kelvin of a rigid guest at many trial positions in a periodic framework.
   Same physics: Lennard-Jones truncated at rc, Ewald electrostatics. What differs:
   - trial positions are sorted into small cubes, and all positions in a cube share one list of the framework atoms in reach. The loops then run over long
     arrays, which the compiler turns into vector instructions;
   - charges are followed only to rq, because the caller moves more of the Coulomb sum into the reciprocal part;
   - the reciprocal potential is interpolated here, from B-spline coefficients. */
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define CUBE 2.0
#define HALF 1.7320508075688772          /* half the diagonal of a cube */

typedef struct { int n; float *x, *y, *z, *a, *b; } List;
typedef struct { const int *nb, *start; double w; const float *x, *y, *z; } Bins;

static inline int bin(double x, double w, int n) { int i = (int)floor(x / w); return i < 0 ? 0 : i >= n ? n - 1 : i; }
static inline double off(double p, double w, int i) { double a = i * w - p, b = p - (i + 1) * w; return a > 0 ? a : b > 0 ? b : 0; }

/* framework atoms within r of a point, with one or two values of each */
static void gather(List *L, const Bins *B, const double *p, double r, const float *a, const float *b)
{
    int k = 0, x0 = bin(p[0] - r, B->w, B->nb[0]), x1 = bin(p[0] + r, B->w, B->nb[0]), y0 = bin(p[1] - r, B->w, B->nb[1]), y1 = bin(p[1] + r, B->w, B->nb[1]); float r2 = (float)(r * r), px = (float)p[0], py = (float)p[1], pz = (float)p[2];
    for (int ix = x0; ix <= x1; ix++) { double dx = off(p[0], B->w, ix); for (int iy = y0; iy <= y1; iy++) {
        double dy = off(p[1], B->w, iy), left = r*r - dx*dx - dy*dy; if (left <= 0) continue;
        left = sqrt(left); int row = (ix * B->nb[1] + iy) * B->nb[2], end = B->start[row + bin(p[2] + left, B->w, B->nb[2]) + 1];
        for (int j = B->start[row + bin(p[2] - left, B->w, B->nb[2])]; j < end; j++) {
            float u = B->x[j] - px, v = B->y[j] - py, t = B->z[j] - pz;
            L->x[k] = B->x[j]; L->y[k] = B->y[j]; L->z[k] = B->z[j]; L->a[k] = a[j]; if (b) L->b[k] = b[j];
            k += u*u + v*v + t*t < r2;
        }
    } }
    L->n = k;
}

static float lj(const List *L, const float *p, float r2max)
{
    const float *restrict x = L->x, *restrict y = L->y, *restrict z = L->z, *restrict e4 = L->a, *restrict s2 = L->b; float e = 0, a = p[0], b = p[1], c = p[2]; int n = L->n;
    for (int j = 0; j < n; j++) {
        float dx = x[j] - a, dy = y[j] - b, dz = z[j] - c, r2 = dx*dx + dy*dy + dz*dz; r2 = r2 < 0.01f ? 0.01f : r2;
        float i2 = s2[j] / r2, s6 = i2*i2*i2, v = e4[j] * s6 * (s6 - 1.0f); e += r2 < r2max ? v : 0.0f;
    }
    return e;
}

/* sum of q erfc(alpha r)/r. erf(s)/s is a ratio of polynomials in s^2, fitted on 0 to 13; it is good to 5e-8, and single precision adds 2e-7 */
static float coulomb(const List *L, const float *p, float r2max, float alpha)
{
    const float *restrict x = L->x, *restrict y = L->y, *restrict z = L->z, *restrict q = L->a; float e = 0, a = p[0], b = p[1], c = p[2], a2 = alpha * alpha; int n = L->n;
    for (int j = 0; j < n; j++) {
        float dx = x[j] - a, dy = y[j] - b, dz = z[j] - c, r2 = dx*dx + dy*dy + dz*dz; r2 = r2 < 1e-6f ? 1e-6f : r2; float t = a2 * (r2 < r2max ? r2 : r2max);
        float up = 1.12837912f + t * (0.240646316f + t * (0.0566356435f + t * (0.00532794819f + t * 0.000207167343f)));
        float down = 1.0f + t * (0.546599101f + t * (0.132400588f + t * (0.0179847691f + t * (0.00134659413f + t * 1.33122864e-05f))));
        float v = q[j] * (1.0f / sqrtf(r2) - alpha * up / down); e += r2 < r2max ? v : 0.0f;
    }
    return e;
}

static double spline(const double *c, const int *m, const double *s)
{
    int i[3][4]; double b[3][4], out = 0;
    for (int d = 0; d < 3; d++) {
        double t = s[d] * m[d], f = t - floor(t), g = 1 - f; int o = (int)floor(t) - 1; if (o < 0) o += m[d]; if (o >= m[d]) o -= m[d];
        b[d][0] = g*g*g / 6; b[d][1] = (3*f*f*f - 6*f*f + 4) / 6; b[d][2] = (3*g*g*g - 6*g*g + 4) / 6; b[d][3] = f*f*f / 6;
        for (int k = 0; k < 4; k++) { i[d][k] = o; if (++o == m[d]) o = 0; }
    }
    for (int p = 0; p < 4; p++) for (int q = 0; q < 4; q++) {
        const double *row = c + (size_t)((size_t)i[0][p] * m[1] + i[1][q]) * m[2];
        out += b[0][p] * b[1][q] * (row[i[2][0]] * b[2][0] + row[i[2][1]] * b[2][1] + row[i[2][2]] * b[2][2] + row[i[2][3]] * b[2][3]);
    }
    return out;
}

/* sorts the points pick[0..n) of X by cube: order holds them, first[c] says where cube c starts */
static void sort(int n, const int *pick, const float *X, const float *o, const int *nc, int *order, int *first)
{
    int cubes = nc[0] * nc[1] * nc[2], *c = malloc((n + 1) * sizeof *c); memset(first, 0, (cubes + 1) * sizeof *first);
    for (int k = 0; k < n; k++) { const float *p = X + 3 * (size_t)pick[k]; c[k] = ((int)((p[0] - o[0]) / CUBE) * nc[1] + (int)((p[1] - o[1]) / CUBE)) * nc[2] + (int)((p[2] - o[2]) / CUBE); first[c[k] + 1]++; }
    for (int k = 0; k < cubes; k++) first[k + 1] += first[k];
    int *at = malloc((cubes + 1) * sizeof *at); memcpy(at, first, (cubes + 1) * sizeof *at);
    for (int k = 0; k < n; k++) order[at[c[k]]++] = pick[k];
    free(at); free(c);
}

/* na framework atoms with images, sorted into bins, coordinates counted from lo; eps4 and sig2 hold one block of na values for each guest atom that has a Lennard-Jones term (site[k] >= 0 says which) */
void insertions(int n, const double *pos, const double *rot, int ng, const double *g, const double *gq, const int *site, int na, const float *eps4, const float *sig2,
                const double *h, const double *hi, const int *nb, const double *lo, double w, const int *start, const float *x, const float *y, const float *z, const float *q,
                double rc, double rq, double alpha, double umax, double ke, const double *phi, const int *m, double *u)
{
    size_t N = (size_t)n * ng; float *X = malloc(3 * N * sizeof *X), o[3], top[3], *store = malloc(5 * (size_t)(na + 8) * sizeof *store); double *Z = malloc(3 * N * sizeof *Z); int nc[3], *pick = malloc(N * sizeof *pick), *order = malloc(N * sizeof *order), *first;
    List L = {0, store, store + na + 8, store + 2 * (size_t)(na + 8), store + 3 * (size_t)(na + 8), store + 4 * (size_t)(na + 8)}; Bins B = {nb, start, w, x, y, z};
    for (int d = 0; d < 3; d++) { o[d] = 1e30f; top[d] = -1e30f; }
    for (int i = 0; i < n; i++) for (int k = 0; k < ng; k++) {     /* place every atom and wrap it into the unit cell */
        double c[3], *s = Z + 3 * ((size_t)i * ng + k); const double *R = rot + 9 * (size_t)i, *p = pos + 3 * (size_t)i; float *a = X + 3 * ((size_t)i * ng + k);
        for (int d = 0; d < 3; d++) c[d] = p[d] + R[3*d]*g[3*k] + R[3*d+1]*g[3*k+1] + R[3*d+2]*g[3*k+2];
        for (int d = 0; d < 3; d++) { s[d] = c[0]*hi[d] + c[1]*hi[3+d] + c[2]*hi[6+d]; s[d] -= floor(s[d]); }
        for (int d = 0; d < 3; d++) { a[d] = (float)(s[0]*h[d] + s[1]*h[3+d] + s[2]*h[6+d] - lo[d]); if (a[d] < o[d]) o[d] = a[d]; if (a[d] > top[d]) top[d] = a[d]; }
    }
    for (int d = 0; d < 3; d++) nc[d] = (int)((top[d] - o[d]) / CUBE) + 1;
    int cubes = nc[0] * nc[1] * nc[2]; first = malloc((cubes + 1) * sizeof *first); memset(u, 0, n * sizeof *u);
    for (int k = 0; k < ng; k++) if (site[k] >= 0) {              /* Lennard-Jones: near neighbours first, to drop overlaps, then all */
        const float *e4 = eps4 + (size_t)site[k] * na, *s2 = sig2 + (size_t)site[k] * na; int c = 0;
        for (int i = 0; i < n; i++) if (u[i] <= umax) pick[c++] = i * ng + k;
        sort(c, pick, X, o, nc, order, first);
        for (int a = 0; a < cubes; a++) if (first[a] < first[a + 1]) {
            double p[3] = {o[0] + CUBE * (a / (nc[1] * nc[2]) + 0.5), o[1] + CUBE * (a / nc[2] % nc[1] + 0.5), o[2] + CUBE * (a % nc[2] + 0.5)}; int left = 0;
            gather(&L, &B, p, w + HALF, e4, s2);
            for (int j = first[a]; j < first[a + 1]; j++) if (lj(&L, X + 3 * (size_t)order[j], (float)(w * w)) > umax) u[order[j] / ng] = INFINITY; else left = 1;
            if (!left) continue;
            gather(&L, &B, p, rc + HALF, e4, s2);
            for (int j = first[a]; j < first[a + 1]; j++) if (u[order[j] / ng] <= umax) u[order[j] / ng] += lj(&L, X + 3 * (size_t)order[j], (float)(rc * rc));
        }
    }
    int c = 0; for (int i = 0; i < n; i++) if (u[i] <= umax) for (int k = 0; k < ng; k++) if (gq[k] != 0) pick[c++] = i * ng + k;
    sort(c, pick, X, o, nc, order, first);
    for (int a = 0; a < cubes; a++) if (first[a] < first[a + 1]) {
        double p[3] = {o[0] + CUBE * (a / (nc[1] * nc[2]) + 0.5), o[1] + CUBE * (a / nc[2] % nc[1] + 0.5), o[2] + CUBE * (a % nc[2] + 0.5)}; gather(&L, &B, p, rq + HALF, q, NULL);
        for (int j = first[a]; j < first[a + 1]; j++) { size_t b = order[j]; u[b / ng] += gq[b % ng] * (ke * coulomb(&L, X + 3 * b, (float)(rq * rq), (float)alpha) + spline(phi, m, Z + 3 * b)); }
    }
    for (int i = 0; i < n; i++) if (!(u[i] <= umax)) u[i] = INFINITY;
    free(X); free(Z); free(store); free(pick); free(order); free(first);
}
