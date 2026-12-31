/* count_spheres of spheres.c with four weights per point in one pass. Evenly spaced radii: the bin is computed from the distance (vectorised) and added to four
   alternating histograms; other radii use the lookup table as before. w: 4 per point; out[i*nr*4+4*k+c]. Otherwise unchanged; checked against it in
   test_exchange.py. gcc -O3 -march=native -ffast-math -fopenmp -shared -fPIC -o code/build/libspheres4.so code/spheres4.c -lm */
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>
#include <immintrin.h>
#define NL 65536

/* out[i*nr+k] = sum of w over points with |x-c_i|^2 < r_k^2, for r_k <= rlim_i; larger r_k hold a lower bound and must be masked
   by the caller. r ascending, r_0^2 and all gaps in r^2 must exceed r_max^2/65536 (checked: returns -1 otherwise). w may be NULL. */
int count_spheres4(int64_t nc, const double *c, const double *rlim, int64_t np, const double *p, const double *w,
                  int nr, const double *r, double cell, int nth, double *out)
{
    double r2[512]; if (nr > 511) return -2;
    double R = r[nr-1], s = NL/(R*R);
    for (int k = 0; k < nr; k++) { r2[k] = r[k]*r[k]; if ((k ? r2[k]-r2[k-1] : r2[0])*s < 1.0) return -1; }
    r2[nr] = 1e300;
    double step = nr > 1 ? (r[nr-1]-r[0])/(nr-1) : 0; int even = nr > 1; for (int k = 0; k < nr; k++) if (fabs(r[k]-r[0]-k*step) > 1e-9*R) even = 0;
    const float fr0 = r[0], inv = even ? 1/step : 0; const int nb = nr+1;
    int32_t *lut = malloc((NL+2)*sizeof(int32_t));
    for (int i = 0, k = 0; i < NL+2; i++) { while (k < nr && r2[k] <= i/s) k++; lut[i] = k; }
    double lo0 = 1e300, lo1 = 1e300, lo2 = 1e300, hi0 = -1e300, hi1 = -1e300, hi2 = -1e300;
    #pragma omp parallel for num_threads(nth) reduction(min:lo0,lo1,lo2) reduction(max:hi0,hi1,hi2)
    for (int64_t i = 0; i < np; i++) { const double *v = p+3*i; lo0 = fmin(lo0, v[0]); lo1 = fmin(lo1, v[1]); lo2 = fmin(lo2, v[2]); hi0 = fmax(hi0, v[0]); hi1 = fmax(hi1, v[1]); hi2 = fmax(hi2, v[2]); }
    double lo[3] = {lo0,lo1,lo2}, hi[3] = {hi0,hi1,hi2};
    int64_t n[3]; for (int d = 0; d < 3; d++) n[d] = (int64_t)((hi[d]-lo[d])/cell)+1;
    int64_t nt = n[0]*n[1]*n[2];
    int64_t *st = calloc(nt+2, sizeof(int64_t)), *id = malloc((np?np:1)*sizeof(int64_t));
    float *Q = malloc((np+1)*16), *U = malloc((np+1)*16);                                 /* x y z w interleaved, sorted by cell */
    #pragma omp parallel num_threads(nth)
    {
        #pragma omp for
        for (int64_t i = 0; i < np; i++) { int64_t q[3]; for (int d = 0; d < 3; d++) q[d] = (int64_t)((p[3*i+d]-lo[d])/cell); id[i] = (q[0]*n[1]+q[1])*n[2]+q[2]; }
        #pragma omp for
        for (int64_t i = 0; i < np; i++) { 
            #pragma omp atomic
            st[id[i]+2]++; }
        #pragma omp single
        for (int64_t i = 2; i < nt+2; i++) st[i] += st[i-1];      /* st[c+1] = start of cell c, advanced to its end while filling */
        #pragma omp for
        for (int64_t i = 0; i < np; i++) { int64_t j;
            #pragma omp atomic capture
            j = st[id[i]+1]++;
            float *t = Q+4*j; t[0] = p[3*i]-lo[0]; t[1] = p[3*i+1]-lo[1]; t[2] = p[3*i+2]-lo[2]; t[3] = 0; for (int c4 = 0; c4 < 4; c4++) U[4*j+c4] = w[4*i+c4]; }
    }
    free(id);
    int64_t *ord = malloc((nc?nc:1)*sizeof(int64_t));             /* centres in coarse-cell order, for locality */
    { double g = R/2; int64_t m[3]; for (int d = 0; d < 3; d++) m[d] = (int64_t)((hi[d]-lo[d])/g)+3; int64_t mt = m[0]*m[1]*m[2], *cs = calloc(mt+1, sizeof(int64_t)), *ci = malloc((nc?nc:1)*sizeof(int64_t));
      for (int64_t i = 0; i < nc; i++) { int64_t k = 0; for (int d = 0; d < 3; d++) { double u = floor((c[3*i+d]-lo[d])/g)+1; int64_t v = u < 0 ? 0 : (u >= m[d] ? m[d]-1 : (int64_t)u); k = k*m[d]+v; } ci[i] = k; cs[k+1]++; }
      for (int64_t k = 0; k < mt; k++) cs[k+1] += cs[k];
      for (int64_t i = 0; i < nc; i++) ord[cs[ci[i]]++] = i; free(cs); free(ci); }
    #pragma omp parallel for schedule(dynamic,16) num_threads(nth)
    for (int64_t io = 0; io < nc; io++) {
        int64_t i = ord[io]; double h[2048] __attribute__((aligned(32))); if (!even) memset(h, 0, sizeof h);
        double g[4*4*(nb+1)] __attribute__((aligned(32))); if (even) memset(g, 0, sizeof g);
        double L = rlim ? rlim[i] : R; if (L > R) L = R;
        double x = c[3*i]-lo[0], y = c[3*i+1]-lo[1], z = c[3*i+2]-lo[2]; float fx = x, fy = y, fz = z, fs = s, L2 = L*L*(1+1e-6);
        int64_t a[3], b[3]; double q[3] = {x,y,z};
        for (int d = 0; d < 3; d++) { double u = floor((q[d]-L)/cell), v = floor((q[d]+L)/cell); a[d] = u < 0 ? 0 : (int64_t)u; b[d] = v >= n[d] ? n[d]-1 : (int64_t)v; }
        for (int64_t ix = a[0]; ix <= b[0]; ix++) {
            double dx = x < ix*cell ? ix*cell-x : (x > (ix+1)*cell ? x-(ix+1)*cell : 0);
            for (int64_t iy = a[1]; iy <= b[1]; iy++) {
                double dy = y < iy*cell ? iy*cell-y : (y > (iy+1)*cell ? y-(iy+1)*cell : 0), rem = L*L-dx*dx-dy*dy;
                if (rem < 0) continue;
                rem = sqrt(rem);                                  /* the run of cells along z is contiguous in memory */
                int64_t z0 = (int64_t)floor((z-rem)/cell), z1 = (int64_t)floor((z+rem)/cell);
                if (z0 < 0) z0 = 0; if (z1 >= n[2]) z1 = n[2]-1; if (z1 < z0) continue;
                int64_t base = (ix*n[1]+iy)*n[2], j0 = st[base+z0], j1 = st[base+z1+1];
                float d2[256];
                for (int64_t j = j0; j < j1; j += 256) {
                    int m = j1-j < 256 ? j1-j : 256;
                    for (int t = 0; t < m; t++) { const float *v = Q+4*(j+t); float ex = v[0]-fx, ey = v[1]-fy, ez = v[2]-fz; d2[t] = ex*ex+ey*ey+ez*ez; }
                    if (even) {
                        int kk[256]; const float top = nr+.5f;
                        for (int t = 0; t < m; t++) { float f = (sqrtf(d2[t])-fr0)*inv+1; f = f < 0 ? 0 : f; f = f > top ? top : f; kk[t] = (int)f; }
                        const float *a4 = U+4*j;
                        for (int t = 0; t < m; t++) { double *b4 = g+4*((t & 3)*nb+kk[t]); _mm256_store_pd(b4, _mm256_add_pd(_mm256_load_pd(b4), _mm256_cvtps_pd(_mm_loadu_ps(a4+4*t)))); }
                    } else
                    for (int t = 0; t < m; t++) if (d2[t] < L2) { int k = lut[(int)(d2[t]*fs)]; k += d2[t] >= (float)r2[k]; const float *a4 = U+4*(j+t); double *b4 = h+4*k; for (int c4 = 0; c4 < 4; c4++) b4[c4] += a4[c4]; }
                }
            }
        }
        if (even) for (int k = 0; k < nr; k++) for (int c4 = 0; c4 < 4; c4++) h[4*k+c4] = g[4*k+c4]+g[4*(nb+k)+c4]+g[4*(2*nb+k)+c4]+g[4*(3*nb+k)+c4];
        double acc[4] = {0}; for (int k = 0; k < nr; k++) for (int c4 = 0; c4 < 4; c4++) { acc[c4] += h[4*k+c4]; out[4*(i*nr+k)+c4] = acc[c4]; }
    }
    free(lut); free(st); free(Q); free(U); free(ord); return 0;
}

