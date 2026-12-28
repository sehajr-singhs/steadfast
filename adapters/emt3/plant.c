/* plant.c: see plant.h. Written for Steadfast. */
#include "plant.h"
#include <math.h>
#include <string.h>

#define W0 (2.0 * 3.14159265358979323846 * 60.0)
#define NA (PL_NX + PL_NU)

static void inv3(const double a[3][3], double o[3][3])
{
    double d = a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1]) - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
             + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]);
    o[0][0] = (a[1][1] * a[2][2] - a[1][2] * a[2][1]) / d; o[0][1] = (a[0][2] * a[2][1] - a[0][1] * a[2][2]) / d;
    o[0][2] = (a[0][1] * a[1][2] - a[0][2] * a[1][1]) / d; o[1][0] = (a[1][2] * a[2][0] - a[1][0] * a[2][2]) / d;
    o[1][1] = (a[0][0] * a[2][2] - a[0][2] * a[2][0]) / d; o[1][2] = (a[0][2] * a[1][0] - a[0][0] * a[1][2]) / d;
    o[2][0] = (a[1][0] * a[2][1] - a[1][1] * a[2][0]) / d; o[2][1] = (a[0][1] * a[2][0] - a[0][0] * a[2][1]) / d;
    o[2][2] = (a[0][0] * a[1][1] - a[0][1] * a[1][0]) / d;
}

static void proj0(double v[3]) { double m = (v[0] + v[1] + v[2]) / 3.0; v[0] -= m; v[1] -= m; v[2] -= m; }

/* continuous-time derivative, linear in (x, u) */
static void deriv(const plant_t *p, int cfg, const double *x, const double *u, double *dx)
{
    double vn[3], vp[3], d[3], a[3], b[3], c[3]; int k, j;
    for (k = 0; k < 3; k++) { vn[k] = x[3 + k] + p->Rd * (x[k] - x[6 + k]); d[k] = x[6 + k] - x[9 + k]; }
    for (k = 0; k < 3; k++) { vp[k] = 0.0; for (j = 0; j < 3; j++) vp[k] += p->M[cfg][k][j] * d[j]; }
    for (k = 0; k < 3; k++) {
        a[k] = u[k] - vn[k] - p->R1 * x[k];
        b[k] = vn[k] - vp[k] - p->R2 * x[6 + k];
        c[k] = vp[k] - u[3 + k] - p->Rg * x[9 + k];
    }
    proj0(a); proj0(b);
    for (k = 0; k < 3; k++) {
        dx[k] = W0 / p->X1 * a[k];
        dx[3 + k] = W0 / p->Bc * (x[k] - x[6 + k]);
        dx[6 + k] = W0 / p->X2 * b[k];
        dx[9 + k] = W0 / p->Xg * c[k];
    }
}

static void matmul(const double a[NA][NA], const double b[NA][NA], double o[NA][NA])
{
    int i, j, k; double t[NA][NA];
    for (i = 0; i < NA; i++) for (j = 0; j < NA; j++) { double s = 0; for (k = 0; k < NA; k++) s += a[i][k] * b[k][j]; t[i][j] = s; }
    memcpy(o, t, sizeof(t));
}

/* expm by scaling and squaring with a Taylor series */
static void expm(double z[NA][NA], double o[NA][NA])
{
    double nrm = 0, term[NA][NA], acc[NA][NA]; int i, j, s = 0, n;
    for (i = 0; i < NA; i++) { double r = 0; for (j = 0; j < NA; j++) r += fabs(z[i][j]); if (r > nrm) nrm = r; }
    while (nrm > 0.25) { nrm /= 2; s++; }
    for (i = 0; i < NA; i++) for (j = 0; j < NA; j++) z[i][j] /= (double)(1 << s);
    memset(acc, 0, sizeof(acc)); memset(term, 0, sizeof(term));
    for (i = 0; i < NA; i++) { acc[i][i] = 1.0; term[i][i] = 1.0; }
    for (n = 1; n <= 20; n++) {
        matmul(term, z, term);
        for (i = 0; i < NA; i++) for (j = 0; j < NA; j++) { term[i][j] /= n; acc[i][j] += term[i][j]; }
    }
    for (n = 0; n < s; n++) matmul(acc, acc, acc);
    memcpy(o, acc, sizeof(acc));
}

void plant_init(plant_t *p, double h)
{
    int cfg, i, j, k;
    double gsh = 1.0 / p->Rsh, gf = 1.0 / p->Rf;
    p->h = h;
    for (cfg = 0; cfg < PL_NCFG; cfg++) {
        double G[3][3] = {{gsh, 0, 0}, {0, gsh, 0}, {0, 0, gsh}};
        if (cfg == PL_SLG) G[0][0] += gf;
        if (cfg == PL_LL) { G[1][1] += gf; G[2][2] += gf; G[1][2] -= gf; G[2][1] -= gf; }
        if (cfg == PL_3PH) for (k = 0; k < 3; k++) G[k][k] += gf;
        inv3(G, p->M[cfg]);
    }
    for (cfg = 0; cfg < PL_NCFG; cfg++) {
        static double z[NA][NA], e[NA][NA];
        double x[PL_NX], u[PL_NU], dx[PL_NX];
        memset(z, 0, sizeof(z));
        for (j = 0; j < NA; j++) {                     /* columns of [A B] by probing the linear map */
            memset(x, 0, sizeof(x)); memset(u, 0, sizeof(u));
            if (j < PL_NX) x[j] = 1.0; else u[j - PL_NX] = 1.0;
            deriv(p, cfg, x, u, dx);
            for (i = 0; i < PL_NX; i++) z[i][j] = dx[i] * h;
        }
        expm(z, e);
        for (i = 0; i < PL_NX; i++) {
            for (j = 0; j < PL_NX; j++) p->Phi[cfg][i][j] = e[i][j];
            for (j = 0; j < PL_NU; j++) p->Gam[cfg][i][j] = e[i][PL_NX + j];
        }
    }
    memset(p->x, 0, sizeof(p->x));
}

void plant_step(plant_t *p, int cfg, const double vb[3], const double e[3])
{
    double xn[PL_NX], u[PL_NU]; int i, j;
    for (i = 0; i < 3; i++) { u[i] = vb[i]; u[3 + i] = e[i]; }
    for (i = 0; i < PL_NX; i++) {
        double s = 0;
        for (j = 0; j < PL_NX; j++) s += p->Phi[cfg][i][j] * p->x[j];
        for (j = 0; j < PL_NU; j++) s += p->Gam[cfg][i][j] * u[j];
        xn[i] = s;
    }
    memcpy(p->x, xn, sizeof(xn));
}

void plant_out(const plant_t *p, int cfg, double vn[3], double vp[3])
{
    int k, j; double d[3];
    for (k = 0; k < 3; k++) { vn[k] = p->x[3 + k] + p->Rd * (p->x[k] - p->x[6 + k]); d[k] = p->x[6 + k] - p->x[9 + k]; }
    for (k = 0; k < 3; k++) { vp[k] = 0; for (j = 0; j < 3; j++) vp[k] += p->M[cfg][k][j] * d[j]; }
}
