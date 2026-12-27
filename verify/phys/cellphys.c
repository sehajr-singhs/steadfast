/* Box integrator for the physics extensions (verify/phys/headroom.py, verify/phys/unbalanced.py).
 * Same operations as verify/cellkern.c (box_cct), with three changes, all in the fault-on power enclosure:
 *   1. the current limit during the fault is an interval [i1lo, i1hi] (the post-fault potential table G is built by the
 *      caller with the normal 1.2 pu limit, so the limit returns to 1.2 pu at clearing);
 *   2. the enclosure evaluates P at (nflt + 1) Xg nodes x (ni + 1) limit nodes and pads by
 *      Ld (b - a)/2 + Lx (xh - xl)/(2 nflt) + Ls (i1hi - i1lo)/(2 ni), with Ls a Lipschitz bound of P in the limit;
 *   3. a bounded disturbance |d(t)| <= Pr is added to the electrical power (the 2-omega ripple of unbalanced faults).
 * With i1lo = i1hi = 1.2 and Pr = 0 it performs exactly the operations of cellkern.c (checked by check_kernel.py).
 * Build: gcc -O2 -shared -o cellphys.dll cellphys.c   (.so on Linux). Do not use -ffast-math. */
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef struct { double E, R, XV, W0; } kparams;

static double pw(double d, double V, double X, double imax, const kparams *k)
{
    double c = cos(d), s = sin(d);
    double dr = k->E * c - V, di = k->E * s;
    double zi = k->XV + X;
    double den = k->R * k->R + zi * zi;
    double ir = (dr * k->R + di * zi) / den, ii = (di * k->R - dr * zi) / den;
    if (ir * ir + ii * ii > imax * imax) {
        double q = (dr * dr + di * di) / (imax * imax) - k->R * k->R;
        double xt = sqrt(q > 0.0 ? q : 0.0);
        den = k->R * k->R + xt * xt;
        ir = (dr * k->R + di * xt) / den; ii = (di * k->R - dr * xt) / den;
    }
    return k->E * (c * ir + s * ii);
}

typedef struct { double V, xl, xh, i1lo, i1hi, Ld, Lx, Ls, Pr; int nflt, ni; } fparams;

static void P_enclose(double a, double b, const fparams *f, const kparams *k, double *lo, double *hi)
{
    int n = (f->xh > f->xl) ? f->nflt : 1, m = (f->i1hi > f->i1lo) ? f->ni : 1, i, j;
    double mn = INFINITY, mx = -INFINITY, v, x, im, pad;
    for (j = 0; j <= ((f->i1hi > f->i1lo) ? m : 0); j++) {
        im = (f->i1hi > f->i1lo) ? f->i1lo + (f->i1hi - f->i1lo) * (double)j / (double)m : f->i1lo;
        for (i = 0; i <= n; i++) {
            x = (f->xh > f->xl) ? f->xl + (f->xh - f->xl) * (double)i / (double)n : f->xl;
            v = pw(a, f->V, x, im, k); if (v < mn) mn = v; if (v > mx) mx = v;
        }
        for (i = 0; i <= n; i++) {
            x = (f->xh > f->xl) ? f->xl + (f->xh - f->xl) * (double)i / (double)n : f->xl;
            v = pw(b, f->V, x, im, k); if (v < mn) mn = v; if (v > mx) mx = v;
        }
    }
    pad = f->Ld * (b - a) / 2 + f->Lx * (f->xh - f->xl) / (2 * n);
    if (f->i1hi > f->i1lo) pad = pad + f->Ls * (f->i1hi - f->i1lo) / (2 * m);
    if (f->Pr > 0.0) pad = pad + f->Pr;
    *lo = mn - pad; *hi = mx + pad;
}

static double dmin4(double a, double b, double c, double d) { double m = a; if (b < m) m = b; if (c < m) m = c; if (d < m) m = d; return m; }
static double dmax4(double a, double b, double c, double d) { double m = a; if (b > m) m = b; if (c > m) m = c; if (d > m) m = d; return m; }

static void f_enclose(double dl, double dh, double wl, double wh, double pl, double ph, double hl, double hh,
                      double dml, double dmh, const fparams *fp, const kparams *k, double f[4])
{
    double Pl, Ph, num_lo, num_hi, c0, c1, c2, c3;
    P_enclose(dl, dh, fp, k, &Pl, &Ph);
    num_lo = pl - Ph - dmax4(dml * wl, dml * wh, dmh * wl, dmh * wh);
    num_hi = ph - Pl - dmin4(dml * wl, dml * wh, dmh * wl, dmh * wh);
    c0 = num_lo / (2 * hl); c1 = num_lo / (2 * hh); c2 = num_hi / (2 * hl); c3 = num_hi / (2 * hh);
    f[0] = k->W0 * wl; f[1] = k->W0 * wh; f[2] = dmin4(c0, c1, c2, c3); f[3] = dmax4(c0, c1, c2, c3);
}

static double mn0(double x) { return x < 0 ? x : 0.0; }
static double mx0(double x) { return x > 0 ? x : 0.0; }

static double G_sup(const double *G, int iu, double ds_, double a, double b)
{
    int i0 = (int)floor((a + M_PI) / ds_), i1 = (int)ceil((b + M_PI) / ds_), i;
    double m = -INFINITY;
    if (i0 < 0) i0 = 0;
    if (i1 > iu) return INFINITY;
    for (i = i0; i <= i1; i++) if (G[i] > m) m = G[i];
    return m;
}

double box_cct_phys(double hl, double hh, double dml, double dmh, double xl, double xh, double pl, double ph, double V,
                    double i1lo, double i1hi, int ni, double Pr,
                    const double *G, int iu, double ds_, double u_lo, double low, double d0_lo, double d0_hi,
                    double Ld, double Lx, double Ls, int nflt, double DT, double TMAX,
                    double E, double R, double XV, double W0)
{
    kparams k; fparams fp; double dl = d0_lo, dh = d0_hi, wl = 0.0, wh = 0.0, t = 0.0, fl[4], g[4];
    double Bdl, Bdh, Bwl, Bwh, nd0, nd1, nw0, nw1, pd, pw_, Wsup, w2;
    long step = 0; int it, ok;
    k.E = E; k.R = R; k.XV = XV; k.W0 = W0;
    fp.V = V; fp.xl = xl; fp.xh = xh; fp.i1lo = i1lo; fp.i1hi = i1hi; fp.Ld = Ld; fp.Lx = Lx; fp.Ls = Ls; fp.Pr = Pr;
    fp.nflt = nflt; fp.ni = ni;
    while (t < TMAX - 1e-12) {
        f_enclose(dl, dh, wl, wh, pl, ph, hl, hh, dml, dmh, &fp, &k, fl);
        Bdl = dl + mn0(DT * fl[0]); Bdh = dh + mx0(DT * fl[1]);
        Bwl = wl + mn0(DT * fl[2]); Bwh = wh + mx0(DT * fl[3]);
        ok = 0;
        for (it = 0; it < 30; it++) {
            f_enclose(Bdl, Bdh, Bwl, Bwh, pl, ph, hl, hh, dml, dmh, &fp, &k, g);
            nd0 = dl + mn0(DT * g[0]); nd1 = dh + mx0(DT * g[1]); nw0 = wl + mn0(DT * g[2]); nw1 = wh + mx0(DT * g[3]);
            if (nd0 >= Bdl && nd1 <= Bdh && nw0 >= Bwl && nw1 <= Bwh) { ok = 1; break; }
            pd = 0.1 * (nd1 - nd0) + 1e-12; pw_ = 0.1 * (nw1 - nw0) + 1e-15;
            if (nd0 - pd < Bdl) Bdl = nd0 - pd;
            if (nd1 + pd > Bdh) Bdh = nd1 + pd;
            if (nw0 - pw_ < Bwl) Bwl = nw0 - pw_;
            if (nw1 + pw_ > Bwh) Bwh = nw1 + pw_;
        }
        if (!ok) return t;
        if (!(Bdl > low && Bdh < u_lo)) return t;
        w2 = Bwl * Bwl > Bwh * Bwh ? Bwl * Bwl : Bwh * Bwh;
        Wsup = hh * w2 + G_sup(G, iu, ds_, Bdl, Bdh);
        if (!(Wsup < 0.0)) return t;
        dl = dl + DT * g[0]; dh = dh + DT * g[1];
        wl = wl + DT * g[2]; wh = wh + DT * g[3];
        step++; t = (double)step * DT;
    }
    return TMAX;
}
