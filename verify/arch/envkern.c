/* envkern.c: the cells3d.py certificate (validated first-order fault-on integration + post-fault energy) with the
 * electrical power given as an ENVELOPE TABLE instead of a closed-form model. Architecture-independent: the reduced
 * model of an architecture enters only through Flo/Fhi (fault-on power band per angle interval, valid over the whole
 * parameter cell) and G (post-fault potential from the lower post-fault envelope). See cells_arch.py.
 * Same step logic as verify/cellkern.c. Build: gcc -O2 -shared -o envkern.dll envkern.c (no -ffast-math). */
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static double dmin4(double a, double b, double c, double d) { double m = a; if (b < m) m = b; if (c < m) m = c; if (d < m) m = d; return m; }
static double dmax4(double a, double b, double c, double d) { double m = a; if (b > m) m = b; if (c > m) m = c; if (d > m) m = d; return m; }
static double mn0(double x) { return x < 0 ? x : 0.0; }
static double mx0(double x) { return x > 0 ? x : 0.0; }

/* power band over angle interval [a, b]: intervals i with S_i = -pi + i ds, i = 0 .. ni-1.
 * Blocks of BLK intervals carry their own min / max (Blo, Bhi) so wide boxes cost O(width / BLK). */
#define BLK 64
static const double *g_Blo, *g_Bhi;
static int P_env(const double *Flo, const double *Fhi, int ni, double ds_, double a, double b, double *lo, double *hi)
{
    int i0 = (int)floor((a + M_PI) / ds_), i1 = (int)floor((b + M_PI) / ds_), i;
    double mn = INFINITY, mx = -INFINITY;
    if (i0 < 0 || i1 >= ni) return 0;
    i = i0;
    while (i <= i1) {
        if (i % BLK == 0 && i + BLK - 1 <= i1) { if (g_Blo[i / BLK] < mn) mn = g_Blo[i / BLK]; if (g_Bhi[i / BLK] > mx) mx = g_Bhi[i / BLK]; i += BLK; }
        else { if (Flo[i] < mn) mn = Flo[i]; if (Fhi[i] > mx) mx = Fhi[i]; i++; }
    }
    *lo = mn; *hi = mx;
    return 1;
}

static int f_env(double dl, double dh, double wl, double wh, double pl, double ph, double hl, double hh, double dml,
                 double dmh, const double *Flo, const double *Fhi, int ni, double ds_, double W0, double f[4])
{
    double Pl, Ph, num_lo, num_hi, c0, c1, c2, c3;
    if (!P_env(Flo, Fhi, ni, ds_, dl, dh, &Pl, &Ph)) return 0;
    num_lo = pl - Ph - dmax4(dml * wl, dml * wh, dmh * wl, dmh * wh);
    num_hi = ph - Pl - dmin4(dml * wl, dml * wh, dmh * wl, dmh * wh);
    c0 = num_lo / (2 * hl); c1 = num_lo / (2 * hh); c2 = num_hi / (2 * hl); c3 = num_hi / (2 * hh);
    f[0] = W0 * wl; f[1] = W0 * wh; f[2] = dmin4(c0, c1, c2, c3); f[3] = dmax4(c0, c1, c2, c3);
    return 1;
}

static double G_sup(const double *G, int iu, double ds_, double a, double b)
{
    int i0 = (int)floor((a + M_PI) / ds_), i1 = (int)ceil((b + M_PI) / ds_), i;
    double m = -INFINITY;
    if (i0 < 0) i0 = 0;
    if (i1 > iu) return INFINITY;
    for (i = i0; i <= i1; i++) if (G[i] > m) m = G[i];
    return m;
}

double box_cct_env(double hl, double hh, double dml, double dmh, double pl, double ph,
                   const double *Flo, const double *Fhi, const double *Blo, const double *Bhi, int ni, double ds_,
                   const double *G, int iu, double u_lo, double low, double d0_lo, double d0_hi,
                   double DT, double TMAX, double W0)
{
    double dl = d0_lo, dh = d0_hi, wl = 0.0, wh = 0.0, t = 0.0, fl[4], g[4];
    double Bdl, Bdh, Bwl, Bwh, nd0, nd1, nw0, nw1, pd, pw_, Wsup, w2;
    long step = 0; int it, ok;
    g_Blo = Blo; g_Bhi = Bhi;
    while (t < TMAX - 1e-12) {
        if (!f_env(dl, dh, wl, wh, pl, ph, hl, hh, dml, dmh, Flo, Fhi, ni, ds_, W0, fl)) return t;
        Bdl = dl + mn0(DT * fl[0]); Bdh = dh + mx0(DT * fl[1]);
        Bwl = wl + mn0(DT * fl[2]); Bwh = wh + mx0(DT * fl[3]);
        ok = 0;
        for (it = 0; it < 30; it++) {
            if (!f_env(Bdl, Bdh, Bwl, Bwh, pl, ph, hl, hh, dml, dmh, Flo, Fhi, ni, ds_, W0, g)) return t;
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
