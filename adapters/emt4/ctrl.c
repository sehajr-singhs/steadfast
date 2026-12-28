/* ctrl.c (EMT4 copy of adapters/emt3/ctrl.c; only change: the ctrl_slip probe hook, off by default): droop (cascaded PI, circular current-reference limiter) and dVOC (virtual-impedance limiter). See ctrl.h. */
#include "ctrl.h"
#include <math.h>
#include <stdlib.h>
static double ev(const char *k, double d) { const char *v = getenv(k); return v ? atof(v) : d; }
double ctrl_slip = 1e300;   /* EMT4 probe: if < 1e299, the frequency is forced to this value [pu] (quasi-static P(delta) sweeps) */
static double g_ff = 1.0, g_ffw = 0.0, g_ffd = 0.0, g_ffq = 0.0;

#define PI 3.14159265358979323846
#define W0 (2.0 * PI * 60.0)

static void park(const double x[3], double th, double *d, double *q)
{
    double c0 = cos(th), c1 = cos(th - 2 * PI / 3), c2 = cos(th + 2 * PI / 3);
    double s0 = sin(th), s1 = sin(th - 2 * PI / 3), s2 = sin(th + 2 * PI / 3);
    *d = 2.0 / 3.0 * (x[0] * c0 + x[1] * c1 + x[2] * c2);
    *q = -2.0 / 3.0 * (x[0] * s0 + x[1] * s1 + x[2] * s2);
}
static void ipark(double d, double q, double th, double x[3])
{
    x[0] = d * cos(th) - q * sin(th);
    x[1] = d * cos(th - 2 * PI / 3) - q * sin(th - 2 * PI / 3);
    x[2] = d * cos(th + 2 * PI / 3) - q * sin(th + 2 * PI / 3);
}

/* ---------------- droop ---------------- */
void droop_set_hd(droop_t *c, double H, double D) { c->H = H; c->D = D; c->mp = 1.0 / D; c->wc = D / (2.0 * H); }

void droop_init(droop_t *c, double H, double D, double theta0)
{
    double l1, cf, wbi = 2 * PI * 300.0, wbv = 2 * PI * 50.0;
    droop_set_hd(c, H, D);
    c->Pset = 0.0; c->Qset = 0.0; c->V0 = 1.0; c->nq = 0.05; c->wq = 2 * PI * 5.0; c->imax = 1.2;
    c->X1 = 0.05; c->Bc = 0.05; c->vbmax = 1.33;
    l1 = c->X1 / W0; cf = c->Bc / W0;
    c->kpi = l1 * wbi; c->kii = c->kpi * wbi / 10.0;
    c->kpv = cf * wbv * ev("DRP_KPV", 16.0); c->kiv = c->kpv * wbv / 4.0 * ev("DRP_KIV", 4.0);
    c->kpi *= ev("DRP_KPI", 1.0); c->nq = ev("DRP_NQ", c->nq); g_ff = ev("DRP_FF", 0.5); g_ffw = 2 * PI * ev("DRP_FFHZ", 0.0); g_ffd = g_ffq = 0.0;
    c->theta = theta0; c->w = 0.0; c->Pf = 0.0; c->Qf = 0.0;
    c->xv[0] = c->xv[1] = c->xi[0] = c->xi[1] = 0.0; c->sat = 0; c->p_meas = 0.0;
}

void droop_step(droop_t *c, const double v[3], const double i1[3], const double i2[3], double Ts, double tau_d, double vb[3])
{
    double thm = c->theta - (1.0 + c->w) * W0 * tau_d;     /* frame angle at the sampling instant */
    double vd, vq, i1d, i1q, i2d, i2q, p, q, vref, ed, eq, idr, iqr, mag, ud, uq, wr = (1.0 + c->w) * W0;
    park(v, thm, &vd, &vq); park(i1, thm, &i1d, &i1q); park(i2, thm, &i2d, &i2q);
    p = vd * i2d + vq * i2q; q = vq * i2d - vd * i2q; c->p_meas = p;
    /* outer droop loops */
    c->Pf += Ts * c->wc * (p - c->Pf);
    c->Qf += Ts * c->wq * (q - c->Qf);
    c->w = c->mp * (c->Pset - c->Pf);
    if (ctrl_slip < 1e299) c->w = ctrl_slip;
    vref = c->V0 + c->nq * (c->Qset - c->Qf);
    if (g_ffw > 0) { double a = 1.0 - exp(-g_ffw * Ts); g_ffd += a * (i2d - g_ffd); g_ffq += a * (i2q - g_ffq); } else { g_ffd = i2d; g_ffq = i2q; }
    /* voltage PI (dq), i2 feed-forward and capacitor decoupling */
    ed = vref - vd; eq = 0.0 - vq;
    idr = g_ff * g_ffd - wr * (c->Bc / W0) * vq + c->kpv * ed + c->kiv * c->xv[0];
    iqr = g_ff * g_ffq + wr * (c->Bc / W0) * vd + c->kpv * eq + c->kiv * c->xv[1];
    mag = sqrt(idr * idr + iqr * iqr);
    c->sat = mag > c->imax;
    if (c->sat) { idr *= c->imax / mag; iqr *= c->imax / mag; }
    else { c->xv[0] += Ts * ed; c->xv[1] += Ts * eq; }        /* conditional integration */
    /* current PI with voltage feed-forward and inductor decoupling */
    ud = vd - wr * (c->X1 / W0) * i1q + c->kpi * (idr - i1d) + c->kii * c->xi[0];
    uq = vq + wr * (c->X1 / W0) * i1d + c->kpi * (iqr - i1q) + c->kii * c->xi[1];
    mag = sqrt(ud * ud + uq * uq);
    if (mag > c->vbmax) { ud *= c->vbmax / mag; uq *= c->vbmax / mag; }
    else { c->xi[0] += Ts * (idr - i1d); c->xi[1] += Ts * (iqr - i1q); }
    c->theta += Ts * (1.0 + c->w) * W0;
    if (c->theta > PI) c->theta -= 2 * PI;
    c->dbg[0] = vd; c->dbg[1] = vq; c->dbg[2] = i1d; c->dbg[3] = i1q; c->dbg[4] = idr; c->dbg[5] = iqr; c->dbg[6] = ud; c->dbg[7] = uq;
    ipark(ud, uq, c->theta - 0.5 * Ts * (1.0 + c->w) * W0, vb);   /* ZOH: centre of the hold interval */
}

/* ---------------- dVOC ---------------- */
void dvoc_set_hd(dvoc_t *c, double H, double D) { c->H = H; c->D = D; c->eta = W0 / D; c->wc = D / (2.0 * H); }

void dvoc_init(dvoc_t *c, double H, double D, double theta0)
{
    dvoc_set_hd(c, H, D);
    c->alpha = 10.0; c->wq = 2 * PI * 5.0;
    c->Pset = 0.0; c->Qset = 0.0; c->vstar = 1.0;
    c->ith = 1.1; c->sigma = 5.0; c->vbmax = 1.33;
    /* |Zv| at 1.2 pu: kr * 0.1 * sqrt(1 + sigma^2) = 1/1.2 - 0.15 */
    c->kr = (1.0 / 1.2 - 0.15) / (0.1 * sqrt(1.0 + c->sigma * c->sigma));
    c->theta = theta0; c->v = 1.0; c->w = 0.0; c->pf = 0.0; c->qf = 0.0; c->sat = 0; c->p_meas = 0.0;
}

void dvoc_step(dvoc_t *c, const double i1[3], double Ts, double tau_d, double vb[3])
{
    double thm = c->theta - (1.0 + c->w) * W0 * tau_d, id, iq, p, q, mag, rv, xv, ud, uq, dth, dv, v2, vs2 = c->vstar * c->vstar;
    park(i1, thm, &id, &iq);
    p = c->v * id; q = -c->v * iq; c->p_meas = p;
    c->pf += Ts * c->wc * (p - c->pf);
    c->qf += Ts * c->wq * (q - c->qf);
    v2 = c->v * c->v;
    dth = c->eta * (c->Pset / vs2 - c->pf / v2);
    dv = c->eta * (c->Qset / vs2 - c->qf / v2) * c->v + c->eta * c->alpha / vs2 * (vs2 - v2) * c->v;
    if (ctrl_slip < 1e299) dth = ctrl_slip * W0;
    c->w = dth / W0;
    c->v += Ts * dv;
    if (c->v < 0.05) c->v = 0.05;
    c->theta += Ts * (W0 + dth);
    if (c->theta > PI) c->theta -= 2 * PI;
    /* threshold virtual impedance on the converter current */
    mag = sqrt(id * id + iq * iq);
    rv = mag > c->ith ? c->kr * (mag - c->ith) : 0.0; xv = c->sigma * rv; c->sat = rv > 0.0;
    ud = c->v - (rv * id - xv * iq);
    uq = 0.0 - (rv * iq + xv * id);
    mag = sqrt(ud * ud + uq * uq);
    if (mag > c->vbmax) { ud *= c->vbmax / mag; uq *= c->vbmax / mag; }
    c->dbg[0] = c->v; c->dbg[1] = id; c->dbg[2] = iq; c->dbg[3] = rv; c->dbg[4] = c->pf; c->dbg[5] = c->qf; c->dbg[6] = ud; c->dbg[7] = uq;
    ipark(ud, uq, c->theta - 0.5 * Ts * (1.0 + c->w) * W0, vb);
}
