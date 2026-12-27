/* sil_est_sm.c: set-membership Thevenin impedance estimator. See sil_est_sm.h for the model and the guarantee.
 * C99, no heap, no recursion, all state in sil_est_sm. Trig functions are called only in sm_init and when a new frame
 * epoch starts; the per-sample path uses rotators (complex multiplies) with renormalisation.
 */
#include "sil_est_sm.h"
#include "sil_sm_leak_autogen.h"
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define A0 0.355768
#define A1 0.487396
#define A2 0.144232
#define A3 0.012604
#define PRIOR_R_LO (-0.1)
#define PRIOR_R_HI 1.0
#define PRIOR_X_LO 0.0
#define PRIOR_X_HI 2.0
#define V_LO 0.9
#define V_HI 1.1
#define HOLD_S 0.1           /* valid time before a new epoch starts */
#define DRIFT_HZ 0.25        /* new epoch if the PLL frequency leaves the frame frequency by more than this */
#define SM_VSTEP 0.04        /* pu: |V| step against its 0.5 s average that drops the windows (EMF change detector) */

static sm_c cm(sm_c a, sm_c b) { sm_c r; r.re = a.re * b.re - a.im * b.im; r.im = a.re * b.im + a.im * b.re; return r; }
static sm_c cmc(sm_c a, sm_c b) { sm_c r; r.re = a.re * b.re + a.im * b.im; r.im = a.im * b.re - a.re * b.im; return r; } /* a * conj(b) */
static double cab(sm_c a) { return sqrt(a.re * a.re + a.im * a.im); }
static sm_c renorm(sm_c a) { double s = 0.5 * (3.0 - (a.re * a.re + a.im * a.im)); a.re *= s; a.im *= s; return a; }
static sm_c expj_small(double p)   /* e^{jp} for |p| < 0.1 by Taylor, error below 1e-12 */
{
    double p2 = p * p; sm_c r;
    r.re = 1.0 - p2 / 2.0 + p2 * p2 / 24.0 - p2 * p2 * p2 / 720.0;
    r.im = p * (1.0 - p2 / 6.0 + p2 * p2 / 120.0 - p2 * p2 * p2 / 5040.0);
    return r;
}

static double qbias(double lsb, double sig)
{   /* sup_x |E[Q(x + n) - (x + n)]| for n ~ N(0, sig^2), rounding quantizer: Fourier series of the sawtooth */
    double s = 0.0; int m;
    if (sig <= 0.0) return 0.5 * lsb;
    for (m = 1; m <= 64; m++) s += exp(-2.0 * M_PI * M_PI * (double)m * m * sig * sig / (lsb * lsb)) / m;
    s *= lsb / M_PI;
    return s < 0.5 * lsb ? s : 0.5 * lsb;
}

static void prior_box(sil_est_sm *e)
{
    e->nv = 4;
    e->px[0] = PRIOR_R_LO; e->py[0] = PRIOR_X_LO;
    e->px[1] = PRIOR_R_HI; e->py[1] = PRIOR_X_LO;
    e->px[2] = PRIOR_R_HI; e->py[2] = PRIOR_X_HI;
    e->px[3] = PRIOR_R_LO; e->py[3] = PRIOR_X_HI;
}

static void zero_window(sil_est_sm *e, int j)
{
    int t, s;
    for (t = 0; t < SM_NT; t++) for (s = 0; s < 2; s++) {
        e->sv[j][t][s].re = e->sv[j][t][s].im = 0.0;
        e->si[j][t][s].re = e->si[j][t][s].im = 0.0;
        e->sd[j][t][s].re = e->sd[j][t][s].im = 0.0;
    }
}

int sm_init(sil_est_sm *e, double dt, double T, double f1, double f2, double sig_v, double sig_i, int bits,
            double fs_v, double fs_i, double e_max, double delta_z, double p_eq)
{
    long k; int t, j, found;
    e->dt = dt; e->T = T; e->f_tone[0] = f1; e->f_tone[1] = f2; e->w_n = 2.0 * M_PI * 60.0;
    e->sig_v = sig_v; e->sig_i = sig_i; e->fs_v = fs_v; e->fs_i = fs_i;
    e->lsb_v = 2.0 * fs_v / (double)(1L << bits); e->lsb_i = 2.0 * fs_i / (double)(1L << bits);
    e->e_max = e_max; e->delta_z = delta_z; e->p_eq = p_eq;
    e->N = (long)floor(T / dt + 0.5); e->hop = e->N / SM_NW;
    e->W0 = e->w2 = e->wd2 = e->wd1 = 0.0;
    for (k = 0; k < e->N; k++) {
        double x = 2.0 * M_PI * (double)k / (double)e->N;
        double w = A0 - A1 * cos(x) + A2 * cos(2 * x) - A3 * cos(3 * x);
        double wd = (2.0 * M_PI / T) * (A1 * sin(x) - 2 * A2 * sin(2 * x) + 3 * A3 * sin(3 * x));
        e->W0 += w; e->w2 += w * w; e->wd2 += wd * wd; e->wd1 += fabs(wd);
    }
    found = 0;
    for (t = 0; t < SM_NT; t++) {
        e->leak[t] = 1.0;
        for (j = 0; j < SM_LEAK_N; j++)
            if (fabs(SM_LEAK_TAB[j][0] - T) < 1e-9 && fabs(SM_LEAK_TAB[j][1] - e->f_tone[t]) < 1e-9) { e->leak[t] = SM_LEAK_TAB[j][2]; found++; }
    }
    e->beta_v = qbias(e->lsb_v, sig_v); e->beta_i = qbias(e->lsb_i, sig_i);
    /* split of p_eq: 0.9 to the Gaussian disk, 0.1 to the quantization (two real components) */
    e->kg = sqrt(2.0 * log(1.0 / (0.9 * p_eq)));
    e->kq = sqrt(log(4.0 / (0.1 * p_eq)) / 2.0);
    e->r_pll.re = 1.0; e->r_pll.im = 0.0; e->w_int = 0.0; e->w_pll = e->w_lp = e->w_n; e->vmag = 0.0; e->vref = 0.0; e->vlp.re = e->vlp.im = 0.0;
    e->r_f = e->r_pll; e->r_fstep = e->r_pll; e->w_f = e->w_n;
    e->r1 = e->r_pll; e->r1step.re = cos(2.0 * M_PI / (double)e->N); e->r1step.im = sin(2.0 * M_PI / (double)e->N);
    for (t = 0; t < SM_NT; t++) {
        double p = 2.0 * M_PI * e->f_tone[t] * dt;
        e->rt[t] = e->r_pll; e->rtstep[t].re = cos(p); e->rtstep[t].im = -sin(p);
    }
    e->nseg = 0; e->nvalid = 0; e->frame_set = 0;
    for (j = 0; j < SM_NW; j++) zero_window(e, j);
    prior_box(e);
    e->scr_lo = 0.0; e->scr_hi = 1e9; e->scr_hat = 0.0; e->z_lo = 0.0; e->z_hi = 1e9;
    e->r_lo = PRIOR_R_LO; e->r_hi = PRIOR_R_HI; e->x_lo = PRIOR_X_LO; e->x_hi = PRIOR_X_HI;
    e->ready = 0; e->n_eq = e->n_win = e->n_skip = e->n_reset = e->n_abort = e->n_clip = e->n_step = 0;
    return (found == SM_NT && e->N % SM_NW == 0) ? 0 : -1;
}

/* keep the part of the polygon with a R + b X <= c. Returns 0 on success, 1 if skipped (capacity), 2 if empty. */
static int clip(sil_est_sm *e, double a, double b, double c)
{
    double ox[SM_NV + 1], oy[SM_NV + 1]; int n = 0, i, k;
    for (i = 0; i < e->nv; i++) {
        int j = (i + 1) % e->nv;
        double si = a * e->px[i] + b * e->py[i] - c, sj = a * e->px[j] + b * e->py[j] - c;
        if (si <= 0.0) { if (n > SM_NV) return 1; ox[n] = e->px[i]; oy[n] = e->py[i]; n++; }
        if ((si < 0.0 && sj > 0.0) || (si > 0.0 && sj < 0.0)) {
            double u = si / (si - sj);
            if (n > SM_NV) return 1;
            ox[n] = e->px[i] + u * (e->px[j] - e->px[i]); oy[n] = e->py[i] + u * (e->py[j] - e->py[i]); n++;
        }
    }
    if (n > SM_NV) return 1;
    if (n == 0) return 2;
    for (k = 0; k < n; k++) { e->px[k] = ox[k]; e->py[k] = oy[k]; }
    e->nv = n;
    return 0;
}

static void outputs(sil_est_sm *e)
{
    double zmax = 0.0, zmin = 1e18, cx = 0.0, cy = 0.0; int i, inside = 1, sgn = 0;
    e->r_lo = e->x_lo = 1e18; e->r_hi = e->x_hi = -1e18;
    for (i = 0; i < e->nv; i++) {
        int j = (i + 1) % e->nv;
        double x0 = e->px[i], y0 = e->py[i], x1 = e->px[j], y1 = e->py[j];
        double z = sqrt(x0 * x0 + y0 * y0), dx = x1 - x0, dy = y1 - y0, l2 = dx * dx + dy * dy, u, d, cr;
        if (z > zmax) zmax = z;
        u = l2 > 0.0 ? -(x0 * dx + y0 * dy) / l2 : 0.0;
        if (u < 0.0) u = 0.0;
        if (u > 1.0) u = 1.0;
        d = sqrt((x0 + u * dx) * (x0 + u * dx) + (y0 + u * dy) * (y0 + u * dy));
        if (d < zmin) zmin = d;
        cr = x0 * y1 - y0 * x1;            /* origin on the same side of every edge = inside */
        if (cr > 0.0) { if (sgn < 0) inside = 0; sgn = 1; } else if (cr < 0.0) { if (sgn > 0) inside = 0; sgn = -1; }
        if (x0 < e->r_lo) e->r_lo = x0;
        if (x0 > e->r_hi) e->r_hi = x0;
        if (y0 < e->x_lo) e->x_lo = y0;
        if (y0 > e->x_hi) e->x_hi = y0;
        cx += x0; cy += y0;
    }
    if (inside) zmin = 0.0;
    e->z_lo = zmin; e->z_hi = zmax;
    e->scr_lo = 1.0 / zmax;
    e->scr_hi = zmin > 1e-9 ? 1.0 / zmin : 1e9;
    cx /= e->nv; cy /= e->nv;
    e->scr_hat = 1.0 / sqrt(cx * cx + cy * cy);
}

static void abort_epoch(sil_est_sm *e);
/* returns 1 if the polygon went empty (the caller then drops the epoch) */
static int close_window(sil_est_sm *e, int j, sm_diag *dg)
{
    int t, s, m, i;
    for (t = 0; t < SM_NT; t++) for (s = 0; s < 2; s++) {
        double sg = s ? -1.0 : 1.0, Om = 2.0 * M_PI * e->f_tone[t], wfs = e->w_f + sg * Om;
        double rabs = 0.0, xabs = 0.0, zabs = 0.0, vn2, cn2, cn1, tg, tq, bias, emf, model, eps;
        sm_c Y, A, B, jw;
        for (i = 0; i < e->nv; i++) {
            double z = sqrt(e->px[i] * e->px[i] + e->py[i] * e->py[i]);
            if (fabs(e->px[i]) > rabs) rabs = fabs(e->px[i]);
            if (fabs(e->py[i]) > xabs) xabs = fabs(e->py[i]);
            if (z > zabs) zabs = z;
        }
        Y.re = e->sv[j][t][s].re / e->W0; Y.im = e->sv[j][t][s].im / e->W0;
        A.re = e->si[j][t][s].re / e->W0; A.im = e->si[j][t][s].im / e->W0;
        jw.re = 0.0; jw.im = wfs;
        B = cm(jw, e->si[j][t][s]);
        B.re = (B.re - e->sd[j][t][s].re) / (e->W0 * e->w_n); B.im = (B.im - e->sd[j][t][s].im) / (e->W0 * e->w_n);
        /* error radius */
        vn2 = sqrt(e->w2) / e->W0;                                                      /* ||w|| / W0 */
        cn2 = (rabs * sqrt(e->w2) + xabs / e->w_n * sqrt(wfs * wfs * e->w2 + e->wd2)) / e->W0;   /* >= ||c|| / W0 */
        cn1 = rabs + xabs / e->w_n * (fabs(wfs) + e->wd1 / e->W0);                      /* >= sum |c| / W0 */
        tg = e->kg * sqrt((2.0 / 3.0) * (e->sig_v * e->sig_v * vn2 * vn2 + e->sig_i * e->sig_i * cn2 * cn2));
        tq = sqrt(2.0) * e->kq * sqrt((2.0 / 3.0) * (e->lsb_v * e->lsb_v * vn2 * vn2 + e->lsb_i * e->lsb_i * cn2 * cn2));
        bias = 2.0 * (e->beta_v + e->beta_i * cn1);
        emf = e->e_max * e->leak[t];
        model = e->delta_z * zabs * cab(A);
        eps = (tg + tq + bias + emf + model) * (1.0 + 1e-9) + 1e-12;
        if (dg) {
            dg->eps_last = eps; dg->a_last = cab(A);
            dg->parts_last[0] = tg; dg->parts_last[1] = tq; dg->parts_last[2] = bias; dg->parts_last[3] = emf; dg->parts_last[4] = model;
            if (dg->have_truth) {
                sm_c r; double rr, zt = sqrt(dg->R * dg->R + dg->X * dg->X);
                r.re = Y.re - dg->R * A.re - dg->X * B.re; r.im = Y.im - dg->R * A.im - dg->X * B.im;
                rr = cab(r);
                if (rr / eps > dg->max_ratio) dg->max_ratio = rr / eps;
                if (rr / (zt * cab(A)) > dg->max_model) dg->max_model = rr / (zt * cab(A));
                if (rr > eps) dg->n_out++;
            }
        }
        /* strips in SM_NDIR directions */
        for (m = 0; m < SM_NDIR; m++) {
            double ph = M_PI * (double)m / SM_NDIR, c = cos(ph), sn = sin(ph);
            double al = A.re * c + A.im * sn, be = B.re * c + B.im * sn, ga = Y.re * c + Y.im * sn;
            int r1 = clip(e, al, be, ga + eps), r2 = (r1 == 2) ? 2 : clip(e, -al, -be, -ga + eps);
            if (r1 == 1) e->n_skip++;
            if (r2 == 1) e->n_skip++;
            if (r1 == 2 || r2 == 2) { e->n_reset++; prior_box(e); e->ready = 0; return 1; }   /* empty: an assumption failed */
        }
        e->n_eq++;
    }
    e->n_win++;
    e->ready = 1;
    outputs(e);
    return 0;
}

static void abort_epoch(sil_est_sm *e)
{
    int j;
    if (e->nseg > 0) e->n_abort++;
    for (j = 0; j < SM_NW; j++) zero_window(e, j);
    e->nseg = 0; e->frame_set = 0;
}

void sm_update(sil_est_sm *e, const double v[3], const double i[3], int ok, sm_diag *dg)
{
    sm_c va, ia, vp, vd, id, q[3]; int k, j, t, clipped = 0, inband;
    double pm, err, w;
    for (k = 0; k < 3; k++) {
        if (fabs(v[k]) >= e->fs_v - 1.5 * e->lsb_v || fabs(i[k]) >= e->fs_i - 1.5 * e->lsb_i) clipped = 1;
    }
    if (clipped) e->n_clip++;
    va.re = (2.0 / 3.0) * (v[0] - 0.5 * v[1] - 0.5 * v[2]); va.im = (2.0 / 3.0) * 0.8660254037844386 * (v[1] - v[2]);
    ia.re = (2.0 / 3.0) * (i[0] - 0.5 * i[1] - 0.5 * i[2]); ia.im = (2.0 / 3.0) * 0.8660254037844386 * (i[1] - i[2]);
    /* SRF-PLL, 5 Hz, frequency only */
    vp = cmc(va, e->r_pll);
    pm = cab(vp);
    {   /* fundamental magnitude: 10 ms low-pass of the dq voltage (the instantaneous magnitude carries PWM ripple) */
        double a = e->dt / (0.01 + e->dt);
        e->vlp.re += a * (vp.re - e->vlp.re); e->vlp.im += a * (vp.im - e->vlp.im);
        e->vmag = cab(e->vlp);
        e->vref += e->dt / (0.5 + e->dt) * (e->vmag - e->vref);
    }
    inband = (e->vmag >= V_LO && e->vmag <= V_HI);
    err = (inband && pm > 0.0) ? vp.im / pm : 0.0;
    {
        double wn = 2.0 * M_PI * 5.0, kp = 2.0 * 0.7 * wn, ki = wn * wn;
        e->w_int += ki * err * e->dt;
        w = e->w_n + kp * err + e->w_int;
    }
    e->w_pll = w;
    e->r_pll = renorm(cm(e->r_pll, expj_small(w * e->dt)));
    if (inband) e->w_lp += e->dt / (0.5 + e->dt) * (w - e->w_lp);

    if (fabs(e->vmag - e->vref) > SM_VSTEP) { if (e->nseg > 0) e->n_step++; clipped = 1; }
    if (!ok || clipped || e->vmag < V_LO || e->vmag > V_HI) { abort_epoch(e); e->nvalid = 0; return; }
    if (++e->nvalid < (long)(HOLD_S / e->dt)) return;
    if (e->frame_set && fabs(e->w_lp - e->w_f) > 2.0 * M_PI * DRIFT_HZ) abort_epoch(e);
    if (!e->frame_set) {   /* new epoch: freeze the frame frequency, align the frame with the voltage */
        e->w_f = e->w_lp;
        e->r_f = e->r_pll;
        e->r_fstep.re = cos(e->w_f * e->dt); e->r_fstep.im = sin(e->w_f * e->dt);
        e->r1.re = 1.0; e->r1.im = 0.0;
        for (t = 0; t < SM_NT; t++) { e->rt[t].re = 1.0; e->rt[t].im = 0.0; }
        e->nseg = 0; e->frame_set = 1;
    }
    vd = cmc(va, e->r_f); id = cmc(ia, e->r_f);
    q[0] = e->r1; q[1] = cm(q[0], q[0]); q[2] = cm(q[1], q[0]);
    for (j = 0; j < SM_NW; j++) {
        long st = (long)j * e->hop, kk;
        sm_c p1, p2, p3; double wv, wd;
        if (e->nseg < st) continue;
        kk = (e->nseg - st) % e->N;
        /* harmonic m of window j: q_m * e^{-j pi m j / 2} */
        p1 = q[0]; p2 = q[1]; p3 = q[2];
        {
            int r;
            for (r = 0; r < j; r++) {   /* multiply by e^{-j pi m / 2} = (-j)^m, j times */
                double tre;
                tre = p1.re; p1.re = p1.im; p1.im = -tre;                     /* * (-j) */
                p2.re = -p2.re; p2.im = -p2.im;                               /* * (-1) */
                tre = p3.re; p3.re = -p3.im; p3.im = tre;                     /* * (+j) */
            }
        }
        wv = A0 - A1 * p1.re + A2 * p2.re - A3 * p3.re;
        wd = (2.0 * M_PI / e->T) * (A1 * p1.im - 2.0 * A2 * p2.im + 3.0 * A3 * p3.im);
        for (t = 0; t < SM_NT; t++) {
            sm_c zp = e->rt[t], xv, xi;
            /* sign +: e^{-j Omega t}; sign -: e^{+j Omega t} */
            xv = cm(vd, zp); xi = cm(id, zp);
            e->sv[j][t][0].re += wv * xv.re; e->sv[j][t][0].im += wv * xv.im;
            e->si[j][t][0].re += wv * xi.re; e->si[j][t][0].im += wv * xi.im;
            e->sd[j][t][0].re += wd * xi.re; e->sd[j][t][0].im += wd * xi.im;
            xv = cmc(vd, zp); xi = cmc(id, zp);
            e->sv[j][t][1].re += wv * xv.re; e->sv[j][t][1].im += wv * xv.im;
            e->si[j][t][1].re += wv * xi.re; e->si[j][t][1].im += wv * xi.im;
            e->sd[j][t][1].re += wd * xi.re; e->sd[j][t][1].im += wd * xi.im;
        }
        if (kk == e->N - 1) {
            if (close_window(e, j, dg)) { abort_epoch(e); e->nvalid = 0; return; }
            zero_window(e, j);
        }
    }
    e->nseg++;
    e->r_f = renorm(cm(e->r_f, e->r_fstep));
    if (e->nseg % e->N == 0) { e->r1.re = 1.0; e->r1.im = 0.0; } else e->r1 = renorm(cm(e->r1, e->r1step));
    for (t = 0; t < SM_NT; t++) {
        double cyc = e->f_tone[t] * e->T;
        if (e->nseg % e->N == 0 && fabs(cyc - floor(cyc + 0.5)) < 1e-9) { e->rt[t].re = 1.0; e->rt[t].im = 0.0; }
        else e->rt[t] = renorm(cm(e->rt[t], e->rtstep[t]));
    }
}
