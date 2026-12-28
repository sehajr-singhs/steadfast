/* emt4_host.c (EMT4; started as a copy of adapters/emt3/emt3_host.c): one EMT run of a grid-forming controller on the averaged-switch LCL plant (plant.c), with the
 * Steadfast supervisory stack (ADC model, online Thevenin estimator, tuner, C guard) in the loop. Prints one JSON line.
 *
 * Two builds (build.sh):
 *   emt3_generic.exe   EMT_ARCH = droop | dvoc, linked with the UNCHANGED repo guard (guard/steadfast_guard.c) and the
 *                      repo's generic phasor tables (guard/ autogen headers, verify/model.py certificate).
 *   emt3_openibr.exe   (ARCH_OPENIBR) OpenIBR's gfm_battery_app.c / machine_model_A (VSM) and companions, linked
 *                      unchanged from the local checkout; the SAME guard source compiled against the OpenIBR tables
 *                      written by adapters/openibr/sil/gen_tables.py (the SIL tables).
 *
 * Plant 40 kHz (exact ZOH step). ADC 12 bit (V 1.5 pu, I 2.5 pu full scale, sigma 0.005 pu), sampled every 50 us,
 * 2-sample (100 us) transport delay seen by the controller and the estimator. Estimator: adapters/openibr/sil/sil_est.c
 * with its own 4 pu voltage channel (the P2 fix). Controllers: droop and dVOC at 10 kHz, OpenIBR at its own 5 kHz.
 *
 * Env (all optional): EMT_ARCH, EMT_SCR, EMT_RG, EMT_POLICY = fixed | static | tuner | steadfast | oracle,
 * EMT_H, EMT_D, EMT_P (fixed policy), EMT_STATIC_H, EMT_STATIC_D, EMT_STATIC_P, EMT_TREQ, EMT_SEED,
 * EMT_EV = none | sag | b2b | slg | ll | 3ph | jump | rocof, EMT_VF, EMT_TF, EMT_T0, EMT_GAP, EMT_RF, EMT_JUMP [deg],
 * EMT_ROCOF [Hz/s], EMT_DF [Hz], EMT_TPOST, EMT_TRACE (CSV path, 1 kHz).
 */
#define _USE_MATH_DEFINES
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "plant.h"
#include "sil_est.h"
#include "steadfast_guard.h"
#include "steadfast_envelope_autogen.h"

#ifdef ARCH_OPENIBR
#include <stdbool.h>
#include "gfm_battery_app.h"
#include "test_harness/ac_network.h"
#include "c_language_library/gfm_essentials/machine_model_A/machineModel_A_autogen.h"
#include "sil_tuner_table.h"
#else
#include "ctrl.h"
#include "tuner_generic.h"
#endif

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#define W0 (2.0 * M_PI * 60.0)
#define DTP (1.0 / 40e3)
#define SUP_SUB 2          /* 50 us supervisory / ADC */
#define MAXDELAY 8

static double env_d(const char *k, double d) { const char *v = getenv(k); return v ? atof(v) : d; }
static const char *env_s(const char *k, const char *d) { const char *v = getenv(k); return v ? v : d; }

static unsigned long long rng_s = 88172645463325252ULL, rng_e = 0x2545F4914F6CDD1DULL;
static double ur(unsigned long long *s) { *s ^= *s << 13; *s ^= *s >> 7; *s ^= *s << 17; return ((*s >> 11) + 0.5) * (1.0 / 9007199254740992.0); }
static double gr(unsigned long long *s) { double a = ur(s), b = ur(s); return sqrt(-2.0 * log(a)) * cos(2.0 * M_PI * b); }
static double adc(double x, double fs, int bits, double noise)
{
    double lsb = 2.0 * fs / (double)(1 << bits);
    x += noise;
    if (x > fs - lsb) x = fs - lsb;
    if (x < -fs) x = -fs;
    return floor(x / lsb + 0.5) * lsb;
}

#define NCAND (HF_N_H * HF_N_D)
static void cand(int k, float *H, float *D) { *H = HF_H_GRID[k / HF_N_D]; *D = HF_D_GRID[k % HF_N_D]; }
static int nearest_scr(double s) { int i, b = 0; for (i = 1; i < HF_N_SCR; i++) if (fabs(HF_SCR_GRID[i] - s) < fabs(HF_SCR_GRID[b] - s)) b = i; return b; }

#ifdef ARCH_OPENIBR
/* SIL semantics: grid-point guard (hf_guard_admit_snap) at scr_lo and every grid SCR inside the interval */
static hf_decision g1(float scr, float H, float D, float t) { hf_proposal p; p.scr_est = scr; p.scr_rel_err = 0.0f; p.H = H; p.D = D; return hf_guard_admit_snap(&p, t); }
static hf_decision guard_iv(double lo, double hi, float H, float D, float t)
{
    hf_decision o = g1((float)lo, H, D, t), d; int i;
    for (i = 0; i < HF_N_SCR; i++)
        if (HF_SCR_GRID[i] > lo && HF_SCR_GRID[i] <= hi) {
            d = g1(HF_SCR_GRID[i], H, D, t);
            if (!d.admitted) o.admitted = 0;
            if (d.cct_lb < o.cct_lb) o.cct_lb = d.cct_lb;
            if (!d.proved) o.proved = 0;
        }
    return o;
}
static int tuner(double scr_hat, float t)
{
    int s = nearest_scr(scr_hat), k, iv = SIL_N_VF - 1;
    for (k = 0; k < NCAND; k++) if (SIL_CCT_VF[iv][s][k / HF_N_D][k % HF_N_D] >= t) return k;
    return NCAND - 1;
}
#else
/* EMT4: EMT_GUARD = arch (default): the per-architecture tables and the ramp rule; generic: the EMT3 behaviour */
static int g_arch = HF_ARCH_DROOP_PI, g_use_arch = 1; static float g_ramp = 0.5f;
static hf_decision guard_iv(double lo, double hi, float H, float D, float t)
{
    if (g_use_arch) return hf_guard_admit_arch_ramp(g_arch, (float)lo, hi > 1e6 ? INFINITY : (float)hi, 1.0f, H, D, t, g_ramp);
    return hf_guard_admit_range((float)lo, hi > 1e6 ? INFINITY : (float)hi, H, D, t);
}
static int tuner(double scr_hat, float t)
{
    int s = nearest_scr(scr_hat), k, it = 0, j;
    for (j = 0; j < TUN_N_T; j++) if (fabs(TUN_T[j] - t) < fabs(TUN_T[it] - t)) it = j;
    for (k = 0; k < NCAND; k++) if (TUN_OK[it][s][k / HF_N_D][k % HF_N_D]) return k;
    return NCAND - 1;
}
/* proved ride-through time of (H, D) at power P over [lo, hi] from the tables, through the guard's own calls */
static double proved_time(double lo, double hi, double P, float H, float D)
{
    double a = 0.0, b = 0.3; int it;
    float fhi = hi > 1e6 ? INFINITY : (float)hi;
    if (g_use_arch) { hf_decision d = hf_guard_admit_arch(g_arch, (float)lo, fhi, (float)P, H, D, 0.0f); return d.proved ? d.cct_lb : -1.0; }
    if (P >= 0.999) return guard_iv(lo, hi, H, D, 0.0f).proved ? guard_iv(lo, hi, H, D, 0.0f).cct_lb : -1.0;
    for (it = 0; it < 30; it++) {
        double m = 0.5 * (a + b);
        hf_derate r = hf_guard_derate((float)lo, fhi, (float)P, H, D, (float)m);
        if (r.proved && r.p_max >= (float)P - 1e-4f) a = m; else b = m;
    }
    return a;
}
#endif

int main(void)
{
#ifdef ARCH_OPENIBR
    const char *arch = "openibr";
#else
    const char *arch = env_s("EMT_ARCH", "droop");
    int is_dvoc = !strcmp(arch, "dvoc");
#endif
    const char *policy = env_s("EMT_POLICY", "fixed"), *ev = env_s("EMT_EV", "none");
    int pol_fixed = !strcmp(policy, "fixed"), pol_static = !strcmp(policy, "static"), pol_tuner = !strcmp(policy, "tuner");
    int pol_hold = !strcmp(policy, "steadfast"), pol_oracle = !strcmp(policy, "oracle");
    double scr = env_d("EMT_SCR", 5.0), Rg = env_d("EMT_RG", 0.02);
    float treq = (float)env_d("EMT_TREQ", 0.15);
    double VF = env_d("EMT_VF", 0.0), TF = env_d("EMT_TF", 0.15), GAP = env_d("EMT_GAP", 0.6), RF = env_d("EMT_RF", 0.01);
    double JUMP = env_d("EMT_JUMP", 25.0) * M_PI / 180.0, ROCOF = env_d("EMT_ROCOF", 5.0), DF = env_d("EMT_DF", 1.0);
    int ev_sag = !strcmp(ev, "sag"), ev_b2b = !strcmp(ev, "b2b"), ev_slg = !strcmp(ev, "slg"), ev_ll = !strcmp(ev, "ll");
    int ev_3ph = !strcmp(ev, "3ph"), ev_jump = !strcmp(ev, "jump"), ev_rocof = !strcmp(ev, "rocof");
    double sH = env_d("EMT_STATIC_H", 2.0), sD = env_d("EMT_STATIC_D", 20.0), sP = env_d("EMT_STATIC_P", 1.0);
    double fH = env_d("EMT_H", sH), fD = env_d("EMT_D", sD), fP = env_d("EMT_P", 1.0);
    int bits = 12, delay = (int)env_d("EMT_DELAY", 2); double sv = 0.005, si = 0.005, FSV = 1.5, FSI = 2.5, FSVE = 4.0;
    double qd = 0.1, fd = 3.0;
#ifdef ARCH_OPENIBR
    double T0 = env_d("EMT_T0", 6.0), t_est0 = 2.6, t_commit = 5.5, t_dither = 2.2;
    double VB = VLL_NOM * sqrt(2.0 / 3.0), IB = I_RATED * sqrt(2.0);
    bool pwm = false;
    int CSUB = 8;
#else
    double T0 = env_d("EMT_T0", pol_fixed ? 4.0 : 6.0), t_est0 = 1.0, t_commit = 4.0, t_dither = 0.6;
    int pwm = 1, CSUB = 4;
    droop_t dr; dvoc_t dv;
#endif
    int use_est = !(pol_fixed || pol_static);
#ifndef ARCH_OPENIBR
    g_arch = is_dvoc ? HF_ARCH_DVOC_VI : HF_ARCH_DROOP_PI;
    g_use_arch = strcmp(env_s("EMT_GUARD", "arch"), "generic") != 0;
    g_ramp = env_d("EMT_PCOMM", 0.5) < 0.999 ? 0.5f : 0.0f;    /* a setpoint ramp follows the commit unless commissioned at 1 pu */
#endif
    int dith = (int)env_d("EMT_DITHER", use_est);   /* EMT4: dither can be forced on or off for any policy */
    double t_clr, Tend, tpost = env_d("EMT_TPOST", 3.0);
    plant_t pl;
    sil_est est;
    double ring[MAXDELAY + 1][4][3], ringe[MAXDELAY + 1][2][3]; int rpos = 0;
    double meas[4][3] = {{0}}, mease[2][3] = {{0}};     /* ctrl: vn, vp, i1, i2; est: v, i2 */
    double vb[3] = {0, 0, 0}, e[3], vn[3], vp[3];
    double thg = 0.0, fg = 60.0, ang = 0.0, pre_sum = 0.0, pre = 0.0, swing = 0.0, end_min = 1e9, end_max = -1e9, end_fs = 0.0;
    double pf_min = 1e9, pf_max = -1e9, pf_fs = 0.0; long pf_n = 0;
    long pre_n = 0, end_n = 0; int pre_done = 0, jumped = 0, tripped = 0;
    double fmin = 1e9, fmax = -1e9, dfmax = 0.0, t_last_out = -1.0, ipk = 0.0, edef = 0.0, ppre_s = 0.0; long ppre_n = 0;
    double sat_time = 0.0, vmin_pcc = 1e9; int diverged = 0, switched = 0;
    double t_sw = env_d("EMT_TSW", T0 - 1.0), pa_min = 1e9, pa_max = -1e9;
    /* EMT4 ramp check: hold P at EMT_PHOLD until EMT_THOLD, then ramp to the target at EMT_RATE pu/s (default 0.5) */
    double P_hold = env_d("EMT_PHOLD", 0.0), t_hold_end = env_d("EMT_THOLD", 0.0), env_rate = env_d("EMT_RATE", 0.5);
    double pr_slip = env_d("EMT_PROBE_SLIP", 0.0), pr_t0 = env_d("EMT_PROBE_T0", 1e9), pr_t1 = env_d("EMT_PROBE_T1", 1e9);
    /* decision */
    int committed = 0, k_prop = -1, nocert = 0, hold_until_ok = 0, sup_count = 0; double hold_t = 0;
    const char *path = "none";
    double H_used = pol_fixed ? fH : sH, D_used = pol_fixed ? fD : sD, P_used = pol_fixed ? fP : (pol_static ? sP : env_d("EMT_PCOMM", 0.5));
    /* estimator policies run at a commissioning power EMT_PCOMM (default 0.5 pu) with the static setting until the commit */
    double P_cmd = 0.0, P_target = P_used;
    hf_decision dprop = {0, 0.0f, 0}, dused = {0, 0.0f, 0};
    double scr_hat_c = 0, lo_c = 0, hi_c = 0, cct_used_true = -1.0, cct_used_iv = -1.0;
    long cov_n = 0, cov_in = 0;
    double zth_true, scr_exact;
    long n, nsteps;
    FILE *tr = getenv("EMT_TRACE") ? fopen(getenv("EMT_TRACE"), "w") : NULL;
    extern double env_tau_f, env_lambda;

    /* plant */
#ifdef ARCH_OPENIBR
    pl.X1 = 0.049; pl.R1 = 0.0087; pl.Bc = 0.02; pl.Rd = 1.5; pl.X2 = 0.02; pl.R2 = 0.002;
#else
    pl.X1 = 0.05; pl.R1 = 0.005; pl.Bc = 0.05; pl.Rd = 0.5; pl.X2 = is_dvoc ? 0.10 : 0.15; pl.R2 = 0.005;
#endif
    pl.Xg = 1.0 / scr; pl.Rg = Rg; pl.Rsh = 30.0; pl.Rf = RF;
    plant_init(&pl, DTP);
    {   /* exact Thevenin |Z| seen from the estimator's measurement point at 60 Hz (grid || Rsh, plus L2 for OpenIBR) */
        double gre = pl.Rg / (pl.Rg * pl.Rg + pl.Xg * pl.Xg) + 1.0 / pl.Rsh, gim = -pl.Xg / (pl.Rg * pl.Rg + pl.Xg * pl.Xg);
        double zr = gre / (gre * gre + gim * gim), zi = -gim / (gre * gre + gim * gim);
#ifdef ARCH_OPENIBR
        zr += pl.R2; zi += pl.X2;
#endif
        zth_true = sqrt(zr * zr + zi * zi); scr_exact = 1.0 / zth_true;
    }
    { int k; for (k = 0; k < 3; k++) pl.x[3 + k] = cos(-k * 2.0 * M_PI / 3.0); }   /* capacitor pre-charged to the grid */

    if (ev_sag || ev_slg || ev_ll || ev_3ph) t_clr = T0 + TF;
    else if (ev_b2b) t_clr = T0 + GAP + TF;
    else if (ev_rocof) t_clr = T0 + fabs(DF) / ROCOF;
    else t_clr = T0;
    Tend = t_clr + tpost;
    nsteps = (long)(Tend / DTP);

    rng_s ^= (unsigned long long)env_d("EMT_SEED", 1.0) * 0x9E3779B97F4A7C15ULL;
    rng_e ^= (unsigned long long)env_d("EMT_SEED", 1.0) * 0xBF58476D1CE4E5B9ULL;
    memset(ring, 0, sizeof(ring)); memset(ringe, 0, sizeof(ringe));
    env_tau_f = 0.05; env_lambda = 0.999;
    sil_est_init(&est, 60.0);
#ifdef ARCH_OPENIBR
    app_task_init(H_used, D_used, 1.0);
#else
    {   /* fixed runs start with a well-damped commissioning setting and switch to the test setting at t_sw */
        double h0 = pol_fixed ? env_d("EMT_HCOMM", 0.5) : H_used, d0 = pol_fixed ? env_d("EMT_DCOMM", 40.0) : D_used;
        droop_init(&dr, h0, d0, 0.0); dvoc_init(&dv, h0, d0, 0.0);
    }
#endif
    if (tr) fprintf(tr, "t,f_inv,f_g,ang,p,pm,vpcc,i1pk,H,D,P_cmd,scr_hat,scr_lo,scr_hi,sat,d0,d1,d2,d3,d4,d5,d6,d7\n");

    for (n = 0; n < nsteps; n++) {
        double t = n * DTP, Vg = 1.0, tm = t + 0.5 * DTP; int cfg = PL_NOFAULT, k;
        double f_inv;
        /* grid scenario */
        if ((ev_sag && t >= T0 && t < T0 + TF) || (ev_b2b && ((t >= T0 && t < T0 + TF) || (t >= T0 + GAP && t < T0 + GAP + TF)))) Vg = VF;
        if (t >= T0 && t < T0 + TF) { if (ev_slg) cfg = PL_SLG; if (ev_ll) cfg = PL_LL; if (ev_3ph) cfg = PL_3PH; }
        if (ev_rocof && t >= T0) { double d = ROCOF * (t - T0); if (d > fabs(DF)) d = fabs(DF); fg = 60.0 + (DF >= 0 ? d : -d); }
        if (ev_jump && t >= T0 && !jumped) { jumped = 1; thg += JUMP; ang -= JUMP; }
        for (k = 0; k < 3; k++) e[k] = Vg * cos(thg + M_PI * fg * DTP - k * 2.0 * M_PI / 3.0);   /* EMF at the step midpoint */
        thg += 2.0 * M_PI * fg * DTP;
        (void)tm;
        plant_step(&pl, cfg, vb, e);
#ifdef ARCH_OPENIBR
        if (!pwm) { pl.x[0] = pl.x[1] = pl.x[2] = 0.0; }
#endif
        plant_out(&pl, cfg, vn, vp);
        if ((n & 1023) == 0) { int j, bad = 0; for (j = 0; j < PL_NX; j++) if (!(fabs(pl.x[j]) < 1e3)) bad = 1; if (bad) { diverged = 1; break; } }

        /* ADC + supervisory at 50 us */
        if (n % SUP_SUB == 0) {
            int rd, c;
            for (k = 0; k < 3; k++) {
                ring[rpos][0][k] = adc(vn[k], FSV, bits, sv * gr(&rng_s));
                ring[rpos][1][k] = adc(vp[k], FSV, bits, sv * gr(&rng_s));
                ring[rpos][2][k] = adc(PL_I1(&pl, k), FSI, bits, si * gr(&rng_s));
                ring[rpos][3][k] = adc(PL_I2(&pl, k), FSI, bits, si * gr(&rng_s));
#ifdef ARCH_OPENIBR
                ringe[rpos][0][k] = adc(vn[k], FSVE, bits, sv * gr(&rng_e));
#else
                ringe[rpos][0][k] = adc(vp[k], FSVE, bits, sv * gr(&rng_e));
#endif
                ringe[rpos][1][k] = adc(PL_I2(&pl, k), FSI, bits, si * gr(&rng_e));
            }
            rd = (rpos - delay + (MAXDELAY + 1)) % (MAXDELAY + 1);
            for (c = 0; c < 4; c++) for (k = 0; k < 3; k++) meas[c][k] = ring[rd][c][k];
            for (c = 0; c < 2; c++) for (k = 0; k < 3; k++) mease[c][k] = ringe[rd][c][k];
            rpos = (rpos + 1) % (MAXDELAY + 1);
            if (use_est) {
                double vm = sil_est_frontend(&est, mease[0], mease[1], DTP * SUP_SUB);
                int ok_v = vm > 0.9 && vm < 1.1;
                if (!ok_v) { hold_until_ok = 1; hold_t = t; }
                if (hold_until_ok && ok_v && t - hold_t > 0.5) hold_until_ok = 0;
                if (++sup_count >= 20) { sup_count = 0; if (t >= t_est0 && !hold_until_ok && pwm) sil_est_rls(&est, t, 0.0); }
                sil_est_bound_chunk(&est);
                if (t >= t_est0 + 1.0 && t < T0 && est.bound_ready) { cov_n++; if (fabs(est.z_mag - zth_true) <= est.dz) cov_in++; }
            }
            /* commit once */
            if (use_est && !committed && t >= t_commit) {
                float H, D; int kk, kt;
                committed = 1;
                scr_hat_c = est.scr_hat; lo_c = est.scr_lo; hi_c = est.scr_hi;
                kt = tuner(scr_hat_c, treq); k_prop = kt; cand(kt, &H, &D);
                dprop = est.bound_ready ? guard_iv(lo_c, hi_c, H, D, treq) : dprop;
                if (pol_tuner) { H_used = H; D_used = D; P_target = 1.0; path = "tuner"; }
                else {
                    double lo = lo_c, hi = hi_c;
                    int found = -1;
                    if (pol_oracle) { lo = hi = scr_exact; }
                    if (pol_oracle || est.bound_ready)
                        for (kk = kt; kk < NCAND; kk++) { cand(kk, &H, &D); if (guard_iv(lo, hi, H, D, treq).admitted) { found = kk; break; } }
                    if (found >= 0) { cand(found, &H, &D); H_used = H; D_used = D; P_target = 1.0; path = found == kt ? "admitted" : "stepped"; dused = guard_iv(lo, hi, H, D, treq); }
                    else {
#ifndef ARCH_OPENIBR
                        hf_derate r = g_use_arch ? hf_guard_derate_arch(g_arch, (float)lo, hi > 1e6 ? INFINITY : (float)hi, 1.0f, 0.0f, 0.0f, treq, g_ramp)
                                                 : hf_guard_derate((float)lo, hi > 1e6 ? INFINITY : (float)hi, 1.0f, 0.0f, 0.0f, treq);
                        if (r.proved && (pol_oracle || est.bound_ready)) { H_used = r.H; D_used = r.D; P_target = r.p_max; path = "derate"; dused.admitted = 1; dused.proved = 1; dused.cct_lb = r.cct_lb; }
                        else
#endif
                        { nocert = 1; H_used = sH; D_used = sD; P_target = sP; path = "nocert"; }
                    }
                }
#ifdef ARCH_OPENIBR
                set_machineModel_MECHANICAL_CFG_InertialConstant(H_used);
                set_machineModel_MECHANICAL_CFG_kDamper(D_used);
                machineModel_update_derived_config();
                cct_used_true = guard_iv(scr_exact, scr_exact, (float)H_used, (float)D_used, 0.0f).cct_lb;
                cct_used_iv = guard_iv(lo_c, hi_c, (float)H_used, (float)D_used, 0.0f).cct_lb;
#else
                droop_set_hd(&dr, H_used, D_used); dvoc_set_hd(&dv, H_used, D_used);
                cct_used_true = proved_time(scr_exact, scr_exact, P_target, (float)H_used, (float)D_used);
                cct_used_iv = est.bound_ready ? proved_time(lo_c, hi_c, P_target, (float)H_used, (float)D_used) : -1.0;
#endif
                P_used = P_target;
            }
        }
        if (!use_est && n == 0) {
#ifdef ARCH_OPENIBR
            cct_used_true = guard_iv(scr_exact, scr_exact, (float)H_used, (float)D_used, 0.0f).cct_lb;
#else
            cct_used_true = proved_time(scr_exact, scr_exact, P_used, (float)H_used, (float)D_used);
#endif
        }

#ifndef ARCH_OPENIBR
        if (pol_fixed && !switched && t >= t_sw) { switched = 1; droop_set_hd(&dr, H_used, D_used); dvoc_set_hd(&dv, H_used, D_used); }
#endif
        /* controller */
        if (n % CSUB == 0) {
            double Ts = CSUB * DTP, q = (dith && t > t_dither) ? qd * sin(2.0 * M_PI * fd * t) : 0.0;
            /* dispatch: ramp to the target at 0.5 pu/s from t = 0.1 s */
            if (t > 0.1) { double st = env_rate * Ts, tgt = (t < t_hold_end) ? P_hold : P_target;
                if (P_cmd < tgt - st) P_cmd += st; else if (P_cmd > tgt + st) P_cmd -= st; else P_cmd = tgt; }
#ifdef ARCH_OPENIBR
            {
                double vin[3], iin[3], vbr[3];
                for (k = 0; k < 3; k++) { vin[k] = meas[0][k] * VB; iin[k] = meas[2][k] * IB; }
                app_task_5kHz(vbr, &pwm, vin, iin, 900.0, (t > 0.5 ? P_cmd : 0.0) * S_RATED, q * S_RATED, true, 1.0e6, -1.0e6);
                for (k = 0; k < 3; k++) vb[k] = vbr[k] / VB;
            }
#else
            ctrl_slip = (t >= pr_t0 && t < pr_t1) ? pr_slip : 1e300;
            if (is_dvoc) { dv.Pset = P_cmd; dv.Qset = q; dvoc_step(&dv, meas[2], Ts, delay * SUP_SUB * DTP, vb); }
            else { dr.Pset = P_cmd; dr.Qset = q; droop_step(&dr, meas[0], meas[2], meas[3], Ts, delay * SUP_SUB * DTP, vb); }
#endif
        }
#ifdef ARCH_OPENIBR
        f_inv = machineModel_OUT.fRotor;
        if (!pwm && t >= T0 && !tripped) tripped = 1;
#else
        f_inv = 60.0 * (1.0 + (is_dvoc ? dv.w : dr.w));
#endif
        /* monitoring */
        ang += 2.0 * M_PI * (f_inv - fg) * DTP;
        {
            double p = (vp[0] * PL_I2(&pl, 0) + vp[1] * PL_I2(&pl, 1) + vp[2] * PL_I2(&pl, 2)) / 1.5, ia;
            if (t >= T0 - 0.3 && t < T0) { pre_sum += ang; pre_n++; ppre_s += p; ppre_n++; }
            if (t >= 1.0 && t < T0) { if (ang < pa_min) pa_min = ang; if (ang > pa_max) pa_max = ang; }
            if (t >= T0 - 0.5 && t < T0) { pf_n++; pf_fs += f_inv - fg; if (ang < pf_min) pf_min = ang; if (ang > pf_max) pf_max = ang; }
            if (t >= T0) {
                if (!pre_done) { pre_done = 1; pre = pre_n ? pre_sum / pre_n : ang; }
                if (fabs(ang - pre) > swing) swing = fabs(ang - pre);
                if (f_inv < fmin) fmin = f_inv;
                if (f_inv > fmax) fmax = f_inv;
                if (fabs(f_inv - fg) > dfmax) dfmax = fabs(f_inv - fg);
                if (t >= t_clr && fabs(f_inv - fg) > 0.05) t_last_out = t;
                for (k = 0; k < 3; k++) { ia = fabs(PL_I1(&pl, k)); if (ia > ipk) ipk = ia; }
                edef += (1.0 - p) * DTP;
#ifndef ARCH_OPENIBR
                if (is_dvoc ? dv.sat : dr.sat) sat_time += DTP;
#endif
                if (t < t_clr) { double vm = sqrt((vp[0] * vp[0] + vp[1] * vp[1] + vp[2] * vp[2]) / 1.5); if (vm < vmin_pcc) vmin_pcc = vm; }
            }
            if (t >= Tend - 0.5) { end_n++; end_fs += f_inv - fg; if (ang < end_min) end_min = ang; if (ang > end_max) end_max = ang; }
            if (tr && n % 40 == 0)
                fprintf(tr, "%.4f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.4f,%.2f,%.2f,%.4f,%.4f,%.4f,%.4f,%d", t, f_inv, fg, ang, p,
#ifdef ARCH_OPENIBR
                        0.0,
#else
                        is_dvoc ? dv.p_meas : dr.p_meas,
#endif
                        sqrt((vp[0] * vp[0] + vp[1] * vp[1] + vp[2] * vp[2]) / 1.5), fabs(PL_I1(&pl, 0)), H_used, D_used, P_cmd,
                        est.scr_hat, est.scr_lo, est.scr_hi > 1e6 ? -1.0 : est.scr_hi,
#ifdef ARCH_OPENIBR
                        pwm ? 1 : 0
#else
                        is_dvoc ? dv.sat : dr.sat
#endif
                        );
#ifndef ARCH_OPENIBR
            if (tr && n % 40 == 0) { int j; for (j = 0; j < 8; j++) fprintf(tr, ",%.4f", is_dvoc ? dv.dbg[j] : dr.dbg[j]); }
#endif
            if (tr && n % 40 == 0) fprintf(tr, "\n");
        }
    }
    if (tr) fclose(tr);
    {
        double fend = end_n ? end_fs / end_n : 1e9;
        int settled = fabs(fend) < 0.05 && end_max - end_min < 0.05, slipped = swing > M_PI;
        int nonfinite = !(fabs(ang) < 1e12) || diverged;
        double tset = t_last_out < 0 ? 0.0 : t_last_out - t_clr;
        if (nonfinite) { slipped = 1; settled = 0; }
        printf("{\"guard_tables\": \"%s\", \"arch\": \"%s\", \"policy\": \"%s\", \"ev\": \"%s\", \"SCR\": %g, \"scr_exact\": %.5f, \"Rg\": %g, \"VF\": %g, \"TF\": %g, \"GAP\": %g, \"RF\": %g, "
               "\"jump_deg\": %g, \"rocof\": %g, \"df\": %g, \"T0\": %g, \"t_clr\": %g, \"t_req\": %g, \"seed\": %g, ",
#ifdef ARCH_OPENIBR
               "openibr_sil",
#else
               g_use_arch ? "arch" : "generic",
#endif
               arch, policy, ev, scr, scr_exact, Rg, VF, TF, GAP, RF, JUMP * 180 / M_PI, ROCOF, DF, T0, t_clr, (double)treq, env_d("EMT_SEED", 1.0));
        printf("\"est\": {\"scr_hat\": %.5f, \"scr_lo\": %.5f, \"scr_hi\": %.5f, \"cov_n\": %ld, \"cov_in\": %ld}, ", scr_hat_c, lo_c, hi_c > 1e6 ? -1.0 : hi_c, cov_n, cov_in);
        printf("\"decision\": {\"path\": \"%s\", \"k_prop\": %d, \"prop_admitted\": %d, \"prop_cct_lb\": %g, \"H\": %g, \"D\": %g, \"P\": %g, \"no_cert\": %d, "
               "\"guard_admitted\": %d, \"guard_cct_lb\": %g, \"cct_used_true_scr\": %g, \"cct_used_est_interval\": %g}, ",
               path, k_prop, dprop.admitted, (double)dprop.cct_lb, H_used, D_used, P_used, nocert, dused.admitted, (double)dused.cct_lb, cct_used_true, cct_used_iv);
        printf("\"emt\": {\"slipped\": %d, \"settled\": %d, \"tripped\": %d, \"ride_through\": %d, \"max_swing_deg\": %.3f, \"f_min\": %.4f, \"f_max\": %.4f, "
               "\"df_max\": %.4f, \"t_settle\": %.4f, \"f_end_err\": %.5f, \"i_peak_pu\": %.4f, \"e_deficit_pu_s\": %.5f, \"window_s\": %.4f, \"p_pre\": %.5f, "
               "\"sat_s\": %.4f, \"vmin_pcc\": %.4f, \"nonfinite\": %d, \"prefault_ok\": %d, \"prefault_slip\": %d}}\n",
               slipped, settled, tripped, (!slipped && settled && !tripped) ? 1 : 0, swing * 180 / M_PI, fmin, fmax, dfmax, tset, fend, ipk, edef,
               Tend - T0, ppre_n ? ppre_s / ppre_n : 0.0, sat_time, vmin_pcc, nonfinite,
               (pf_n > 0 && fabs(pf_fs / pf_n) < 0.05 && pf_max - pf_min < 0.05 && !(diverged && pre_n == 0)) ? 1 : 0,
               (pa_max - pa_min > M_PI || (diverged && pre_n == 0)) ? 1 : 0);
    }
    return 0;
}
