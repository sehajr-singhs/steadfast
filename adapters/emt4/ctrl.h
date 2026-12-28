/* ctrl: the two grid-forming controllers built for the EMT3 study (written for Steadfast, from public references).
 *
 * (b) droop: P-f droop with a first-order power filter, Q-V droop, cascaded dq voltage PI (filter capacitor voltage)
 *     and current PI (converter-side current), with a circular limiter on the current reference and conditional
 *     integration (anti-windup) of the voltage PI. Structure as in Pogaku, Prodanovic, Green, "Modeling, analysis and
 *     testing of autonomous operation of an inverter-based microgrid", IEEE Trans. Power Electron. 22(2), 2007; the
 *     circular current-reference limiter is the standard one surveyed in Fan, Liu, Zhao, Wu, Wang, "A review of
 *     current-limiting control of grid-forming inverters under symmetrical disturbances", IEEE Open J. Power
 *     Electron. 3, 2022.
 *     Mapping to the guard's (H, D): with mp = 1/D and power filter corner wc = D / (2H) [rad/s], the droop law
 *     w = mp (P* - Pf), Pf' = wc (P - Pf) is exactly 2H w' = P* - P - D w (w in pu of 60 Hz).
 * (c) dVOC: dispatchable virtual oscillator control in polar form (kappa = pi/2, inductive grid), Colombino, Gross,
 *     Brouillon, Dorfler, "Global phase and magnitude synchronization of coupled oscillators with application to the
 *     control of grid-forming power inverters", IEEE Trans. Autom. Control 64(11), 2019, and Seo, Colombino, Subotic,
 *     Johnson, Gross, Dorfler, "Dispatchable virtual oscillator control for decentralized inverter-dominated power
 *     systems: analysis and experiments", IEEE APEC 2019:
 *         theta_dot = w0 + eta (p_s / vs^2 - p / v^2),  v_dot = eta (q_s v / vs^2 - q / v) + eta alpha (vs^2 - v^2) v / vs^2.
 *     The oscillator voltage is applied directly as the bridge voltage (no inner loops). Current limiting: threshold
 *     virtual impedance (Paquette, Divan, "Virtual impedance current limiting for inverters in microgrids with
 *     synchronous generators", IEEE ECCE 2013, pp. 1039-1046). Mapping to (H, D): eta = w0 / D gives the droop
 *     slope 1/D; H enters only through a first-order filter on the measured p with corner D / (2H) (my addition,
 *     so that dVOC can be expressed in the guard's (H, D) table at all; with no filter dVOC has H = 0).
 */
#ifndef EMT3_CTRL_H
#define EMT3_CTRL_H

typedef struct {
    double H, D, wc, mp;            /* power filter corner and droop slope from (H, D) */
    double Pset, Qset, V0, nq, wq, imax;
    double kpv, kiv, kpi, kii, vbmax;
    double X1, Bc;                  /* filter values the controller knows (pu) */
    double theta, w, Pf, Qf, xv[2], xi[2];
    int sat;                        /* current reference limited at the last step */
    double p_meas;                  /* last instantaneous P (pu) */
    double dbg[8];                  /* vd, vq, i1d, i1q, idr, iqr, ud, uq (diagnostics) */
} droop_t;

typedef struct {
    double H, D, eta, wc, alpha, wq;
    double Pset, Qset, vstar;
    double ith, kr, sigma, vbmax;
    double theta, v, w, pf, qf;
    int sat; double p_meas;
    double dbg[8];                  /* EMT4: v, id, iq, rv, pf, qf, ud, uq (diagnostics) */
} dvoc_t;

void droop_init(droop_t *c, double H, double D, double theta0);
void droop_set_hd(droop_t *c, double H, double D);
/* one control step: measured cap-node voltage, converter current, grid-side current (abc, pu), step Ts, measurement
 * delay tau_d [s]. Writes the bridge voltage (abc, pu) to apply over the next step. */
void droop_step(droop_t *c, const double v[3], const double i1[3], const double i2[3], double Ts, double tau_d, double vb[3]);

void dvoc_init(dvoc_t *c, double H, double D, double theta0);
void dvoc_set_hd(dvoc_t *c, double H, double D);
void dvoc_step(dvoc_t *c, const double i1[3], double Ts, double tau_d, double vb[3]);

extern double ctrl_slip;     /* EMT4 probe hook, see ctrl.c */

#endif
