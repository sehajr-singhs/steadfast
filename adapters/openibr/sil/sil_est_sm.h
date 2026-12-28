/* sil_est_sm: set-membership Thevenin impedance estimator for the Steadfast SIL. C99, static memory only.
 *
 * Model. Synchronous (dq) frame turning at a frequency w_f that is held fixed for each window. With V the PCC voltage
 * and I the current the inverter injects (network per unit, space vectors in that frame), an R-L Thevenin network obeys
 *     V(t) = E(t) + R I(t) + (X / w_n) (j w_f I(t) + dI/dt),            X = w_n L, w_n = 2 pi 60
 * at every instant. No term of the inverter's own dynamics enters: V and I are the same two signals on both sides.
 * Each window applies the linear functional D[x] = sum_k w_k e^{-j s Omega t_k} x_k / sum_k w_k (Nuttall window of
 * length T, s = +1 or -1, Omega a dither tone) to both sides; dI/dt is moved onto the window by summation by parts
 * (the window and its derivative vanish at both ends). One complex equation per tone and sign:
 *     Y = R A + X B + w,      Y = D[V],  A = D[I],  B = (j (w_f + s Omega) D[I] - D_wdot[I]) / w_n
 * The error w is bounded by eps, derived term by term (sil_est_sm.c, RESULT_EST.md):
 *   - sensor noise: iid Gaussian per phase sample, sigma known (sensor spec). The demodulated noise is circular complex
 *     Gaussian with a computed variance; radius t_g with P(|noise| > t_g) = p_g exactly.
 *   - quantization: per phase sample in [-lsb/2, lsb/2], conditional mean <= beta (Gaussian-dithered quantizer);
 *     Azuma-Hoeffding radius at probability p_q, plus beta times the L1 norm of the weights.
 *   - EMF: |E| <= E_max and E rotates at a constant |f| <= F_E in the frame during a window: |D[E]| <= E_max L(T, Omega),
 *     L bounded rigorously offline (sm_leak.py, sil_sm_leak_autogen.h).
 *   - unmodelled network dynamics (shunt, discretisation): |D[(Z_true - Z_RL) I]| <= delta_Z |Z| |A| (assumption A4,
 *     checked in the SIL with noise-free runs, see run_sil_sm.py modelcheck).
 *   - transport delay: V and I are delayed by the same number of samples, so the relation holds on the delayed pair.
 * |R| and |X| in eps are taken as the maxima over the current enclosure (valid because the truth is inside it).
 * The enclosure of (R, X) is a convex polygon, the prior box cut by the strips |Re(u^* (Y - R A - X B))| <= eps for
 * SM_NDIR unit directions u per equation (each strip contains the disk |w| <= eps, so the cut is an outer bound).
 * [SCR_lo, SCR_hi] = [1 / max |Z| over the polygon, 1 / min |Z| over the polygon].
 * Two online checks drop windows that would break the assumptions they can see: any clipped sample (A3), and a step of the
 * fundamental |V| by more than SM_VSTEP from its 0.5 s average (a grid EMF change inside the voltage band, A2). The
 * second is a detector, not a proof: a slow EMF change below the threshold is not seen. An empty polygon (inconsistent
 * data) resets the polygon to the prior box and drops the windows in progress.
 * Guarantee: if assumptions A1 to A5 hold, the true (R, X) is in the polygon except with probability at most
 * n_eq * p_eq (union bound over the equations used so far).
 */
#ifndef SIL_EST_SM_H
#define SIL_EST_SM_H

#define SM_NT 2        /* dither tones */
#define SM_NW 4        /* staggered windows, hop T/4 */
#define SM_NV 24       /* polygon vertex capacity */
#define SM_NDIR 8      /* strip directions per equation */

typedef struct { double re, im; } sm_c;

typedef struct {
    /* configuration (set by sm_init) */
    double dt, T, f_tone[SM_NT], w_n;
    double sig_v, sig_i, lsb_v, lsb_i, fs_v, fs_i;   /* noise sigma per phase sample, ADC step and full scale [pu] */
    double e_max, delta_z, p_eq;
    /* constants */
    long N, hop;
    double W0, w2, wd2, wd1, leak[SM_NT], beta_v, beta_i, kg, kq;
    /* SRF-PLL (frequency only) and the frame */
    sm_c r_pll, vlp; double w_int, w_pll, w_lp, vmag, vref;   /* vmag = |low-passed dq voltage|, vref = its 0.5 s average */
    sm_c r_f, r_fstep; double w_f;
    /* window and tone rotators */
    sm_c r1, r1step, rt[SM_NT], rtstep[SM_NT];
    long nseg, nvalid; int frame_set;
    /* window accumulators: [window][tone][sign] of D[V], D[I], D_wdot[I] (unnormalised) */
    sm_c sv[SM_NW][SM_NT][2], si[SM_NW][SM_NT][2], sd[SM_NW][SM_NT][2];
    /* enclosure */
    double px[SM_NV], py[SM_NV]; int nv;   /* double: rounding a vertex to float could move it inward */
    /* outputs and counters */
    double scr_lo, scr_hi, scr_hat, z_lo, z_hi, r_lo, r_hi, x_lo, x_hi;
    int ready;
    long n_eq, n_win, n_skip, n_reset, n_abort, n_clip, n_step;
} sil_est_sm;

/* optional diagnostics, kept out of the estimator state: residual of each equation at a known true (R, X) */
typedef struct {
    int have_truth; double R, X;
    double max_ratio;        /* max over equations of |Y - R A - X B| / eps (must stay below 1) */
    double max_model;        /* max over equations of |Y - R A - X B| / (|Z| |A|) (noise-free runs: empirical delta_Z) */
    double eps_last, a_last, parts_last[5];   /* last equation: eps, |A|, eps parts (gauss, quant, bias, emf, model) */
    long n_out;              /* equations whose disk missed the truth */
} sm_diag;

/* tones f1, f2 [Hz], window T [s] (T * f must be in the leakage table), noise and ADC spec, assumption parameters.
 * Returns 0 if configured, -1 if (T, f) has no rigorous leakage bound. */
int sm_init(sil_est_sm *e, double dt, double T, double f1, double f2, double sig_v, double sig_i, int bits,
            double fs_v, double fs_i, double e_max, double delta_z, double p_eq);
/* one 3-phase sample (pu of rated peak). ok = the host's own validity (PWM on, estimation time reached). */
void sm_update(sil_est_sm *e, const double v[3], const double i[3], int ok, sm_diag *dg);

#endif
