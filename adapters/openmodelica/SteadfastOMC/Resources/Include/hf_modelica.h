/* Modelica external-function wrappers around the Steadfast C guard.
 * The guard source is included unchanged from the repository (guard/steadfast_guard.c); the quoted include is
 * resolved relative to this file, so the Modelica model compiles exactly the file the rest of the repo uses.
 * Scalar arguments only (Modelica external "C" cannot return the guard's structs). */
#ifndef HF_MODELICA_H
#define HF_MODELICA_H
#include "../../../../../guard/steadfast_guard.c"

/* Proved ride-through time [s] for (H, D) over every SCR in [scr_lo, scr_hi] at pre-fault power p0.
 * p0 == 1: hf_guard_admit_range (rated tables). Any p0 in [0.2, 1]: also the P0-cell table through hf_guard_derate
 * with t_req = 0 (returns the proof of the highest P0 cell that contains p0). The larger proved value is returned
 * (both are proofs for this point). *proved = 1 if at least one table covered the request. */
static double hfm_cct(double scr_lo, double scr_hi, double p0, double H, double D, int *proved)
{
    hf_decision d; hf_derate r; double best = 0.0; int ok = 0;
    if (p0 == 1.0) {
        d = hf_guard_admit_range((float)scr_lo, (float)scr_hi, (float)H, (float)D, 0.0f);
        if (d.proved) { ok = 1; if (d.cct_lb > best) best = d.cct_lb; }
    }
    r = hf_guard_derate((float)scr_lo, (float)scr_hi, (float)p0, (float)H, (float)D, 0.0f);
    if (r.proved && r.p_cell_lo <= (float)p0 && (float)p0 <= r.p_max) { ok = 1; if (r.cct_lb > best) best = r.cct_lb; }
    *proved = ok;
    return best;
}

/* Admission: proposal admitted iff a proof covers t_req. */
static int hfm_admit(double scr_lo, double scr_hi, double p0, double H, double D, double t_req, double *cct)
{
    int pr; double c = hfm_cct(scr_lo, scr_hi, p0, H, D, &pr);
    *cct = c;
    return (pr && c >= t_req) ? 1 : 0;
}
#endif
