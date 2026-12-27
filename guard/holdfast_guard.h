/* holdfast_guard: admission guard for grid-forming controller settings.
 *
 * A supervisory layer (fixed rules or a learned policy) proposes inertia H and damping D for the grid strength it
 * measures. The guard admits the proposal only if a proved ride-through time covers the required ride-through time;
 * otherwise the caller keeps its fallback setting. If nothing is proved at the requested power, hf_guard_derate
 * returns the largest proved pre-fault power, so the inverter can derate instead of tripping.
 *
 * No heap, no recursion, a few hundred compares per call. Tables: holdfast_envelope_autogen.h (grid points),
 * holdfast_cells_autogen.h (2-D cells at grid SCR), holdfast_cells3d_autogen.h (3-D cells with SCR intervals, and
 * the P0 table).
 */
#ifndef HOLDFAST_GUARD_H
#define HOLDFAST_GUARD_H

typedef struct {
    float scr_est;      /* estimated short-circuit ratio at the terminals */
    float scr_rel_err;  /* relative uncertainty of that estimate, e.g. 0.2 for +-20% */
    float H;            /* proposed inertia constant [s] */
    float D;            /* proposed damping [pu] */
} hf_proposal;

typedef struct {
    int   admitted;     /* 1 = cct_lb >= t_req */
    float cct_lb;       /* proved (or, legacy snap path only, unproved) ride-through lower bound [s]; 0 if outside */
    int   proved;       /* 1 = cct_lb is proved for every SCR in the evaluated SCR interval and this (H, D) */
} hf_decision;

typedef struct {
    int   proved;       /* 1 = p_max, H, D below are proved to ride through t_req; 0 = no proved power (trip) */
    float p_max;        /* largest proved pre-fault power [pu], at most p_req; 0 if proved = 0 */
    float p_cell_lo;    /* the proof holds for every P0 in [p_cell_lo, p_max] */
    float H;            /* setting to use: the requested one, or (if none requested) the cheapest proved cell corner */
    float D;
    float cct_lb;       /* proved ride-through time at that power [s] */
} hf_derate;

/* t_req: ride-through time the setting must be proved for [s].
 * SCR uncertainty: every SCR in [scr_est (1 - scr_rel_err), scr_est (1 + scr_rel_err)] must be covered.
 * scr_rel_err = 0 and scr_est exactly on a grid value uses the 2-D grid-SCR tables, exactly as before. */
hf_decision hf_guard_admit(const hf_proposal *p, float t_req);

/* Every SCR in [scr_lo, scr_hi] (scr_hi may be INFINITY) must be covered by proved 3-D cells; the bound is the
 * minimum proved value over the covering cells. Rejected (proved = 0) if scr_lo is below the weakest table SCR. */
hf_decision hf_guard_admit_range(float scr_lo, float scr_hi, float H, float D, float t_req);

/* Certified active-power ceiling. Searches the P0 table from the cell that contains p_req downwards and returns
 * the highest P0 cell where a setting is proved for t_req over the whole SCR interval. H > 0: only that (H, D) is
 * tried; H <= 0: any (H, D) cell of the table, cheapest H first, then cheapest D. */
hf_derate hf_guard_derate(float scr_lo, float scr_hi, float p_req, float H, float D, float t_req);

/* Legacy guard (the published benchmarks): worst case SCR = scr_est (1 - scr_rel_err), snapped down to the next grid
 * SCR when off grid, with proved = 0 there (CCT is not monotone in SCR). Kept so earlier results reproduce. */
hf_decision hf_guard_admit_snap(const hf_proposal *p, float t_req);

/* ---------------------------------------------------------------- fleet rule (verify/fleet2, RESULT_FLEET2.md)
 * Several inverters behind one weak tie can each be admitted locally and still lose synchronism together: after a deep
 * sag the inverters that run close to the current limit stay current-limited for seconds, and with a constant P_ref the
 * current-limited mode has an unstable real mode. The fleet rule is local (no communication):
 *   1. foldback path: the inverter runs current-limit active-power foldback,
 *        P_ref = P0 * max(0, 1 - kp (|z| - IMAX) / IMAX)   while |z| > IMAX  (z = unlimited current reference),
 *      with kp inside the screened range [HF_FLEET_KP_LO, HF_FLEET_KP_HI]; then the local decision stands.
 *   2. no foldback: the setting must also lie in a screened cell table HF_FLEET_CELL_OK for its snapped planning SCR.
 * Both are screen results (simulation on one feeder, two tie strengths), not proofs. */
typedef struct {
    int   foldback;     /* 1 = current-limit P foldback is active in this inverter's controller */
    float kp;           /* foldback gain (see above) */
} hf_fleet_cfg;

enum { HF_FLEET_REJECT_LOCAL = 0, HF_FLEET_OK_FOLDBACK = 1, HF_FLEET_OK_TABLE = 2, HF_FLEET_REJECT_KP = 3,
       HF_FLEET_REJECT_TABLE = 4 };

typedef struct {
    hf_decision local;  /* unchanged single-inverter decision (hf_guard_admit) */
    int admitted;       /* local.admitted and the fleet rule holds */
    int rule;           /* one of the HF_FLEET_* codes above */
} hf_fleet_decision;

hf_fleet_decision hf_guard_admit_fleet(const hf_proposal *p, float t_req, const hf_fleet_cfg *cfg);

#endif
