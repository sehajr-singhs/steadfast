/* steadfast_guard: admission guard for grid-forming controller settings.
 *
 * A supervisory layer (fixed rules or a learned policy) proposes inertia H and damping D for the grid strength it
 * measures. The guard admits the proposal only if a proved ride-through time covers the required ride-through time;
 * otherwise the caller keeps its fallback setting. If nothing is proved at the requested power, hf_guard_derate
 * returns the largest proved pre-fault power, so the inverter can derate instead of tripping.
 *
 * No heap, no recursion, a few hundred compares per call. Tables: steadfast_envelope_autogen.h (grid points),
 * steadfast_cells_autogen.h (2-D cells at grid SCR), steadfast_cells3d_autogen.h (3-D cells with SCR intervals, and
 * the P0 table).
 */
#ifndef STEADFAST_GUARD_H
#define STEADFAST_GUARD_H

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

/* Joint IEEE 2800 style ride-through (verify/joint.py, table steadfast_joint_autogen.h): admits (H, D) only if a proof
 * covers, at once, a voltage sag (any of the table's sag depths) lasting up to t_req, a grid phase jump of up to
 * +-theta_deg at fault inception (undone at clearing), and a monotone grid frequency ramp with |ROCOF| <= rocof_hz_s
 * to a final offset of at most df_hz, for every SCR in [scr_lo, scr_hi] and the pre-fault power p0 [pu].
 * Every stored disturbance level whose class contains the request gives a valid bound; the largest is returned.
 * Rejected (proved = 0) if no level contains the request, or p0, SCR, H or D leave the table. */
hf_decision hf_guard_admit_joint(float scr_lo, float scr_hi, float p0, float H, float D, float t_req,
                                 float theta_deg, float rocof_hz_s, float df_hz);

/* ---- Physics extensions (RESULT_PHYS.md). Tables: steadfast_phys_autogen.h. ---- */

typedef struct {
    int   proved;       /* 1 = imax below is proved for t_req: ride-through (energy certificate) AND junction
                           temperature below its limit during the fault and after clearing at 1.2 pu */
    float imax;         /* short-term current limit to apply during the fault [pu]: the largest proved grid value
                           in 1.2..1.8; 1.2 (the static cap) if nothing is proved */
    float cct_lb;       /* proved time at imax [s]: min(energy proof, thermal proof) */
    float cct_fixed;    /* the same at the static 1.2 pu cap, for comparison [s] */
} hf_limit;

/* Thermal-aware short-term current limit. Every SCR in [scr_lo, scr_hi] must be covered (as hf_guard_admit_range).
 * p0: pre-fault power [pu]; the P0 cells (0.2..1.0) are used, and at p0 == 1 also the finer rated table.
 * tj0: junction temperature at fault inception [C]. Valid for any heat sink at or below 65 C; tj0 below 65 C is
 * treated as 65 C. Assumes the converter current stayed within 1.2 pu before the fault (see RESULT_PHYS.md).
 * The limit returns to 1.2 pu when the fault clears. */
hf_limit hf_guard_current_limit(float scr_lo, float scr_hi, float p0, float H, float D, float tj0, float t_req);

/* Fault classes for hf_guard_admit_fault. */
#define HF_FAULT_BAL 0   /* balanced sag: exactly hf_guard_admit */
#define HF_FAULT_SLG 1   /* single line to ground */
#define HF_FAULT_LL  2   /* line to line */
#define HF_FAULT_LLG 3   /* double line to ground */
#define HF_FAULT_ANY 4   /* all four classes: minimum of the proved values */

/* hf_guard_admit for a given fault class, rated power, dual-sequence limit |I1| + |I2| <= 1.2 pu with the negative
 * sequence given up to 0.5 of it, 2-omega ripple bounded. Unknown class: rejected with proved = 0. */
hf_decision hf_guard_admit_fault(const hf_proposal *p, float t_req, int fault_type);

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


/* ---------------------------------------------------------------- per-architecture tables (EMT4, RESULT_EMT4.md)
 * The tables above are proved for the generic phasor model (verify/model.py). hf_guard_admit_arch selects a table
 * proved for a reduced-order model of a specific controller architecture (verify/arch/reduced.py, fitted and checked
 * against EMT): the same certificate (verify/arch/cells_arch.py), cells over SCR x pre-fault power P0 x (H, D).
 *   HF_ARCH_GENERIC   the generic tables (hf_guard_admit_range at p0 >= 1, the derating table below that)
 *   HF_ARCH_DROOP_PI  P-f droop with a power filter, cascaded voltage / current PI, circular current-reference limit
 *                     with conditional integration (the voltage-PI integrator freezes in limiting)
 *   HF_ARCH_DVOC_VI   dVOC with a threshold virtual-impedance current limit
 * H and D are the swing-equation equivalents (droop: mp = 1/D, power-filter corner D/(2H); dVOC: eta = w0/D, the
 * same filter). Tables also carry an EMT ring-down screen: cells whose swing mode grew in EMT are set to 0. */
#define HF_ARCH_GENERIC  0
#define HF_ARCH_DROOP_PI 1
#define HF_ARCH_DVOC_VI  2

/* Fault ride-through certificate for architecture arch at pre-fault power p0 [pu] (0.2..1), every SCR in
 * [scr_lo, scr_hi]. Rejected (proved = 0) for an unknown arch or outside the table. */
hf_decision hf_guard_admit_arch(int arch, float scr_lo, float scr_hi, float p0, float H, float D, float t_req);

/* Dispatch-ramp rule (a screen, not a proof; verify/arch/ramp.py). A setpoint ramp at rate r acts on these controllers
 * as an extra setpoint of 2 H r / D while it lasts, so low damping cannot follow a ramp. Returns the smallest D for
 * which the screen passed at target power p0, every SCR in [scr_lo, scr_hi] and this H, for ramps up to
 * HF_RAMP_RATE_MAX pu/s; INFINITY if none passed or outside the table. HF_ARCH_GENERIC: returns the table's lowest D
 * (no rule; the generic model has no power filter). */
#define HF_RAMP_RATE_MAX 0.5f
float hf_guard_ramp_dmin(int arch, float scr_lo, float scr_hi, float p0, float H);

/* Both: fault certificate and, if ramp_pu_s > 0 (a setpoint ramp follows the switch), the ramp rule. A ramp faster
 * than HF_RAMP_RATE_MAX is rejected for droop and dVOC. */
hf_decision hf_guard_admit_arch_ramp(int arch, float scr_lo, float scr_hi, float p0, float H, float D, float t_req,
                                     float ramp_pu_s);

/* Certified power ceiling for an architecture (as hf_guard_derate). H > 0: only (H, D); H <= 0: any table cell, cheapest
 * H first, then cheapest D (raised to the ramp rule's D if ramp_pu_s > 0 and still inside the cell). */
hf_derate hf_guard_derate_arch(int arch, float scr_lo, float scr_hi, float p_req, float H, float D, float t_req,
                               float ramp_pu_s);

#endif
