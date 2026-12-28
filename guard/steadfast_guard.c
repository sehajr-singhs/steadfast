#include <math.h>
#include "steadfast_guard.h"
#include "steadfast_envelope_autogen.h"
#include "steadfast_cells_autogen.h"
#include "steadfast_cells3d_autogen.h"
#include "steadfast_joint_autogen.h"
#ifndef HF_GUARD_CORE_ONLY   /* the OpenIBR SIL build compiles only the core guard (it calls hf_guard_admit_snap) */
#include "steadfast_phys_autogen.h"
#include "steadfast_fleet_autogen.h"
#include "steadfast_arch_autogen.h"
#endif

/* Point table HF_CCT[s][h][d] is certified at grid points (verify/envelope.py).
 * Cell table HF_CCT_CELL[s][j][k] is proved for every (H, D) in [H_j, H_j+1] x [D_k, D_k+1] at grid SCR s (cells.py).
 * 3-D table HF3_CCT[x][j][k] is proved for every Xg = 1/SCR in [HF3_X_EDGE[x], HF3_X_EDGE[x+1]] and every (H, D) in
 * the cell (cells3d.py); HF3_CCT_P adds a P0 cell. Every proof holds on the closed cell, so at a point on a shared
 * edge the LARGEST bound of the cells that contain it is valid. Over an interval of SCR, every SCR in it lies in some
 * cell that overlaps the interval, so the MINIMUM over the overlapping cells is valid for the whole interval. */

#define HF_NC_H (HF_N_H - 1)
#define HF_NC_D (HF_N_D - 1)

static int on_grid(const float *g, int n, float x)
{
    int i;
    for (i = 0; i < n; i++) if (x == g[i]) return i;
    return -1;
}

/* indices j of cells [g[j], g[j+1]] that contain x (closed); returns how many (0, 1 or 2) */
static int cells_containing(const float *g, int n, float x, int out[2])
{
    int j, c = 0;
    for (j = 0; j < n - 1; j++)
        if (x >= g[j] && x <= g[j + 1]) { if (c < 2) out[c] = j; c++; }
    return c > 2 ? 2 : c;
}

/* best bound over the (H, D) cells listed, for one Xg cell of a [.][HF_NC_H][HF_NC_D] table */
static float hd_best(const float (*t)[HF_NC_D], const int *hj, int nh, const int *dk, int nd)
{
    int a, b; float best = 0.0f;
    for (a = 0; a < nh; a++)
        for (b = 0; b < nd; b++)
            if (t[hj[a]][dk[b]] > best) best = t[hj[a]][dk[b]];
    return best;
}

/* Proved bound over Xg in [xl, xh] for a table tab[nx][HF_NC_H][HF_NC_D] with edges e[nx + 1] (ascending).
 * Returns -1 if [xl, xh] is not inside the table. */
static float cover(const float (*tab)[HF_NC_H][HF_NC_D], const float *e, int nx, float xl, float xh,
                   const int *hj, int nh, const int *dk, int nd)
{
    int i, lo = 0, hi = nx - 1, mid; float v, out;
    if (!(xl >= e[0]) || !(xh <= e[nx]) || !(xl <= xh)) return -1.0f;
    while (lo < hi) {                                  /* first cell i with e[i + 1] >= xl */
        mid = (lo + hi) / 2;
        if (e[mid + 1] >= xl) hi = mid; else lo = mid + 1;
    }
    if (xl == xh) {                                    /* one SCR value: largest bound of the cells containing it */
        out = 0.0f;
        for (i = lo; i < nx && e[i] <= xl; i++)
            if (xl <= e[i + 1]) { v = hd_best(tab[i], hj, nh, dk, nd); if (v > out) out = v; }
        return out;
    }
    out = 1e30f;                                       /* interval: smallest bound of the cells overlapping it */
    for (i = lo; i < nx && e[i] < xh; i++)
        if (e[i + 1] > xl) { v = hd_best(tab[i], hj, nh, dk, nd); if (v < out) out = v; }
    return out;
}

hf_decision hf_guard_admit_snap(const hf_proposal *p, float t_req)
{
    hf_decision out = {0, 0.0f, 0};
    float scr = p->scr_est * (1.0f - p->scr_rel_err);   /* worst case grid strength inside the estimate's uncertainty */
    int si, hj[2], dk[2], nh, nd, a, b, ih, id;
    float best = 0.0f;
    if (scr < HF_SCR_GRID[0]) return out;                /* weaker than the weakest certified grid: reject */
    if (p->H < HF_H_GRID[0] || p->H > HF_H_GRID[HF_N_H - 1]) return out;
    if (p->D < HF_D_GRID[0] || p->D > HF_D_GRID[HF_N_D - 1]) return out;
    si = on_grid(HF_SCR_GRID, HF_N_SCR, scr);
    out.proved = (si >= 0);
    if (si < 0) {                                         /* snap down to the next grid SCR (not proved) */
        for (si = HF_N_SCR - 1; si > 0 && HF_SCR_GRID[si] > scr; si--) {}
    }
    nh = cells_containing(HF_H_GRID, HF_N_H, p->H, hj);
    nd = cells_containing(HF_D_GRID, HF_N_D, p->D, dk);
    for (a = 0; a < nh; a++)
        for (b = 0; b < nd; b++)
            if (HF_CCT_CELL[si][hj[a]][dk[b]] > best) best = HF_CCT_CELL[si][hj[a]][dk[b]];
    ih = on_grid(HF_H_GRID, HF_N_H, p->H); id = on_grid(HF_D_GRID, HF_N_D, p->D);
    if (ih >= 0 && id >= 0 && HF_CCT[si][ih][id] > best) best = HF_CCT[si][ih][id];
    out.cct_lb = best;
    out.admitted = (best >= t_req);
    return out;
}

static int scr_to_x(float scr_lo, float scr_hi, float *xl, float *xh)
{
    if (!(scr_lo > 0.0f) || !(scr_hi >= scr_lo)) return 0;
    *xl = 1.0f / scr_hi;                                  /* scr_hi = INFINITY gives 0 */
    *xh = 1.0f / scr_lo;
    return 1;
}

hf_decision hf_guard_admit_range(float scr_lo, float scr_hi, float H, float D, float t_req)
{
    hf_decision out = {0, 0.0f, 0};
    int hj[2], dk[2], nh, nd, si;
    float xl, xh, v;
    if (!scr_to_x(scr_lo, scr_hi, &xl, &xh)) return out;
    if (H < HF_H_GRID[0] || H > HF_H_GRID[HF_N_H - 1] || D < HF_D_GRID[0] || D > HF_D_GRID[HF_N_D - 1]) return out;
    nh = cells_containing(HF_H_GRID, HF_N_H, H, hj);
    nd = cells_containing(HF_D_GRID, HF_N_D, D, dk);
    v = cover(HF3_CCT, HF3_X_EDGE, HF3_N_X, xl, xh, hj, nh, dk, nd);
    if (v < 0.0f) return out;                             /* SCR interval leaves the table: not covered */
    if (scr_lo == scr_hi && (si = on_grid(HF_SCR_GRID, HF_N_SCR, scr_lo)) >= 0) {   /* grid SCR: 2-D proofs too */
        hf_proposal p; hf_decision d;
        p.scr_est = scr_lo; p.scr_rel_err = 0.0f; p.H = H; p.D = D;
        d = hf_guard_admit_snap(&p, t_req);
        if (d.cct_lb > v) v = d.cct_lb;
    }
    out.cct_lb = v; out.proved = 1; out.admitted = (v >= t_req);
    return out;
}

hf_decision hf_guard_admit(const hf_proposal *p, float t_req)
{
    if (p->scr_rel_err == 0.0f && on_grid(HF_SCR_GRID, HF_N_SCR, p->scr_est) >= 0)
        return hf_guard_admit_snap(p, t_req);             /* unchanged path: grid SCR, no uncertainty */
    return hf_guard_admit_range(p->scr_est * (1.0f - p->scr_rel_err), p->scr_est * (1.0f + p->scr_rel_err),
                                p->H, p->D, t_req);
}

hf_derate hf_guard_derate(float scr_lo, float scr_hi, float p_req, float H, float D, float t_req)
{
    hf_derate out = {0, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
    int hj[2], dk[2], nh = 0, nd = 0, pc, j, k;
    float xl, xh, v;
    if (!scr_to_x(scr_lo, scr_hi, &xl, &xh)) return out;
    if (!(p_req >= HF3_P_EDGE[0])) return out;
    if (H > 0.0f) {
        if (H < HF_H_GRID[0] || H > HF_H_GRID[HF_N_H - 1] || D < HF_D_GRID[0] || D > HF_D_GRID[HF_N_D - 1]) return out;
        nh = cells_containing(HF_H_GRID, HF_N_H, H, hj);
        nd = cells_containing(HF_D_GRID, HF_N_D, D, dk);
    }
    for (pc = HF3_N_P - 1; pc >= 0; pc--) {
        if (HF3_P_EDGE[pc] > p_req) continue;             /* this P0 cell lies above the request */
        if (H > 0.0f) {
            v = cover(HF3_CCT_P[pc], HF3_XP_EDGE, HF3_N_XP, xl, xh, hj, nh, dk, nd);
            if (v < 0.0f) return out;
            if (v >= t_req) { out.H = H; out.D = D; out.cct_lb = v; goto found; }
        } else {
            for (j = 0; j < HF_NC_H; j++)
                for (k = 0; k < HF_NC_D; k++) {
                    v = cover(HF3_CCT_P[pc], HF3_XP_EDGE, HF3_N_XP, xl, xh, &j, 1, &k, 1);
                    if (v < 0.0f) return out;
                    if (v >= t_req) { out.H = HF_H_GRID[j]; out.D = HF_D_GRID[k]; out.cct_lb = v; goto found; }
                }
        }
    }
    return out;
found:
    out.proved = 1;
    out.p_cell_lo = HF3_P_EDGE[pc];
    out.p_max = (p_req < HF3_P_EDGE[pc + 1]) ? p_req : HF3_P_EDGE[pc + 1];
    return out;
}

hf_decision hf_guard_admit_joint(float scr_lo, float scr_hi, float p0, float H, float D, float t_req,
                                 float theta_deg, float rocof_hz_s, float df_hz)
{
    hf_decision out = {0, 0.0f, 0};
    int hj[2], dk[2], pc[2], nh, nd, np_, l, a, any = 0;
    float xl, xh, v, best = 0.0f;
    if (!scr_to_x(scr_lo, scr_hi, &xl, &xh)) return out;
    if (H < HF_H_GRID[0] || H > HF_H_GRID[HF_N_H - 1] || D < HF_D_GRID[0] || D > HF_D_GRID[HF_N_D - 1]) return out;
    if (!(theta_deg >= 0.0f) || !(rocof_hz_s >= 0.0f) || !(df_hz >= 0.0f)) return out;
    nh = cells_containing(HF_H_GRID, HF_N_H, H, hj);
    nd = cells_containing(HF_D_GRID, HF_N_D, D, dk);
    np_ = cells_containing(HFJ_P_EDGE, HFJ_N_P + 1, p0, pc);
    if (np_ == 0) return out;                             /* pre-fault power outside the table */
    for (l = 0; l < HFJ_N_LEV; l++) {
        if (theta_deg > HFJ_THETA_DEG[l] || rocof_hz_s > HFJ_ROCOF[l] || df_hz > HFJ_DF[l]) continue;
        for (a = 0; a < np_; a++) {                        /* p0 on a shared edge: either cell's proof holds */
            v = cover(HFJ_CCT[l][pc[a]], HFJ_X_EDGE, HFJ_N_X, xl, xh, hj, nh, dk, nd);
            if (v < 0.0f) return out;                     /* SCR interval leaves the table */
            any = 1;
            if (v > best) best = v;
        }
    }
    if (!any) return out;                                 /* no stored disturbance class contains the request */
    out.proved = 1; out.cct_lb = best; out.admitted = (best >= t_req);
    return out;
}

#ifndef HF_GUARD_CORE_ONLY
/* ---- Physics extensions ---- */

hf_limit hf_guard_current_limit(float scr_lo, float scr_hi, float p0, float H, float D, float tj0, float t_req)
{
    hf_limit out = {0, 1.2f, 0.0f, 0.0f};
    int hj[2], dk[2], tc[2], pcs[2], nh, nd, nt, np_, i, a;
    float xl, xh, t, e, v, th, c;
    if (!scr_to_x(scr_lo, scr_hi, &xl, &xh)) return out;
    if (H < HF_H_GRID[0] || H > HF_H_GRID[HF_N_H - 1] || D < HF_D_GRID[0] || D > HF_D_GRID[HF_N_D - 1]) return out;
    if (!(p0 >= HFP_P_EDGE[0] && p0 <= HFP_P_EDGE[HFP_N_P])) return out;
    t = (tj0 > HFP_TJ_EDGE[0]) ? tj0 : HFP_TJ_EDGE[0];
    if (!(t <= HFP_TJ_EDGE[HFP_N_TJ])) return out;            /* hotter than the table (or NaN): nothing proved */
    nh = cells_containing(HF_H_GRID, HF_N_H, H, hj);
    nd = cells_containing(HF_D_GRID, HF_N_D, D, dk);
    nt = cells_containing(HFP_TJ_EDGE, HFP_N_TJ + 1, t, tc);
    np_ = cells_containing(HFP_P_EDGE, HFP_N_P + 1, p0, pcs);
    for (i = 0; i < HFP_N_I; i++) {
        e = -1.0f;                                              /* energy proof: best table that covers the request */
        if (p0 == 1.0f) e = cover(HFP_CCT_A[i], HF3_X_EDGE, HF3_N_X, xl, xh, hj, nh, dk, nd);
        for (a = 0; a < np_; a++) {
            v = cover(HFP_CCT_B[i][pcs[a]], HFP_XB_EDGE, HFP_N_XB, xl, xh, hj, nh, dk, nd);
            if (v > e) e = v;
        }
        if (e < 0.0f) return out;                               /* SCR interval leaves the tables */
        th = 0.0f;                                              /* thermal proof: best Tj0 cell containing t */
        for (a = 0; a < nt; a++) if (HFP_TTH[i][tc[a]] > th) th = HFP_TTH[i][tc[a]];
        c = (e < th) ? e : th;
        if (i == 0) { out.cct_fixed = c; out.cct_lb = c; }
        if (c >= t_req) { out.proved = 1; out.imax = HFP_IMAX[i]; out.cct_lb = c; }
    }
    return out;
}

hf_decision hf_guard_admit_fault(const hf_proposal *p, float t_req, int fault_type)
{
    hf_decision out = {0, 0.0f, 0}, b;
    int hj[2], dk[2], nh, nd, f;
    float xl, xh, v, best = 1e30f;
    if (fault_type == HF_FAULT_BAL) return hf_guard_admit(p, t_req);
    if (fault_type < HF_FAULT_SLG || fault_type > HF_FAULT_ANY) return out;
    if (!scr_to_x(p->scr_est * (1.0f - p->scr_rel_err), p->scr_est * (1.0f + p->scr_rel_err), &xl, &xh)) return out;
    if (p->H < HF_H_GRID[0] || p->H > HF_H_GRID[HF_N_H - 1] || p->D < HF_D_GRID[0] || p->D > HF_D_GRID[HF_N_D - 1]) return out;
    nh = cells_containing(HF_H_GRID, HF_N_H, p->H, hj);
    nd = cells_containing(HF_D_GRID, HF_N_D, p->D, dk);
    for (f = 0; f < HFU_N_F; f++) {
        if (fault_type != HF_FAULT_ANY && f != fault_type - 1) continue;
        v = cover(HFU_CCT[f], HF3_X_EDGE, HF3_N_X, xl, xh, hj, nh, dk, nd);
        if (v < 0.0f) return out;
        if (v < best) best = v;
    }
    if (fault_type == HF_FAULT_ANY) {
        b = hf_guard_admit(p, t_req);
        if (!b.proved) return out;
        if (b.cct_lb < best) best = b.cct_lb;
    }
    out.cct_lb = best; out.proved = 1; out.admitted = (best >= t_req);
    return out;
}

/* Fleet rule. Planning SCR for the table path = the worst case scr_est (1 - scr_rel_err), snapped DOWN to the grid
 * (as in the screen). A proposal on a shared cell edge must be allowed by every cell that contains it. */
hf_fleet_decision hf_guard_admit_fleet(const hf_proposal *p, float t_req, const hf_fleet_cfg *cfg)
{
    hf_fleet_decision out;
    int si, hj[2], dk[2], nh, nd, a, b, ok;
    float scr;
    out.local = hf_guard_admit(p, t_req);
    out.admitted = 0; out.rule = HF_FLEET_REJECT_LOCAL;
    if (!out.local.admitted) return out;
    if (cfg != 0 && cfg->foldback) {
        if (HF_FLEET_HAS_KP && cfg->kp >= HF_FLEET_KP_LO && cfg->kp <= HF_FLEET_KP_HI) {
            out.admitted = 1; out.rule = HF_FLEET_OK_FOLDBACK;
        } else {
            out.rule = HF_FLEET_REJECT_KP;
        }
        return out;
    }
    out.rule = HF_FLEET_REJECT_TABLE;
    scr = p->scr_est * (1.0f - p->scr_rel_err);
    if (!(scr >= HF_SCR_GRID[0])) return out;
    for (si = HF_N_SCR - 1; si > 0 && HF_SCR_GRID[si] > scr; si--) {}
    nh = cells_containing(HF_H_GRID, HF_N_H, p->H, hj);
    nd = cells_containing(HF_D_GRID, HF_N_D, p->D, dk);
    if (nh == 0 || nd == 0) return out;
    ok = 1;
    for (a = 0; a < nh; a++)
        for (b = 0; b < nd; b++)
            if (!HF_FLEET_CELL_OK[si][hj[a]][dk[b]]) ok = 0;
    if (ok) { out.admitted = 1; out.rule = HF_FLEET_OK_TABLE; }
    return out;
}

/* ---------------------------------------------------------------- per-architecture tables (EMT4)
 * HFA_CCT[a][p][x][j][k]: proved for every Xg in [HFA_X_EDGE[x], HFA_X_EDGE[x+1]], P0 in [HFA_P_EDGE[p], HFA_P_EDGE[p+1]],
 * (H, D) in cell (j, k), architecture a (0 = droop, 1 = dVOC), min over the sag depths. Cells are closed: a P0 on a
 * shared edge may use the larger of the two cells, an Xg interval takes the minimum over the overlapping cells.
 * HFA_DMIN[a][x][p][j]: ramp screen, smallest passing D (1e30 = none), Xg edges HFA_RX_EDGE. */
static int arch_index(int arch) { return arch == HF_ARCH_DROOP_PI ? 0 : (arch == HF_ARCH_DVOC_VI ? 1 : -1); }

static float arch_cover(int a, int pc, float xl, float xh, const int *hj, int nh, const int *dk, int nd)
{
    return cover(HFA_CCT[a][pc], HFA_X_EDGE, HFA_N_X, xl, xh, hj, nh, dk, nd);
}

/* generic: proved value at p0 from the P0 table (largest over the P0 cells containing p0); -1 outside */
static float generic_p(float xl, float xh, float p0, const int *hj, int nh, const int *dk, int nd)
{
    int pc; float v, best = -1.0f;
    for (pc = 0; pc < HF3_N_P; pc++)
        if (p0 >= HF3_P_EDGE[pc] && p0 <= HF3_P_EDGE[pc + 1]) {
            v = cover(HF3_CCT_P[pc], HF3_XP_EDGE, HF3_N_XP, xl, xh, hj, nh, dk, nd);
            if (v > best) best = v;
        }
    return best;
}

hf_decision hf_guard_admit_arch(int arch, float scr_lo, float scr_hi, float p0, float H, float D, float t_req)
{
    hf_decision out = {0, 0.0f, 0};
    int a = arch_index(arch), hj[2], dk[2], nh, nd, pc;
    float xl, xh, v, best = -1.0f;
    if (arch == HF_ARCH_GENERIC && p0 >= 1.0f) return hf_guard_admit_range(scr_lo, scr_hi, H, D, t_req);
    if (a < 0 && arch != HF_ARCH_GENERIC) return out;
    if (!scr_to_x(scr_lo, scr_hi, &xl, &xh)) return out;
    if (H < HF_H_GRID[0] || H > HF_H_GRID[HF_N_H - 1] || D < HF_D_GRID[0] || D > HF_D_GRID[HF_N_D - 1]) return out;
    nh = cells_containing(HF_H_GRID, HF_N_H, H, hj);
    nd = cells_containing(HF_D_GRID, HF_N_D, D, dk);
    if (a < 0) best = generic_p(xl, xh, p0, hj, nh, dk, nd);
    else
        for (pc = 0; pc < HFA_N_P; pc++)
            if (p0 >= HFA_P_EDGE[pc] && p0 <= HFA_P_EDGE[pc + 1]) {
                v = arch_cover(a, pc, xl, xh, hj, nh, dk, nd);
                if (v < 0.0f) return out;
                if (v > best) best = v;
            }
    if (best < 0.0f) return out;
    out.cct_lb = best; out.proved = 1; out.admitted = (best >= t_req);
    return out;
}

float hf_guard_ramp_dmin(int arch, float scr_lo, float scr_hi, float p0, float H)
{
    int a = arch_index(arch), x, p, j, any;
    float xl, xh, worst = 0.0f, cellbest, v;
    if (arch == HF_ARCH_GENERIC) return HF_D_GRID[0];
    if (a < 0 || !scr_to_x(scr_lo, scr_hi, &xl, &xh)) return INFINITY;
    if (H < HF_H_GRID[0] || H > HF_H_GRID[HF_N_H - 1]) return INFINITY;
    if (!(xl >= HFA_RX_EDGE[0]) || !(xh <= HFA_RX_EDGE[HFA_RN_X])) return INFINITY;
    any = 0;
    for (x = 0; x < HFA_RN_X; x++) {
        int touches = (xl == xh) ? (xl >= HFA_RX_EDGE[x] && xl <= HFA_RX_EDGE[x + 1])
                                 : (HFA_RX_EDGE[x] < xh && HFA_RX_EDGE[x + 1] > xl);
        if (!touches) continue;
        /* a point on a shared edge belongs to every cell that contains it, so the smallest value over those is valid;
         * over an interval every Xg cell it overlaps must pass, so the largest */
        cellbest = INFINITY;
        for (p = 0; p < HFA_N_P; p++) {
            if (!(p0 >= HFA_P_EDGE[p] && p0 <= HFA_P_EDGE[p + 1])) continue;
            for (j = 0; j < HF_NC_H; j++) {
                if (!(H >= HF_H_GRID[j] && H <= HF_H_GRID[j + 1])) continue;
                v = HFA_DMIN[a][x][p][j];
                if (v < cellbest) cellbest = v;
            }
        }
        if (xl == xh) { if (!any || cellbest < worst) worst = cellbest; }
        else if (cellbest > worst) worst = cellbest;
        any = 1;
    }
    if (!any || worst >= 1e29f) return INFINITY;
    return worst;
}

hf_decision hf_guard_admit_arch_ramp(int arch, float scr_lo, float scr_hi, float p0, float H, float D, float t_req,
                                     float ramp_pu_s)
{
    hf_decision d = hf_guard_admit_arch(arch, scr_lo, scr_hi, p0, H, D, t_req);
    if (ramp_pu_s > 0.0f && arch != HF_ARCH_GENERIC) {
        if (ramp_pu_s > HF_RAMP_RATE_MAX || !(D >= hf_guard_ramp_dmin(arch, scr_lo, scr_hi, p0, H))) d.admitted = 0;
    }
    return d;
}

hf_derate hf_guard_derate_arch(int arch, float scr_lo, float scr_hi, float p_req, float H, float D, float t_req,
                               float ramp_pu_s)
{
    hf_derate out = {0, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
    int a = arch_index(arch), pc, j, k, hj[1], dk[1], npc;
    const float *pe;
    float xl, xh, v, plo, phi, dm, Dk;
    if (arch == HF_ARCH_GENERIC) return hf_guard_derate(scr_lo, scr_hi, p_req, H, D, t_req);
    if (a < 0 || !scr_to_x(scr_lo, scr_hi, &xl, &xh)) return out;
    pe = HFA_P_EDGE; npc = HFA_N_P;
    if (!(p_req >= pe[0])) return out;
    for (pc = npc - 1; pc >= 0; pc--) {
        if (pe[pc] > p_req) continue;
        plo = pe[pc]; phi = (p_req < pe[pc + 1]) ? p_req : pe[pc + 1];
        if (H > 0.0f) {
            int hh[2], dd[2], nh, nd;
            if (H < HF_H_GRID[0] || H > HF_H_GRID[HF_N_H - 1] || D < HF_D_GRID[0] || D > HF_D_GRID[HF_N_D - 1]) return out;
            nh = cells_containing(HF_H_GRID, HF_N_H, H, hh);
            nd = cells_containing(HF_D_GRID, HF_N_D, D, dd);
            v = arch_cover(a, pc, xl, xh, hh, nh, dd, nd);
            if (v < 0.0f) return out;
            if (ramp_pu_s > 0.0f && (ramp_pu_s > HF_RAMP_RATE_MAX || !(D >= hf_guard_ramp_dmin(arch, scr_lo, scr_hi, phi, H))))
                continue;
            if (v >= t_req) { out.H = H; out.D = D; out.cct_lb = v; goto found; }
        } else {
            for (j = 0; j < HF_NC_H; j++)
                for (k = 0; k < HF_NC_D; k++) {
                    hj[0] = j; dk[0] = k;
                    v = arch_cover(a, pc, xl, xh, hj, 1, dk, 1);
                    if (v < 0.0f) return out;
                    if (!(v >= t_req)) continue;
                    Dk = HF_D_GRID[k];
                    if (ramp_pu_s > 0.0f) {
                        if (ramp_pu_s > HF_RAMP_RATE_MAX) return out;
                        dm = hf_guard_ramp_dmin(arch, scr_lo, scr_hi, phi, HF_H_GRID[j]);
                        if (dm > Dk) Dk = dm;
                        if (!(Dk <= HF_D_GRID[k + 1])) continue;
                        /* the ramp value is for target power phi; the cell value holds for every P0 in [plo, phi] */
                    }
                    out.H = HF_H_GRID[j]; out.D = Dk; out.cct_lb = v; goto found;
                }
        }
    }
    return out;
found:
    out.proved = 1; out.p_cell_lo = plo; out.p_max = phi;
    return out;
}
#endif /* HF_GUARD_CORE_ONLY */
