/* Unit checks and timing for steadfast_guard on the build machine (not an embedded WCET claim). */
#include <stdio.h>
#include <math.h>
#include <time.h>
#include "steadfast_guard.h"
#include "steadfast_envelope_autogen.h"
#include "steadfast_cells_autogen.h"
#include "steadfast_cells3d_autogen.h"
#include "steadfast_joint_autogen.h"
#include "steadfast_phys_autogen.h"
#include "steadfast_fleet_autogen.h"

#define HF_NC_H (HF_N_H - 1)
#define HF_NC_D (HF_N_D - 1)
static int fails = 0, checks = 0;
#define CHECK(c, msg) do { checks++; if (!(c)) { printf("FAIL: %s\n", msg); fails++; } } while (0)

static double ns_per(clock_t t0, long n) { return (double)(clock() - t0) / CLOCKS_PER_SEC * 1e9 / (double)n; }

int main(void)
{
    hf_proposal p; hf_decision d, d2; hf_derate r, r2; int i, j, k, x; volatile float sink = 0; clock_t t0;
    double ns_admit, ns_point, ns_range, ns_derate, ns_derate_any, ns_joint, ns_limit, ns_fault, ns_fault_any, ns_fleet; long N = 10000000L, ND = 1000000L;
    /* 1. on-grid proposals are at least the point certificate and marked proved (unchanged path) */
    for (i = 0; i < HF_N_SCR; i++) for (j = 0; j < HF_N_H; j++) for (k = 0; k < HF_N_D; k++) {
        p.scr_est = HF_SCR_GRID[i]; p.scr_rel_err = 0.0f; p.H = HF_H_GRID[j]; p.D = HF_D_GRID[k];
        d = hf_guard_admit(&p, 0.0f);
        CHECK(d.cct_lb >= HF_CCT[i][j][k] && d.proved, "on-grid value is at least the point certificate, and proved");
        d2 = hf_guard_admit_snap(&p, 0.0f);
        CHECK(d2.cct_lb == d.cct_lb, "on-grid, zero error: same as the legacy guard");
    }
    /* 2. an (H, D) strictly inside a cell at a grid SCR uses that cell's proved value and is marked proved */
    p.scr_est = 3.0f; p.scr_rel_err = 0.0f; p.H = 1.5f; p.D = 15.0f;
    d = hf_guard_admit(&p, 0.0f);
    CHECK(d.cct_lb == HF_CCT_CELL[2][1][1] && d.proved, "interior point uses its proved cell");
    /* 2b. SCR between grid values: now proved by the 3-D cell that contains Xg = 1/SCR */
    p.scr_est = 2.5f; d = hf_guard_admit(&p, 0.0f);
    {
        float xg = 1.0f / 2.5f, want = 0.0f;
        for (x = 0; x < HF3_N_X; x++) if (xg >= HF3_X_EDGE[x] && xg <= HF3_X_EDGE[x + 1] && HF3_CCT[x][1][1] > want) want = HF3_CCT[x][1][1];
        CHECK(d.proved && d.cct_lb == want, "off-grid SCR uses its proved 3-D cell, proved = 1");
    }
    d2 = hf_guard_admit_snap(&p, 0.0f);
    CHECK(!d2.proved, "legacy guard still snaps down off grid, proved = 0");
    /* 2c. an SCR interval is never better than any single SCR inside it */
    for (i = 0; i <= 100; i++) {
        float s = 2.2f + 0.006f * (float)i;
        d = hf_guard_admit_range(2.2f, 2.8f, 1.5f, 15.0f, 0.0f);
        d2 = hf_guard_admit_range(s, s, 1.5f, 15.0f, 0.0f);
        CHECK(d.proved && d.cct_lb <= d2.cct_lb, "interval bound <= bound at every SCR inside");
    }
    /* 2d. widening the interval can only lower the bound */
    d = hf_guard_admit_range(2.4f, 2.6f, 1.5f, 15.0f, 0.0f); d2 = hf_guard_admit_range(2.0f, 3.5f, 1.5f, 15.0f, 0.0f);
    CHECK(d2.cct_lb <= d.cct_lb, "wider SCR interval is more conservative");
    /* 2e. strong grids up to SCR = infinity are covered; below the weakest table SCR is rejected */
    d = hf_guard_admit_range(12.0f, INFINITY, 2.0f, 20.0f, 0.0f); CHECK(d.proved && d.cct_lb > 0.0f, "SCR up to infinity covered");
    d = hf_guard_admit_range(1.4f, 2.0f, 2.0f, 20.0f, 0.0f); CHECK(!d.proved && !d.admitted, "SCR interval below the table rejected");
    d = hf_guard_admit_range(3.0f, 2.0f, 2.0f, 20.0f, 0.0f); CHECK(!d.proved && !d.admitted, "empty SCR interval rejected");
    /* 3. outside the table is rejected */
    p.scr_est = 1.0f; p.H = 1.5f; d = hf_guard_admit(&p, 0.0f); CHECK(!d.admitted, "weak grid below table rejected");
    p.scr_est = 3.0f; p.H = 0.2f; d = hf_guard_admit(&p, 0.0f); CHECK(!d.admitted, "H below table rejected");
    p.H = 20.0f; d = hf_guard_admit(&p, 0.0f); CHECK(!d.admitted, "H above table rejected");
    /* 4. SCR uncertainty can only make the decision more conservative */
    p.scr_est = 5.0f; p.H = 2.0f; p.D = 20.0f; p.scr_rel_err = 0.0f; d = hf_guard_admit(&p, 0.0f);
    p.scr_rel_err = 0.3f; d2 = hf_guard_admit(&p, 0.0f); CHECK(d2.cct_lb <= d.cct_lb && d2.proved, "uncertainty is conservative");
    /* 5. derating: tiny requirement keeps the requested power; the result is backed by a table entry */
    r = hf_guard_derate(1.5f, 2.0f, 1.0f, 0.0f, 0.0f, 0.001f);
    CHECK(r.proved && r.p_max == 1.0f, "tiny t_req: no derating");
    for (i = 1; i <= 40; i++) {
        float t = 0.005f * (float)i;
        r = hf_guard_derate(1.5f, 2.0f, 1.0f, 0.0f, 0.0f, t);
        r2 = hf_guard_derate(1.5f, 2.0f, 1.0f, 0.0f, 0.0f, t + 0.005f);
        CHECK(!r2.proved || (r.proved && r2.p_max <= r.p_max), "larger t_req never raises the ceiling");
        if (r.proved) {
            CHECK(r.cct_lb >= t && r.p_max <= 1.0f && r.p_cell_lo < r.p_max, "derated result covers t_req");
        }
        r2 = hf_guard_derate(1.5f, 2.0f, 1.0f, 2.0f, 20.0f, t);
        CHECK(!r2.proved || (r2.H == 2.0f && r2.D == 20.0f && r2.cct_lb >= t), "derating with a fixed (H, D)");
    }
    r = hf_guard_derate(1.4f, 2.0f, 1.0f, 0.0f, 0.0f, 0.001f); CHECK(!r.proved, "derate: SCR below table rejected");
    r = hf_guard_derate(1.5f, 2.0f, 0.1f, 0.0f, 0.0f, 0.001f); CHECK(!r.proved, "derate: power below the P0 table rejected");

    /* 6. joint certificate (sag + phase jump + frequency ramp) */
    {
        int l, pp, xx, jj, kk, l0 = -1; float xm, pm, sm;
        for (l = 0; l < HFJ_N_LEV; l++) if (HFJ_THETA_DEG[l] == 0.0f && HFJ_ROCOF[l] == 0.0f && HFJ_DF[l] == 0.0f) l0 = l;
        CHECK(l0 >= 0, "joint: a sag-only level exists");
        /* an interior point returns exactly the best table entry of the levels that contain the request */
        for (pp = 0; pp < HFJ_N_P; pp++) for (xx = 1; xx < HFJ_N_X; xx++) for (jj = 0; jj < HF_NC_H; jj++) for (kk = 0; kk < HF_NC_D; kk++) {
            float want = 0.0f;
            xm = 0.5f * (HFJ_X_EDGE[xx] + HFJ_X_EDGE[xx + 1]); sm = 1.0f / xm;
            pm = 0.5f * (HFJ_P_EDGE[pp] + HFJ_P_EDGE[pp + 1]);
            for (l = 0; l < HFJ_N_LEV; l++) if (HFJ_THETA_DEG[l] >= 0.0f && HFJ_ROCOF[l] >= 0.0f && HFJ_DF[l] >= 0.0f && HFJ_CCT[l][pp][xx][jj][kk] > want) want = HFJ_CCT[l][pp][xx][jj][kk];
            d = hf_guard_admit_joint(sm, sm, pm, 0.5f * (HF_H_GRID[jj] + HF_H_GRID[jj + 1]), 0.5f * (HF_D_GRID[kk] + HF_D_GRID[kk + 1]), 0.0f, 0.0f, 0.0f, 0.0f);
            CHECK(d.proved && d.cct_lb == want, "joint: zero disturbance takes the best level at an interior point");
            for (l = 0; l < HFJ_N_LEV; l++) {
                d2 = hf_guard_admit_joint(sm, sm, pm, 0.5f * (HF_H_GRID[jj] + HF_H_GRID[jj + 1]), 0.5f * (HF_D_GRID[kk] + HF_D_GRID[kk + 1]),
                                          0.0f, HFJ_THETA_DEG[l], HFJ_ROCOF[l], HFJ_DF[l]);
                CHECK(d2.proved && d2.cct_lb >= HFJ_CCT[l][pp][xx][jj][kk] && d2.cct_lb <= d.cct_lb,
                      "joint: a stored level's request is covered by at least that level, never above zero disturbance");
            }
        }
        /* a larger disturbance never raises the bound; admitted only if the bound covers t_req */
        for (i = 0; i <= 50; i++) {
            float th = 0.5f * (float)i;
            d = hf_guard_admit_joint(2.5f, 3.5f, 0.55f, 1.5f, 15.0f, 0.01f, th, 0.0f, 0.0f);
            d2 = hf_guard_admit_joint(2.5f, 3.5f, 0.55f, 1.5f, 15.0f, 0.01f, th + 0.5f, 0.0f, 0.0f);
            CHECK(!d2.proved || (d.proved && d2.cct_lb <= d.cct_lb), "joint: larger phase jump never raises the bound");
            CHECK(!d.admitted || d.cct_lb >= 0.01f, "joint: admitted implies the bound covers t_req");
            d2 = hf_guard_admit_joint(2.5f, 3.5f, 0.55f, 1.5f, 15.0f, 0.01f, 0.0f, 0.1f * (float)i, 0.004f * (float)i);
            d = hf_guard_admit_joint(2.5f, 3.5f, 0.55f, 1.5f, 15.0f, 0.01f, 0.0f, 0.0f, 0.0f);
            CHECK(!d2.proved || d2.cct_lb <= d.cct_lb, "joint: a frequency ramp never raises the bound");
        }
        /* an SCR interval is never better than a single SCR inside it */
        d = hf_guard_admit_joint(2.2f, 2.8f, 0.55f, 1.5f, 15.0f, 0.0f, 10.0f, 0.0f, 0.0f);
        for (i = 0; i <= 20; i++) {
            float s = 2.2f + 0.03f * (float)i;
            d2 = hf_guard_admit_joint(s, s, 0.55f, 1.5f, 15.0f, 0.0f, 10.0f, 0.0f, 0.0f);
            CHECK(d.proved && d2.proved && d.cct_lb <= d2.cct_lb, "joint: SCR interval bound <= bound at every SCR inside");
        }
        /* rejections */
        d = hf_guard_admit_joint(2.5f, 3.5f, 0.55f, 1.5f, 15.0f, 0.0f, 90.0f, 0.0f, 0.0f); CHECK(!d.proved && !d.admitted, "joint: jump beyond every level rejected");
        d = hf_guard_admit_joint(2.5f, 3.5f, 0.55f, 1.5f, 15.0f, 0.0f, 0.0f, 10.0f, 0.1f); CHECK(!d.proved && !d.admitted, "joint: ROCOF beyond every level rejected");
        d = hf_guard_admit_joint(2.5f, 3.5f, 0.55f, 1.5f, 15.0f, 0.0f, 0.0f, 1.0f, 5.0f); CHECK(!d.proved && !d.admitted, "joint: frequency offset beyond every level rejected");
        d = hf_guard_admit_joint(2.5f, 3.5f, 0.2f, 1.5f, 15.0f, 0.0f, 0.0f, 0.0f, 0.0f); CHECK(!d.proved && !d.admitted, "joint: p0 below the table rejected");
        d = hf_guard_admit_joint(2.5f, 3.5f, 1.2f, 1.5f, 15.0f, 0.0f, 0.0f, 0.0f, 0.0f); CHECK(!d.proved && !d.admitted, "joint: p0 above the table rejected");
        d = hf_guard_admit_joint(1.4f, 3.5f, 0.55f, 1.5f, 15.0f, 0.0f, 0.0f, 0.0f, 0.0f); CHECK(!d.proved && !d.admitted, "joint: SCR below the table rejected");
        d = hf_guard_admit_joint(2.5f, 3.5f, 0.55f, 0.2f, 15.0f, 0.0f, 0.0f, 0.0f, 0.0f); CHECK(!d.proved && !d.admitted, "joint: H outside rejected");
        d = hf_guard_admit_joint(2.5f, 3.5f, 0.55f, 1.5f, 15.0f, 0.0f, -1.0f, 0.0f, 0.0f); CHECK(!d.proved && !d.admitted, "joint: negative jump rejected");
    }
    /* 6. thermal-aware current limit */
    {
        hf_limit L, L2; int ok_grid, ti;
        for (i = 0; i < 400; i++) {
            float s = 1.5f + 0.02f * (float)i, tj = 60.0f + 0.15f * (float)i, tr = 0.01f + 0.0005f * (float)i;
            L = hf_guard_current_limit(s, s * 1.1f, 1.0f, 2.5f, 15.0f, tj, tr);
            ok_grid = 0; for (ti = 0; ti < HFP_N_I; ti++) if (L.imax == HFP_IMAX[ti]) ok_grid = 1;
            CHECK(ok_grid, "limit is a grid value");
            CHECK(!L.proved || (L.cct_lb >= tr && L.imax >= 1.2f), "proved limit covers t_req");
            CHECK(!(L.cct_fixed >= tr) || L.proved, "if the static cap is proved, a limit is proved");
            L2 = hf_guard_current_limit(s, s * 1.1f, 1.0f, 2.5f, 15.0f, tj + 5.0f, tr);
            CHECK(!L2.proved || (L.proved && L2.imax <= L.imax), "hotter start never raises the limit");
            L2 = hf_guard_current_limit(s, s * 1.1f, 1.0f, 2.5f, 15.0f, tj, tr + 0.01f);
            CHECK(!L2.proved || (L.proved && L2.imax <= L.imax), "longer t_req never raises the limit");
            L2 = hf_guard_current_limit(s, s * 1.1f, 0.85f, 2.5f, 15.0f, tj, tr);
            CHECK(!L2.proved || L2.cct_lb >= tr, "P0 table path covers t_req");
        }
        /* value check against the tables: one SCR value strictly inside an x cell, interior (H, D), Tj0 inside a cell */
        for (x = 0; x < HF3_N_X; x += 7) {
            float xg = 0.5f * (HF3_X_EDGE[x] + HF3_X_EDGE[x + 1]), want0, wantb = 0.0f, e, tt;
            for (k = 0; k < HFP_N_I; k++) {
                e = HFP_CCT_A[k][x][1][1]; tt = HFP_TTH[k][3]; e = e < tt ? e : tt;
                if (k == 0) want0 = e;
                if (e >= 0.02f) wantb = HFP_IMAX[k];
            }
            L = hf_guard_current_limit(1.0f / xg, 1.0f / xg, 1.0f, 1.5f, 15.0f, 82.5f, 0.02f);
            /* the P0 table can only add proofs, so the guard's limit is at least the rated-table one */
            CHECK(L.cct_fixed >= want0 && (wantb == 0.0f || (L.proved && L.imax >= wantb)), "limit matches the tables");
        }
        L = hf_guard_current_limit(3.0f, 3.0f, 1.0f, 2.0f, 20.0f, 40.0f, 0.02f);
        L2 = hf_guard_current_limit(3.0f, 3.0f, 1.0f, 2.0f, 20.0f, 65.0f, 0.02f);
        CHECK(L.imax == L2.imax && L.cct_lb == L2.cct_lb, "Tj0 below the heat sink is treated as 65 C");
        L = hf_guard_current_limit(3.0f, 3.0f, 1.0f, 2.0f, 20.0f, 151.0f, 0.0f); CHECK(!L.proved, "Tj0 above table rejected");
        L = hf_guard_current_limit(3.0f, 3.0f, 1.0f, 2.0f, 20.0f, 130.0f, 0.001f); CHECK(!L.proved, "Tj0 not reachable under the 1.2 pu history: rejected");
        L = hf_guard_current_limit(3.0f, 3.0f, 0.1f, 2.0f, 20.0f, 80.0f, 0.0f); CHECK(!L.proved, "P0 below table rejected");
        L = hf_guard_current_limit(1.4f, 3.0f, 1.0f, 2.0f, 20.0f, 80.0f, 0.0f); CHECK(!L.proved, "SCR below table rejected");
        L = hf_guard_current_limit(3.0f, 3.0f, 1.0f, 0.2f, 20.0f, 80.0f, 0.0f); CHECK(!L.proved, "H below table rejected");
    }
    /* 7. unbalanced faults */
    for (i = 0; i < 300; i++) {
        hf_decision a, b, c; int ft;
        p.scr_est = 1.6f + 0.05f * (float)i; p.scr_rel_err = (i % 3) * 0.1f; p.H = 0.5f + 0.025f * (float)i; p.D = 5.0f + 0.1f * (float)i;
        a = hf_guard_admit(&p, 0.03f); b = hf_guard_admit_fault(&p, 0.03f, HF_FAULT_BAL);
        CHECK(a.admitted == b.admitted && a.cct_lb == b.cct_lb && a.proved == b.proved, "balanced class = hf_guard_admit");
        c = hf_guard_admit_fault(&p, 0.03f, HF_FAULT_ANY);
        for (ft = HF_FAULT_BAL; ft <= HF_FAULT_LLG; ft++) {
            b = hf_guard_admit_fault(&p, 0.03f, ft);
            CHECK(!c.proved || (b.proved && c.cct_lb <= b.cct_lb), "ANY is the minimum over classes");
            CHECK(!b.proved || b.admitted == (b.cct_lb >= 0.03f), "admitted iff proved time covers t_req");
        }
    }
    for (x = 0; x < HF3_N_X; x += 5) {
        float xg = 0.5f * (HF3_X_EDGE[x] + HF3_X_EDGE[x + 1]); int ft;
        p.scr_est = 1.0f / xg; p.scr_rel_err = 0.0f; p.H = 3.0f; p.D = 30.0f;
        for (ft = 1; ft <= 3; ft++) {
            d = hf_guard_admit_fault(&p, 0.0f, ft);
            CHECK(d.proved && d.cct_lb == HFU_CCT[ft - 1][x][2][2], "fault class uses its proved 3-D cell");
        }
        d = hf_guard_admit_fault(&p, 0.0f, HF_FAULT_LL);
        p.scr_rel_err = 0.2f; d2 = hf_guard_admit_fault(&p, 0.0f, HF_FAULT_LL);
        CHECK(d2.cct_lb <= d.cct_lb + 1e-9f || !d2.proved, "SCR error is conservative for unbalanced classes");
    }
    p.scr_est = 3.0f; p.scr_rel_err = 0.0f; p.H = 2.0f; p.D = 20.0f;
    d = hf_guard_admit_fault(&p, 0.0f, 7); CHECK(!d.proved && !d.admitted, "unknown fault class rejected");
    d = hf_guard_admit_fault(&p, 0.0f, -1); CHECK(!d.proved && !d.admitted, "negative fault class rejected");
    p.scr_est = 1.2f; d = hf_guard_admit_fault(&p, 0.0f, HF_FAULT_SLG); CHECK(!d.proved, "unbalanced: SCR below table rejected");
    /* 6. fleet rule */
    {
        hf_fleet_cfg fb = {1, 0.5f}, nofb = {0, 0.0f}, badkp = {1, 100.0f};
        hf_fleet_decision f;
        int s_, j_, k_, n_tab = 0;
        for (i = 0; i < HF_N_SCR; i++) for (j = 0; j < HF_N_H - 1; j++) for (k = 0; k < HF_N_D - 1; k++) {
            float ts[3] = {0.0f, 0.02f, 0.05f}; int q;
            p.scr_est = HF_SCR_GRID[i]; p.scr_rel_err = 0.0f;
            p.H = 0.5f * (HF_H_GRID[j] + HF_H_GRID[j + 1]); p.D = 0.5f * (HF_D_GRID[k] + HF_D_GRID[k + 1]);
            for (q = 0; q < 3; q++) {
                d = hf_guard_admit(&p, ts[q]);
                f = hf_guard_admit_fleet(&p, ts[q], &fb);
                CHECK(f.local.admitted == d.admitted && f.local.cct_lb == d.cct_lb, "fleet guard keeps the local decision");
                CHECK(!f.admitted || d.admitted, "fleet rule never admits what the local guard rejects");
                CHECK(f.admitted == (d.admitted && HF_FLEET_HAS_KP && 0.5f >= HF_FLEET_KP_LO && 0.5f <= HF_FLEET_KP_HI),
                      "foldback path: admitted iff local admits and kp is in the screened range");
                f = hf_guard_admit_fleet(&p, ts[q], &badkp);
                CHECK(!f.admitted && (f.rule == HF_FLEET_REJECT_KP || f.rule == HF_FLEET_REJECT_LOCAL), "kp outside the screened range rejected");
                f = hf_guard_admit_fleet(&p, ts[q], &nofb);
                CHECK(f.admitted == (d.admitted && HF_FLEET_CELL_OK[i][j][k]), "no foldback: admitted iff local admits and the cell is in the table");
                if (f.admitted) n_tab++;
                f = hf_guard_admit_fleet(&p, ts[q], 0);
                CHECK(f.admitted == (d.admitted && HF_FLEET_CELL_OK[i][j][k]), "null cfg behaves as no foldback");
            }
        }
        CHECK(n_tab > 0, "table path admits something");
        /* weak-tie screen settings that failed as a fleet without foldback: (H, D) = (1.5, 7.5) at SCR 3 and (3, 7.5) at SCR 2 */
        p.scr_est = 3.0f; p.scr_rel_err = 0.0f; p.H = 1.5f; p.D = 7.5f;
        f = hf_guard_admit_fleet(&p, 0.02f, &nofb); CHECK(hf_guard_admit(&p, 0.02f).admitted && !f.admitted, "known fleet-failing setting rejected without foldback");
        f = hf_guard_admit_fleet(&p, 0.02f, &fb); CHECK(f.admitted == (HF_FLEET_HAS_KP && 0.5f >= HF_FLEET_KP_LO && 0.5f <= HF_FLEET_KP_HI), "same setting admitted with foldback");
        p.scr_est = 2.0f; p.H = 3.0f; p.D = 7.5f;
        f = hf_guard_admit_fleet(&p, 0.02f, &nofb); CHECK(hf_guard_admit(&p, 0.02f).admitted && !f.admitted, "SCR 2, (3, 7.5) rejected without foldback");
        /* SCR between grid points uses the snapped-down table row; uncertainty uses the worst case */
        p.scr_est = 2.9f; p.H = 6.0f; p.D = 15.0f;
        f = hf_guard_admit_fleet(&p, 0.0f, &nofb);
        CHECK(f.admitted == (hf_guard_admit(&p, 0.0f).admitted && HF_FLEET_CELL_OK[1][3][1]), "off-grid SCR snaps down");
        /* a point on a shared cell edge needs every containing cell allowed */
        p.scr_est = 3.0f; p.H = 4.0f; p.D = 7.5f;
        f = hf_guard_admit_fleet(&p, 0.0f, &nofb);
        CHECK(f.admitted == (hf_guard_admit(&p, 0.0f).admitted && HF_FLEET_CELL_OK[2][2][0] && HF_FLEET_CELL_OK[2][3][0]), "edge needs both cells");
        (void)s_; (void)j_; (void)k_;
    }

    /* timing (one decision per call; inputs vary so the loop is not hoisted) */
    p.scr_est = 2.7f; p.scr_rel_err = 0.2f; p.H = 1.7f; p.D = 17.0f;
    t0 = clock();
    for (i = 0; i < N; i++) { p.H = 0.5f + (float)(i % 750) * 0.01f; d = hf_guard_admit(&p, 0.03f); sink += d.cct_lb; }
    ns_admit = ns_per(t0, N);
    t0 = clock();
    for (i = 0; i < N; i++) { float s = 1.5f + (float)(i % 850) * 0.01f; d = hf_guard_admit_range(s, s, 1.7f, 17.0f, 0.03f); sink += d.cct_lb; }
    ns_point = ns_per(t0, N);
    t0 = clock();
    for (i = 0; i < N; i++) { float s = 2.0f + (float)(i % 600) * 0.01f; d = hf_guard_admit_range(s * 0.8f, s * 1.2f, 1.7f, 17.0f, 0.03f); sink += d.cct_lb; }
    ns_range = ns_per(t0, N);
    t0 = clock();
    for (i = 0; i < ND; i++) { float s = 1.5f + (float)(i % 850) * 0.01f; r = hf_guard_derate(s, s * 1.2f, 1.0f, 2.0f, 20.0f, 0.04f); sink += r.p_max; }
    ns_derate = ns_per(t0, ND);
    t0 = clock();
    for (i = 0; i < ND; i++) { float s = 1.5f + (float)(i % 850) * 0.01f; r = hf_guard_derate(s, s * 1.2f, 1.0f, 0.0f, 0.0f, 0.04f); sink += r.p_max; }
    ns_derate_any = ns_per(t0, ND);
    t0 = clock();
    for (i = 0; i < N; i++) { float s = 1.5f + (float)(i % 850) * 0.01f; d = hf_guard_admit_joint(s, s * 1.2f, 0.55f, 1.7f, 17.0f, 0.01f, 10.0f, 1.0f, 0.2f); sink += d.cct_lb; }
    ns_joint = ns_per(t0, N);
    for (i = 0; i < ND; i++) { float s = 1.5f + (float)(i % 850) * 0.01f; hf_limit L = hf_guard_current_limit(s, s * 1.2f, 1.0f, 2.0f, 20.0f, 65.0f + (float)(i % 50), 0.04f); sink += L.imax; }
    ns_limit = ns_per(t0, ND);
    t0 = clock();
    for (i = 0; i < N; i++) { p.scr_est = 2.0f + (float)(i % 600) * 0.01f; p.scr_rel_err = 0.2f; d = hf_guard_admit_fault(&p, 0.03f, HF_FAULT_LL); sink += d.cct_lb; }
    ns_fault = ns_per(t0, N);
    t0 = clock();
    for (i = 0; i < ND; i++) { p.scr_est = 2.0f + (float)(i % 600) * 0.01f; p.scr_rel_err = 0.2f; d = hf_guard_admit_fault(&p, 0.03f, HF_FAULT_ANY); sink += d.cct_lb; }
    ns_fault_any = ns_per(t0, ND);
    {
        hf_fleet_cfg nofb = {0, 0.0f}; hf_fleet_decision f;
        t0 = clock();
        for (i = 0; i < N; i++) { p.H = 0.5f + (float)(i % 750) * 0.01f; f = hf_guard_admit_fleet(&p, 0.03f, &nofb); sink += f.local.cct_lb + (float)f.admitted; }
        ns_fleet = ns_per(t0, N);
    }
    printf("{\"checks\": %d, \"checks_failed\": %d, \"ns_admit_rel_err_0.2\": %.1f, \"ns_range_point\": %.1f, "
           "\"ns_range_pm20pct\": %.1f, \"ns_derate_fixed_HD\": %.1f, \"ns_derate_any_HD\": %.1f, \"ns_joint_pm20pct\": %.1f, "
           "\"ns_current_limit\": %.1f, \"ns_admit_fault_LL\": %.1f, \"ns_admit_fault_ANY\": %.1f, \"ns_admit_fleet_nofb\": %.1f, \"sink\": %g}\n",
           checks, fails, ns_admit, ns_point, ns_range, ns_derate, ns_derate_any, ns_joint, ns_limit, ns_fault, ns_fault_any, ns_fleet, (double)sink);
    return fails != 0;
}
