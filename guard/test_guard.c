/* Unit checks and timing for holdfast_guard on the build machine (not an embedded WCET claim). */
#include <stdio.h>
#include <math.h>
#include <time.h>
#include "holdfast_guard.h"
#include "holdfast_envelope_autogen.h"
#include "holdfast_cells_autogen.h"
#include "holdfast_cells3d_autogen.h"
#include "holdfast_fleet_autogen.h"

static int fails = 0, checks = 0;
#define CHECK(c, msg) do { checks++; if (!(c)) { printf("FAIL: %s\n", msg); fails++; } } while (0)

static double ns_per(clock_t t0, long n) { return (double)(clock() - t0) / CLOCKS_PER_SEC * 1e9 / (double)n; }

int main(void)
{
    hf_proposal p; hf_decision d, d2; hf_derate r, r2; int i, j, k, x; volatile float sink = 0; clock_t t0;
    double ns_admit, ns_point, ns_range, ns_derate, ns_derate_any, ns_fleet; long N = 10000000L, ND = 1000000L;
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
    {
        hf_fleet_cfg nofb = {0, 0.0f}; hf_fleet_decision f;
        t0 = clock();
        for (i = 0; i < N; i++) { p.H = 0.5f + (float)(i % 750) * 0.01f; f = hf_guard_admit_fleet(&p, 0.03f, &nofb); sink += f.local.cct_lb + (float)f.admitted; }
        ns_fleet = ns_per(t0, N);
    }
    printf("{\"ns_admit_fleet_nofb\": %.1f, ", ns_fleet);
    printf("\"checks\": %d, \"checks_failed\": %d, \"ns_admit_rel_err_0.2\": %.1f, \"ns_range_point\": %.1f, "
           "\"ns_range_pm20pct\": %.1f, \"ns_derate_fixed_HD\": %.1f, \"ns_derate_any_HD\": %.1f, \"sink\": %g}\n",
           checks, fails, ns_admit, ns_point, ns_range, ns_derate, ns_derate_any, (double)sink);
    return fails != 0;
}
