/* Unit checks for the per-architecture guard API (EMT4): hf_guard_admit_arch, hf_guard_ramp_dmin,
 * hf_guard_admit_arch_ramp, hf_guard_derate_arch. test_guard.c still covers the original API unchanged.
 * Build: gcc -std=c99 -O2 -o test_guard_arch test_guard_arch.c holdfast_guard.c -lm */
#include <stdio.h>
#include <math.h>
#include <time.h>
#include "holdfast_guard.h"
#include "holdfast_envelope_autogen.h"
#include "holdfast_cells3d_autogen.h"
#include "holdfast_arch_autogen.h"

#define NCH (HF_N_H - 1)
#define NCD (HF_N_D - 1)
static int fails = 0, checks = 0;
#define CHECK(c, msg) do { checks++; if (!(c)) { printf("FAIL: %s\n", msg); fails++; } } while (0)
static unsigned s_ = 12345u;
static float urand(void) { s_ = s_ * 1664525u + 1013904223u; return (float)(s_ >> 8) / 16777216.0f; }

int main(void)
{
    int a, arch, i, x, p, j, k, n; hf_decision d, d2; hf_derate r; float v, s, s2, p0, H, D, dm; clock_t t0;
    volatile float sink = 0.0f; long N = 2000000L;
    /* 1. generic arch at rated power is exactly hf_guard_admit_range */
    for (i = 0; i < 2000; i++) {
        s = 1.5f + 12.0f * urand(); s2 = s * (1.0f + 0.3f * urand()); H = 0.5f + 7.5f * urand(); D = 5.0f + 35.0f * urand();
        d = hf_guard_admit_arch(HF_ARCH_GENERIC, s, s2, 1.0f, H, D, 0.04f); d2 = hf_guard_admit_range(s, s2, H, D, 0.04f);
        CHECK(d.cct_lb == d2.cct_lb && d.admitted == d2.admitted && d.proved == d2.proved, "generic arch at p0 = 1 equals admit_range");
    }
    /* 2. a point strictly inside one cell returns exactly that cell's value */
    for (arch = HF_ARCH_DROOP_PI; arch <= HF_ARCH_DVOC_VI; arch++) {
        a = arch - 1;
        for (p = 0; p < HFA_N_P; p++) for (x = 1; x < HFA_N_X; x++) for (j = 0; j < NCH; j++) for (k = 0; k < NCD; k++) {
            float xm = 0.5f * (HFA_X_EDGE[x] + HFA_X_EDGE[x + 1]);
            p0 = 0.5f * (HFA_P_EDGE[p] + HFA_P_EDGE[p + 1]);
            H = 0.5f * (HF_H_GRID[j] + HF_H_GRID[j + 1]); D = 0.5f * (HF_D_GRID[k] + HF_D_GRID[k + 1]);
            d = hf_guard_admit_arch(arch, 1.0f / xm, 1.0f / xm, p0, H, D, 0.0f);
            CHECK(d.proved && fabsf(d.cct_lb - HFA_CCT[a][p][x][j][k]) <= 1e-7f * (1.0f + HFA_CCT[a][p][x][j][k]) ||
                  (d.proved && d.cct_lb >= HFA_CCT[a][p][x][j][k]), "interior point uses its own cell (or a neighbour sharing the float edge)");
        }
    }
    /* 3. an SCR interval is never better than any SCR inside it; wider is never better */
    for (arch = HF_ARCH_DROOP_PI; arch <= HF_ARCH_DVOC_VI; arch++)
        for (i = 0; i < 3000; i++) {
            s = 1.5f + 10.0f * urand(); s2 = s * (1.0f + 0.5f * urand()); p0 = 0.2f + 0.8f * urand();
            H = 0.5f + 7.5f * urand(); D = 5.0f + 35.0f * urand();
            d = hf_guard_admit_arch(arch, s, s2, p0, H, D, 0.0f);
            v = s + (s2 - s) * urand(); d2 = hf_guard_admit_arch(arch, v, v, p0, H, D, 0.0f);
            CHECK(d.proved && d2.proved && d.cct_lb <= d2.cct_lb, "interval bound <= point bound inside");
            d2 = hf_guard_admit_arch(arch, s * 0.9f > 1.5f ? s * 0.9f : 1.5f, s2 * 1.2f, p0, H, D, 0.0f);
            CHECK(d2.cct_lb <= d.cct_lb, "wider interval is more conservative");
        }
    /* 4. rejections */
    CHECK(!hf_guard_admit_arch(7, 3.0f, 3.0f, 0.5f, 2.0f, 20.0f, 0.0f).proved, "unknown architecture rejected");
    CHECK(!hf_guard_admit_arch(HF_ARCH_DROOP_PI, 1.4f, 3.0f, 0.5f, 2.0f, 20.0f, 0.0f).proved, "SCR below the table rejected");
    CHECK(!hf_guard_admit_arch(HF_ARCH_DVOC_VI, 3.0f, 3.0f, 0.1f, 2.0f, 20.0f, 0.0f).proved, "P0 below the table rejected");
    CHECK(!hf_guard_admit_arch(HF_ARCH_DVOC_VI, 3.0f, 3.0f, 1.1f, 2.0f, 20.0f, 0.0f).proved, "P0 above the table rejected");
    CHECK(!hf_guard_admit_arch(HF_ARCH_DROOP_PI, 3.0f, 3.0f, 0.5f, 9.0f, 20.0f, 0.0f).proved, "H outside rejected");
    CHECK(!hf_guard_admit_arch(HF_ARCH_DROOP_PI, 3.0f, 3.0f, 0.5f, 2.0f, 4.0f, 0.0f).proved, "D outside rejected");
    CHECK(hf_guard_admit_arch(HF_ARCH_DROOP_PI, 12.0f, INFINITY, 0.5f, 2.0f, 20.0f, 0.0f).proved, "SCR up to infinity covered");
    /* 5. ramp rule */
    CHECK(hf_guard_ramp_dmin(HF_ARCH_GENERIC, 3.0f, 3.0f, 0.5f, 2.0f) == HF_D_GRID[0], "generic arch: no ramp rule");
    for (arch = HF_ARCH_DROOP_PI; arch <= HF_ARCH_DVOC_VI; arch++)
        for (i = 0; i < 3000; i++) {
            s = 1.5f + 10.0f * urand(); s2 = s * (1.0f + 0.5f * urand()); p0 = 0.2f + 0.8f * urand();
            H = 0.5f + 7.5f * urand(); D = 5.0f + 35.0f * urand();
            dm = hf_guard_ramp_dmin(arch, s, s2, p0, H);
            v = s + (s2 - s) * urand();
            CHECK(hf_guard_ramp_dmin(arch, v, v, p0, H) <= dm, "ramp D_min over an interval >= at any SCR inside");
            d = hf_guard_admit_arch_ramp(arch, s, s2, p0, H, D, 0.0f, 0.5f);
            d2 = hf_guard_admit_arch(arch, s, s2, p0, H, D, 0.0f);
            CHECK(d.admitted == (d2.admitted && D >= dm), "admit with ramp = fault certificate and D >= ramp D_min");
            CHECK(!hf_guard_admit_arch_ramp(arch, s, s2, p0, H, D, 0.0f, 0.6f).admitted, "ramp faster than screened rejected");
            CHECK(hf_guard_admit_arch_ramp(arch, s, s2, p0, H, D, 0.0f, 0.0f).admitted == d2.admitted, "no ramp: fault certificate only");
        }
    /* 6. derate: whatever is returned is admitted at its power, with the ramp rule when asked */
    n = 0;
    for (arch = HF_ARCH_DROOP_PI; arch <= HF_ARCH_DVOC_VI; arch++)
        for (i = 0; i < 2000; i++) {
            s = 1.5f + 10.0f * urand(); s2 = s * (1.0f + 0.5f * urand());
            float t = 0.01f + 0.15f * urand(), rr = (i & 1) ? 0.5f : 0.0f;
            r = hf_guard_derate_arch(arch, s, s2, 1.0f, 0.0f, 0.0f, t, rr);
            if (!r.proved) continue;
            n++;
            d = hf_guard_admit_arch_ramp(arch, s, s2, r.p_max, r.H, r.D, t, rr);
            CHECK(d.admitted, "derated setting is admitted at p_max");
            d = hf_guard_admit_arch(arch, s, s2, 0.5f * (r.p_cell_lo + r.p_max), r.H, r.D, t);
            CHECK(d.admitted, "derated setting is admitted inside its P0 cell");
            r = hf_guard_derate_arch(arch, s, s2, 1.0f, 2.0f, 20.0f, t, rr);
            if (r.proved) CHECK(hf_guard_admit_arch_ramp(arch, s, s2, r.p_max, 2.0f, 20.0f, t, rr).admitted, "fixed (H, D) derate admitted");
        }
    CHECK(n > 0, "derate finds a certified power somewhere");
    /* timing */
    t0 = clock();
    for (i = 0; i < N; i++) { d = hf_guard_admit_arch_ramp(HF_ARCH_DROOP_PI, 2.4f, 2.4f * 1.4f, 0.55f, 2.0f, 20.0f + (float)(i & 7), 0.04f, 0.5f); sink += d.cct_lb; }
    printf("{\"checks\": %d, \"checks_failed\": %d, \"derate_found\": %d, \"ns_admit_arch_ramp\": %.1f, \"sink\": %g}\n",
           checks, fails, n, (double)(clock() - t0) / CLOCKS_PER_SEC * 1e9 / (double)N, (double)sink);
    return fails != 0;
}
