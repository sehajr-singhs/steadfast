/* pil_harness.c: processor-in-the-loop replay of recorded inputs through the Steadfast guard and the set-membership
 * estimator. The same source is built for x86-64 (host gcc) and for Cortex-M (arm-none-eabi-gcc, run under QEMU with
 * semihosting file I/O). Both builds read pil_in.bin and write pil_out.bin in the working directory; run_pil.py
 * compares the two output files byte for byte.
 *
 * Build PIL_SIL: the OpenIBR guard build exactly as the SIL links it (HF_GUARD_CORE_ONLY, OpenIBR tables) and
 *   adapters/openibr/sil/sil_est_sm.c. Input: the SIL_PILLOG records of sil_host.exe:
 *     tag 1: int bits, double[13] = sm_init arguments (dt, T, f1, f2, sig_v, sig_i, fs_v, fs_i, e_max, delta_z, p_eq)
 *            and the diagnostic truth (R, X)
 *     tag 2: double v[3], double i[3], int ok          -> sm_update; writes scr_lo, scr_hi, scr_hat, ready, nv, n_eq
 *            and the run index to pil_est.bin (guard decisions and sm_init results go to pil_out.bin)
 *     tag 3: float scr, H, D, t_req                    -> hf_guard_admit_snap; writes the hf_decision
 *     tag 4: u32 size, bytes                           -> load estimator + diagnostic state (instruction counts start
 *            mid-run from the exact state the x86 replay had there)
 *     tag 5:                                           -> write the estimator + diagnostic state (u32 size, bytes)
 *            to pil_state.bin
 *   At the end the whole estimator state struct is written to pil_state.bin.
 * Build PIL_REPO: the repo guard (guard/steadfast_guard.c, all entry points, repo tables). Input records:
 *     u32 fn, float a[9], int k  (fn: 1 admit, 2 admit_range, 3 derate, 4 admit_snap, 5 admit_joint,
 *     6 current_limit, 7 admit_fault, 8 admit_fleet); writes fn and the result struct, zero-padded to 32 bytes.
 * pil_begin / pil_end are empty non-inlined markers: under QEMU's instruction trace, run_pil.py counts the
 * instructions executed between them (one marker pair around each call).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "steadfast_guard.h"
#ifdef PIL_SIL
#include "sil_est_sm.h"
#endif

__attribute__((noinline)) void pil_begin(unsigned kind) { __asm volatile("" ::"r"(kind) : "memory"); }
__attribute__((noinline)) void pil_end(void) { __asm volatile("" ::: "memory"); }

static FILE *fin, *fout, *fest, *fst;
static int rd(void *p, size_t n) { return fread(p, 1, n, fin) == n; }
static void wr(const void *p, size_t n) { fwrite(p, 1, n, fout); }
#ifdef PIL_SIL
static void we(const void *p, size_t n) { fwrite(p, 1, n, fest); }   /* PIL_SIL: estimator outputs, pil_est.bin */
static void ws(const void *p, size_t n) { fwrite(p, 1, n, fst); }    /* PIL_SIL: state dumps, pil_state.bin */
#endif

#ifdef PIL_SIL
static sil_est_sm sm;
static sm_diag dg;
#endif

int main(void)
{
    unsigned tag;
    long n = 0;
    static char ibuf[4096], obuf[4096];
    fin = fopen("pil_in.bin", "rb");
    fout = fopen("pil_out.bin", "wb");
    if (!fin || !fout) { printf("pil: cannot open pil_in.bin / pil_out.bin\n"); return 2; }
#ifdef PIL_SIL
    fest = fopen("pil_est.bin", "wb"); fst = fopen("pil_state.bin", "wb");
    if (!fest || !fst) { printf("pil: cannot open pil_est.bin / pil_state.bin\n"); return 2; }
    { static char ebuf[4096]; setvbuf(fest, ebuf, _IOFBF, sizeof(ebuf)); }
#endif
    setvbuf(fin, ibuf, _IOFBF, sizeof(ibuf));
    setvbuf(fout, obuf, _IOFBF, sizeof(obuf));
    pil_begin(0); pil_end();   /* calibration pair: marker overhead only */
#ifdef PIL_SIL
    int run = -1;
    while (rd(&tag, 4)) {
        if (tag == 1u) {
            run++;
            int bits; double c[13]; int r;
            if (!rd(&bits, 4) || !rd(c, sizeof(c))) break;
            memset(&dg, 0, sizeof(dg));
            r = sm_init(&sm, c[0], c[1], c[2], c[3], c[4], c[5], bits, c[6], c[7], c[8], c[9], c[10]);
            dg.have_truth = 1; dg.R = c[11]; dg.X = c[12];
            wr(&r, 4);
        } else if (tag == 2u) {
            double v[3], i[3]; int ok, o[4];
            if (!rd(v, sizeof(v)) || !rd(i, sizeof(i)) || !rd(&ok, 4)) break;
            pil_begin(2);
            sm_update(&sm, v, i, ok, &dg);
            pil_end();
            we(&sm.scr_lo, 8); we(&sm.scr_hi, 8); we(&sm.scr_hat, 8);
            o[0] = sm.ready; o[1] = sm.nv; o[2] = (int)sm.n_eq; o[3] = run; we(o, sizeof(o));
        } else if (tag == 3u) {
            float g[4]; hf_proposal p; hf_decision d;
            if (!rd(g, sizeof(g))) break;
            p.scr_est = g[0]; p.scr_rel_err = 0.0f; p.H = g[1]; p.D = g[2];
            pil_begin(3);
            d = hf_guard_admit_snap(&p, g[3]);
            pil_end();
            wr(&d, sizeof(d));
        } else if (tag == 4u) {
            unsigned sz;
            if (!rd(&sz, 4) || sz != sizeof(sm) + sizeof(dg) || !rd(&sm, sizeof(sm)) || !rd(&dg, sizeof(dg))) break;
        } else if (tag == 5u) {
            unsigned sz = (unsigned)(sizeof(sm) + sizeof(dg));
            ws(&sz, 4); ws(&sm, sizeof(sm)); ws(&dg, sizeof(dg));
        } else break;
        n++;
    }
    { unsigned sz = (unsigned)sizeof(sm); ws(&sz, 4); ws(&sm, sizeof(sm)); }
    fclose(fest); fclose(fst);
#else
    for (;;) {
        float a[9]; int k; unsigned char out[32];
        if (!rd(&tag, 4) || !rd(a, sizeof(a)) || !rd(&k, 4)) break;
        memset(out, 0, sizeof(out));
        pil_begin(tag);
        switch (tag) {
        case 1: { hf_proposal p = {a[0], a[1], a[2], a[3]}; hf_decision d = hf_guard_admit(&p, a[4]); memcpy(out, &d, sizeof(d)); } break;
        case 2: { hf_decision d = hf_guard_admit_range(a[0], a[1], a[2], a[3], a[4]); memcpy(out, &d, sizeof(d)); } break;
        case 3: { hf_derate d = hf_guard_derate(a[0], a[1], a[2], a[3], a[4], a[5]); memcpy(out, &d, sizeof(d)); } break;
        case 4: { hf_proposal p = {a[0], a[1], a[2], a[3]}; hf_decision d = hf_guard_admit_snap(&p, a[4]); memcpy(out, &d, sizeof(d)); } break;
        case 5: { hf_decision d = hf_guard_admit_joint(a[0], a[1], a[2], a[3], a[4], a[5], a[6], a[7], a[8]); memcpy(out, &d, sizeof(d)); } break;
        case 6: { hf_limit d = hf_guard_current_limit(a[0], a[1], a[2], a[3], a[4], a[5], a[6]); memcpy(out, &d, sizeof(d)); } break;
        case 7: { hf_proposal p = {a[0], a[1], a[2], a[3]}; hf_decision d = hf_guard_admit_fault(&p, a[4], k); memcpy(out, &d, sizeof(d)); } break;
        case 8: { hf_proposal p = {a[0], a[1], a[2], a[3]}; hf_fleet_cfg c; hf_fleet_decision d;
                  c.foldback = k; c.kp = a[5]; d = hf_guard_admit_fleet(&p, a[4], &c); memcpy(out, &d, sizeof(d)); } break;
        default: break;
        }
        pil_end();
        wr(&tag, 4); wr(out, sizeof(out));
        n++;
    }
#endif
    fclose(fout); fclose(fin);
    printf("pil: %ld records\n", n);
    return 0;
}
