/* bench_sm.c: per-update time of sm_update on x86, outside the SIL. Synthetic PCC signals from an exact R-L Thevenin
 * relation (R = 0.024, X = 0.333 pu, SCR 3) with two 4 and 7 Hz current tones and Gaussian noise, 12-bit quantization.
 * Each call is timed with rdtsc between lfences; calls that close a window (polygon update) are kept separately.
 * Prints one JSON object. Not a DSP measurement.
 */
#define _USE_MATH_DEFINES
#include <windows.h>
#include <intrin.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "sil_est_sm.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#define HN 8192
static unsigned int h_norm[HN], h_close[HN];
static unsigned long long close_raw[64]; static int n_raw;
static unsigned long long max_norm, max_close, n_norm, n_close, over_norm, over_close;
static unsigned long long rs = 88172645463325252ULL;
static double ur(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return ((rs >> 11) + 0.5) * (1.0 / 9007199254740992.0); }
static double gr(void) { double a = ur(), b = ur(); return sqrt(-2.0 * log(a)) * cos(2.0 * M_PI * b); }
static double q12(double x, double fs) { double l = 2.0 * fs / 4096.0; x += 0.005 * gr(); return floor(x / l + 0.5) * l; }
static inline unsigned long long tsc(void) { _mm_lfence(); { unsigned long long x = __rdtsc(); _mm_lfence(); return x; } }
static unsigned long long pct(unsigned int *h, unsigned long long n, double p)
{
    unsigned long long tg = (unsigned long long)ceil(p * (double)n), c = 0; int i;
    for (i = 0; i < HN; i++) { c += h[i]; if (c >= tg) return (unsigned long long)i; }
    return (unsigned long long)HN;
}

int main(void)
{
    static sil_est_sm e;
    double dt = 50e-6, R = 0.0238, X = 0.3334, wn = 2.0 * M_PI * 60.0, tsc_hz;
    long n, steps = (long)(20.0 / dt);
    LARGE_INTEGER f0, q0, q1; unsigned long long c0, c1, pair = ~0ULL;
    int k;
    SetPriorityClass(GetCurrentProcess(), HIGH_PRIORITY_CLASS);
    SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_TIME_CRITICAL);
    SetThreadAffinityMask(GetCurrentThread(), (DWORD_PTR)1 << 2);
    if (sm_init(&e, dt, 2.0, 4.0, 7.0, 0.005, 0.005, 12, 3.5, 2.5, 1.2, 0.02, 1e-9) != 0) { printf("init failed\n"); return 1; }
    for (k = 0; k < 100000; k++) { unsigned long long a = tsc(), b = tsc(); if (b - a < pair) pair = b - a; }
    QueryPerformanceFrequency(&f0); QueryPerformanceCounter(&q0); c0 = tsc();
    for (n = 0; n < steps; n++) {
        double t = n * dt, th = wn * t, v[3], i[3];
        /* dq current: 1 pu active + tones; dI/dt analytic; V = E + R I + (X/wn)(j wn I + dI/dt) in the grid frame */
        double id = 1.0 + 0.01 * sin(2 * M_PI * 4 * t), iq = 0.01 * sin(2 * M_PI * 4 * t) + 0.01 * sin(2 * M_PI * 7 * t);
        double did = 0.01 * 2 * M_PI * 4 * cos(2 * M_PI * 4 * t), diq = 0.01 * 2 * M_PI * 4 * cos(2 * M_PI * 4 * t) + 0.01 * 2 * M_PI * 7 * cos(2 * M_PI * 7 * t);
        double vd = 1.0 + R * id - X * iq + (X / wn) * did, vq = R * iq + X * id + (X / wn) * diq;
        unsigned long long a, b; long w0 = e.n_win;
        for (k = 0; k < 3; k++) {
            double ph = th - 2.0 * M_PI * k / 3.0;
            v[k] = q12(vd * cos(ph) - vq * sin(ph), 3.5);
            i[k] = q12(id * cos(ph) - iq * sin(ph), 2.5);
        }
        a = tsc();
        sm_update(&e, v, i, t > 0.5, NULL);
        b = tsc();
        {
            unsigned long long d = b - a;
            if (e.n_win != w0) { if (n_raw < 64) close_raw[n_raw++] = d; n_close++; if (d > max_close) max_close = d; if (d < HN) h_close[d]++; else over_close++; }
            else { n_norm++; if (d > max_norm) max_norm = d; if (d < HN) h_norm[d]++; else over_norm++; }
        }
    }
    c1 = tsc(); QueryPerformanceCounter(&q1);
    tsc_hz = (double)(c1 - c0) / ((double)(q1.QuadPart - q0.QuadPart) / (double)f0.QuadPart);
    printf("{\"what\": \"sm_update per call on x86 (rdtsc between lfences, includes the timer pair), synthetic SCR 3 signals, 20 s at 20 kHz\", "
           "\"tsc_hz\": %.0f, \"tsc_pair_min\": %llu, \"state_bytes\": %u, "
           "\"normal\": {\"n\": %llu, \"p50\": %llu, \"p99\": %llu, \"p999\": %llu, \"max\": %llu, \"over_hist\": %llu}, "
           "\"window_close\": {\"n\": %llu, \"p50\": %llu, \"p99\": %llu, \"max\": %llu, \"over_hist\": %llu}, "
           "\"est\": {\"scr_lo\": %.4f, \"scr_hi\": %.4f, \"n_win\": %ld, \"n_skip\": %ld, \"n_reset\": %ld, \"truth_scr\": %.4f}}\n",
           tsc_hz, pair, (unsigned)sizeof(e), n_norm, pct(h_norm, n_norm, 0.5), pct(h_norm, n_norm, 0.99), pct(h_norm, n_norm, 0.999), max_norm, over_norm,
           n_close, pct(h_close, n_close, 0.5), pct(h_close, n_close, 0.99), max_close, over_close,
           e.scr_lo, e.scr_hi, e.n_win, e.n_skip, e.n_reset, 1.0 / sqrt(R * R + X * X));
    {   /* raw window-close ticks, sorted */
        int a, b; unsigned long long tmp;
        for (a = 0; a < n_raw; a++) for (b = a + 1; b < n_raw; b++) if (close_raw[b] < close_raw[a]) { tmp = close_raw[a]; close_raw[a] = close_raw[b]; close_raw[b] = tmp; }
        printf("{\"close_sorted\": [");
        for (a = 0; a < n_raw; a++) printf("%s%llu", a ? ", " : "", close_raw[a]);
        printf("]}\n");
    }
    return 0;
}
