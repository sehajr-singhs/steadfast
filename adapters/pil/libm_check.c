/* libm_check.c: sin, cos, exp, log(|x|) of the doubles in pil_in.bin, written to pil_out.bin; built for x86-64 and
 * for the Cortex-M7 (run_pil.py compares them: which libm calls round differently between UCRT and newlib). */
#include <stdio.h>
#include <math.h>
int main(void)
{
    FILE *fi = fopen("pil_in.bin", "rb"), *fo = fopen("pil_out.bin", "wb"); double x, y[4]; long n = 0;
    if (!fi || !fo) return 2;
    while (fread(&x, 8, 1, fi) == 1) { y[0] = sin(x); y[1] = cos(x); y[2] = exp(x / 10.0); y[3] = log(fabs(x) + 1e-3); fwrite(y, 8, 4, fo); n++; }
    fclose(fo); fclose(fi); printf("pil: %ld records\n", n); return 0;
}
