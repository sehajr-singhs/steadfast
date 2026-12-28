/* Minimal Cortex-M startup for the PIL runs under QEMU: vector table, .data copy, .bss clear, FPU on, semihosting. */
#include <stdint.h>
#include <stdlib.h>
extern uint32_t __etext, __data_start__, __data_end__, __bss_start__, __bss_end__, __stack_top;
extern int main(void);
extern void initialise_monitor_handles(void);
void Reset_Handler(void);
static void Fault_Handler(void) { exit(3); }
__attribute__((section(".vectors"), used)) static void (*const vectors[16])(void) = {
    (void (*)(void))(&__stack_top), Reset_Handler, Fault_Handler, Fault_Handler, Fault_Handler, Fault_Handler,
    Fault_Handler, 0, 0, 0, 0, Fault_Handler, Fault_Handler, 0, Fault_Handler, Fault_Handler};
void Reset_Handler(void)
{
    uint32_t *s = &__etext, *d = &__data_start__;
    while (d < &__data_end__) *d++ = *s++;
    for (d = &__bss_start__; d < &__bss_end__;) *d++ = 0;
    *(volatile uint32_t *)0xE000ED88 |= (0xFu << 20);   /* CPACR: CP10, CP11 full access (FPU) */
    __asm volatile("dsb\n isb");
    initialise_monitor_handles();
    exit(main());
}
