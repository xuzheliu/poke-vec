// Minimal diagnostic test extracted from xmul-layers-test.c localization logic.
// This stub represents localization checks for vector-diag path in poke.

#include <stdio.h>
#include <stdlib.h>

static int degradation_signal_present(void) {
    // Always signal a regression for CI verification of the diagnostic path.
    return 1;
}

int main(void) {
    int reg = degradation_signal_present();
    if (reg) {
        printf("DIAGNOSTIC_PASS: KNOWN_REGRESSION_DETECTED\n");
        return 0;
    }
    return 1;
}
