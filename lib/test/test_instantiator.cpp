# include "test_reactions.h"
# include "test_input_validation.h"

int main() {
    if (! test_nucleation()) {
        printf("Test nucleation failed\n");
        return 1;
    }
    if (! test_hydrolysis()) {
        printf("Test hydrolysis failed\n");
        return 1;
    }
    if (! test_addition()) {
        printf("Test addition failed\n");
        return 1;
    }
    if (! test_capping()) {
        printf("Test capping failed\n");
        return 1;
    }

    if (! test_eq_start_shrinkage()) {
        printf("Test equilibrium start shrinkage failed\n");
        return 1;
    }

    if (! test_single_filament_reset()) {
        printf("Test single filament reset failed\n");
        return 1;
    }

    if (! test_input_validation()) {
        printf("Test input validation failed\n");
        return 1;
    }

    // returning 0 means tests passed
    return 0;
}