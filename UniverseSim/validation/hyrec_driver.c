/* Direct HYREC-2 API driver for the reference runs. No Boltzmann solver.
 * Standard input starts with HYREC-2's input.dat fields. A positive grid
 * length then selects the external-background interface in history.c.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "history.h"

int main(void) {
    HYREC_DATA data = {0};
    data.path_to_hyrec = "";
    hyrec_allocate(&data, 8000., 0.);
    if (data.error) goto failure;
    rec_get_cosmoparam(stdin, NULL, data.cosmo);
    long count;
    if (scanf("%ld", &count) != 1) return 2;
    if (count == 0) {
        hyrec_compute(&data, MODEL);
    } else {
        if (count != data.Nz) return 3;
        if (scanf("%lf%lf", &data.cosmo->nH0, &data.cosmo->fHe) != 2) return 4;
        double *rates = malloc(count * sizeof *rates);
        if (rates == NULL) return 5;
        for (long i = 0; i < count; i++) {
            if (scanf("%lf", &rates[i]) != 1 || !isfinite(rates[i]) || rates[i] <= 0.) return 6;
        }
        rec_build_history(&data, MODEL, rates);
        free(rates);
    }
    if (data.error) goto failure;
    printf("%d %ld %.17g %.17g\n", MODEL, data.Nz, data.cosmo->nH0, data.cosmo->fHe);
    for (int z = 0; z <= 2900; z++) {
        const double xe = hyrec_xe(z, &data);
        const double tm = hyrec_Tm(z, &data);
        if (data.error) goto failure;
        printf("%d %.17g %.17g\n", z, xe, tm);
    }
    hyrec_free(&data);
    return 0;
failure:
    fprintf(stderr, "%s\n", data.error_message);
    hyrec_free(&data);
    return 1;
}
