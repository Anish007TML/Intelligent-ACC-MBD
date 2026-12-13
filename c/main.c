#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "acc_controller.h"

int main(int argc, char **argv)
{
    FILE *fi, *fo;
    char line[1024];
    AccController ctrl;
    AccOutput out;
    long n = 0;
    clock_t t0;

    if (argc != 4 || (strcmp(argv[1], "MPC") && strcmp(argv[1], "PID"))) {
        fprintf(stderr, "usage: %s MPC|PID input.csv output.csv\n", argv[0]);
        return 1;
    }
    fi = fopen(argv[2], "r");
    fo = fopen(argv[3], "w");
    if (!fi || !fo) { fprintf(stderr, "cannot open files\n"); return 1; }

    acc_init(&ctrl, strcmp(argv[1], "MPC") == 0);
    fprintf(fo, "t,u,dhat,vrhat,mode,iters\n");
    if (!fgets(line, sizeof line, fi)) return 1;          /* skip header */
    t0 = clock();
    while (fgets(line, sizeof line, fi)) {
        double t, zR, zV, v_meas, a_meas;
        int det;
        if (sscanf(line, "%lf,%d,%lf,%lf,%lf,%lf", &t, &det, &zR, &zV, &v_meas, &a_meas) != 6)
            continue;
        acc_step(&ctrl, det, zR, zV, v_meas, a_meas, &out);
        fprintf(fo, "%.17g,%.17g,%.17g,%.17g,%d,%d\n", t, out.u, out.d_hat, out.vr_hat,
                out.mode, out.iters);
        n++;
    }
    fprintf(stderr, "%s: %ld steps, %.3f ms average per step\n", argv[1], n,
            1000.0 * (double)(clock() - t0) / CLOCKS_PER_SEC / (double)(n ? n : 1));
    fclose(fi);
    fclose(fo);
    return 0;
}
