#ifndef ACC_CONTROLLER_H
#define ACC_CONTROLLER_H

#define ACC_NP     60                       /* prediction horizon (3 s)       */
#define ACC_NC     10                       /* control horizon (moves)        */
#define ACC_CSTEP  5                        /* constraint check every 5 steps */
#define ACC_NCI    (ACC_NP / ACC_CSTEP)     /* 12 constrained points          */
#define ACC_NCON   (4 * ACC_NC + 2 * ACC_NCI) /* 64 constraint rows           */

typedef struct {
    double Ts, v_set, T_h, d0, d_min;
    double tau, a_min, a_max, du_max;
    double sig_a, sig_R, sig_V, gate; int max_miss;
    double w_e, w_v, w_s, w_u, w_du, v_tol, a_comf, d_margin, d_hyst, e_cap;
    int hild_iter; double hild_tol;
    double Kp_s, Kd_s, Ki_s, Kp_v, Ki_v;
} AccParams;

typedef struct {               /* 2-state Kalman filter: [gap; relative speed] */
    double x[2], P[2][2];
    double F[2][2], G[2], Q[2][2], R[2];
    int valid, miss;
} AccKalman;

typedef struct {               /* constant MPC matrices + state */
    double Gd[ACC_NP][ACC_NC], Gv[ACC_NP][ACC_NC];
    double M[ACC_NCON][ACC_NC];
    double Hinv[2][ACC_NC][ACC_NC];       /* [0] spacing mode, [1] speed mode */
    double Kd[2][ACC_NCON][ACC_NCON];
    int ci[ACC_NCI];                      /* 0-based constrained steps */
    double u_prev, a_hat;
} AccMpc;

typedef struct { double Ie, Iv, u_prev; } AccPid;

typedef struct {
    AccParams p;
    AccKalman kf;
    AccMpc mpc;
    AccPid pid;
    int spacing;               /* MPC mode: 1 = spacing, 0 = speed */
    int use_mpc;               /* 1 = MPC, 0 = PID */
} AccController;

typedef struct { double u, d_hat, vr_hat; int mode, iters; } AccOutput;

void acc_default_params(AccParams *p);
void acc_init(AccController *c, int use_mpc);
void acc_step(AccController *c, int det, double zR, double zV,
              double v_meas, double a_meas, AccOutput *out);

#endif
