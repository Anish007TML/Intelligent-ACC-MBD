#include <math.h>
#include <string.h>
#include "acc_controller.h"

static double dmin(double a, double b) { return a < b ? a : b; }
static double dmax(double a, double b) { return a > b ? a : b; }

/* ------------------------------------------------------------ acc_params.m */
void acc_default_params(AccParams *p)
{
    p->Ts = 0.05;  p->v_set = 20.0;  p->T_h = 1.5;  p->d0 = 5.0;  p->d_min = 4.0;
    p->tau = 0.5;  p->a_min = -3.0;  p->a_max = 2.0;  p->du_max = 0.15;
    p->sig_a = 1.5;  p->sig_R = 0.4;  p->sig_V = 0.15;  p->gate = 8.0;  p->max_miss = 5;
    p->w_e = 1.0;  p->w_v = 3.0;  p->w_s = 1.0;  p->w_u = 0.5;  p->w_du = 30.0;
    p->v_tol = 0.5;  p->a_comf = 1.5;  p->d_margin = 10.0;  p->d_hyst = 15.0;  p->e_cap = 8.0;
    p->hild_iter = 300;  p->hild_tol = 1e-9;
    p->Kp_s = 0.20;  p->Kd_s = 0.70;  p->Ki_s = 0.01;  p->Kp_v = 0.50;  p->Ki_v = 0.05;
}

/* ------------------------------------------------------------ kalman_init.m */
static void kalman_init(AccKalman *k, const AccParams *p)
{
    double Ts = p->Ts, q = p->sig_a * p->sig_a;
    k->F[0][0] = 1.0; k->F[0][1] = Ts; k->F[1][0] = 0.0; k->F[1][1] = 1.0;
    k->G[0] = -0.5 * Ts * Ts;  k->G[1] = -Ts;
    k->Q[0][0] = q * Ts * Ts * Ts * Ts / 4.0;  k->Q[0][1] = q * Ts * Ts * Ts / 2.0;
    k->Q[1][0] = k->Q[0][1];                   k->Q[1][1] = q * Ts * Ts;
    k->R[0] = p->sig_R * p->sig_R;  k->R[1] = p->sig_V * p->sig_V;
    k->x[0] = 0.0; k->x[1] = 0.0;
    k->P[0][0] = 10.0; k->P[0][1] = 0.0; k->P[1][0] = 0.0; k->P[1][1] = 10.0;
    k->valid = 0; k->miss = 0;
}

/* ------------------------------------------------------------ kalman_step.m */
static void kalman_step(AccKalman *k, int det, double zR, double zV, double a_ego,
                        const AccParams *p)
{
    int i, j, m;
    if (k->valid) {
        double x0 = k->F[0][0] * k->x[0] + k->F[0][1] * k->x[1] + k->G[0] * a_ego;
        double x1 = k->F[1][0] * k->x[0] + k->F[1][1] * k->x[1] + k->G[1] * a_ego;
        double FP[2][2], Pn[2][2];
        k->x[0] = x0; k->x[1] = x1;
        for (i = 0; i < 2; i++)
            for (j = 0; j < 2; j++) {
                FP[i][j] = 0.0;
                for (m = 0; m < 2; m++) FP[i][j] += k->F[i][m] * k->P[m][j];
            }
        for (i = 0; i < 2; i++)
            for (j = 0; j < 2; j++) {
                Pn[i][j] = 0.0;
                for (m = 0; m < 2; m++) Pn[i][j] += FP[i][m] * k->F[j][m];
                Pn[i][j] += k->Q[i][j];
            }
        for (i = 0; i < 2; i++) for (j = 0; j < 2; j++) k->P[i][j] = Pn[i][j];
    }
    if (det) {
        if (!k->valid || fabs(zR - k->x[0]) > p->gate) {
            k->x[0] = zR; k->x[1] = zV;                  /* new track */
            k->P[0][0] = k->R[0]; k->P[0][1] = 0.0;
            k->P[1][0] = 0.0;     k->P[1][1] = k->R[1];
            k->valid = 1;
        } else {
            double S[2][2], Si[2][2], K[2][2], det2, y0, y1, Pn[2][2];
            S[0][0] = k->P[0][0] + k->R[0]; S[0][1] = k->P[0][1];
            S[1][0] = k->P[1][0];           S[1][1] = k->P[1][1] + k->R[1];
            det2 = S[0][0] * S[1][1] - S[0][1] * S[1][0];
            Si[0][0] =  S[1][1] / det2;  Si[0][1] = -S[0][1] / det2;
            Si[1][0] = -S[1][0] / det2;  Si[1][1] =  S[0][0] / det2;
            for (i = 0; i < 2; i++)
                for (j = 0; j < 2; j++)
                    K[i][j] = k->P[i][0] * Si[0][j] + k->P[i][1] * Si[1][j];
            y0 = zR - k->x[0];  y1 = zV - k->x[1];
            k->x[0] += K[0][0] * y0 + K[0][1] * y1;
            k->x[1] += K[1][0] * y0 + K[1][1] * y1;
            for (i = 0; i < 2; i++)
                for (j = 0; j < 2; j++)
                    Pn[i][j] = k->P[i][j] - (K[i][0] * k->P[0][j] + K[i][1] * k->P[1][j]);
            for (i = 0; i < 2; i++) for (j = 0; j < 2; j++) k->P[i][j] = Pn[i][j];
        }
        k->miss = 0;
    } else if (k->valid) {
        k->miss++;
        if (k->miss > p->max_miss) k->valid = 0;
    }
}

/* ------------------------------------------------------------ mode_logic.m */
static int mode_logic(int valid, double d, double vr, double v, int spacing_prev,
                      const AccParams *p)
{
    double d_des, closing, d_on;
    if (!valid) return 0;
    d_des = p->d0 + p->T_h * v;
    if (v + vr > p->v_set + p->v_tol && d > d_des) return 0;
    closing = dmax(0.0, -vr);
    d_on = d_des + closing * closing / (2.0 * p->a_comf) + p->d_margin;
    if (spacing_prev) return d < d_on + p->d_hyst;
    return d < d_on;
}

/* ------------------------------------------------------------ mpc_model_step.m */
static void model_step(double x[3], double u, double vL, const AccParams *p)
{
    double Ts = p->Ts, d = x[0], v = x[1], a = x[2];
    x[0] = d + Ts * (vL - v) - 0.5 * Ts * Ts * a;
    x[1] = v + Ts * a;
    x[2] = a + Ts / p->tau * (u - a);
}

/* Gauss-Jordan inverse with partial pivoting, n <= ACC_NC */
static void invert(double A[ACC_NC][ACC_NC], double Ainv[ACC_NC][ACC_NC], int n)
{
    double W[ACC_NC][2 * ACC_NC];
    int i, j, r;
    for (i = 0; i < n; i++)
        for (j = 0; j < 2 * n; j++)
            W[i][j] = (j < n) ? A[i][j] : (j - n == i ? 1.0 : 0.0);
    for (i = 0; i < n; i++) {
        int piv = i; double best = fabs(W[i][i]);
        for (r = i + 1; r < n; r++) if (fabs(W[r][i]) > best) { best = fabs(W[r][i]); piv = r; }
        if (piv != i) for (j = 0; j < 2 * n; j++) { double t = W[i][j]; W[i][j] = W[piv][j]; W[piv][j] = t; }
        { double d = W[i][i]; for (j = 0; j < 2 * n; j++) W[i][j] /= d; }
        for (r = 0; r < n; r++) if (r != i) {
            double f = W[r][i];
            if (f != 0.0) for (j = 0; j < 2 * n; j++) W[r][j] -= f * W[i][j];
        }
    }
    for (i = 0; i < n; i++) for (j = 0; j < n; j++) Ainv[i][j] = W[i][n + j];
}

/* ------------------------------------------------------------ mpc_init.m */
static void mpc_init(AccMpc *m, const AccParams *p)
{
    static double D[ACC_NC][ACC_NC], H[ACC_NC][ACC_NC], MH[ACC_NCON][ACC_NC];
    int i, j, k, r, mode;
    for (j = 0; j < ACC_NC; j++) {                 /* forced response */
        double x[3] = {0.0, 0.0, 0.0};
        for (k = 0; k < ACC_NP; k++) {
            double u = (k == j || (j == ACC_NC - 1 && k >= ACC_NC - 1)) ? 1.0 : 0.0;
            model_step(x, u, 0.0, p);
            m->Gd[k][j] = x[0];  m->Gv[k][j] = x[1];
        }
    }
    for (i = 0; i < ACC_NC; i++)
        for (j = 0; j < ACC_NC; j++)
            D[i][j] = (i == j) ? 1.0 : ((i == j + 1) ? -1.0 : 0.0);
    for (i = 0; i < ACC_NCI; i++) m->ci[i] = (i + 1) * ACC_CSTEP - 1;
    memset(m->M, 0, sizeof(m->M));                 /* constraint matrix */
    for (i = 0; i < ACC_NC; i++) {
        m->M[i][i] = 1.0;
        m->M[ACC_NC + i][i] = -1.0;
        for (j = 0; j < ACC_NC; j++) {
            m->M[2 * ACC_NC + i][j] = D[i][j];
            m->M[3 * ACC_NC + i][j] = -D[i][j];
        }
    }
    for (i = 0; i < ACC_NCI; i++)
        for (j = 0; j < ACC_NC; j++) {
            m->M[4 * ACC_NC + i][j] = m->Gv[m->ci[i]][j];
            m->M[4 * ACC_NC + ACC_NCI + i][j] = -m->Gd[m->ci[i]][j];
        }
    for (mode = 0; mode < 2; mode++) {             /* Hessians, inverses, dual matrices */
        for (i = 0; i < ACC_NC; i++)
            for (j = 0; j < ACC_NC; j++) {
                double gg = 0.0, vv = 0.0, dd = 0.0;
                for (k = 0; k < ACC_NP; k++) {
                    gg += m->Gd[k][i] * m->Gd[k][j];
                    vv += m->Gv[k][i] * m->Gv[k][j];
                }
                for (k = 0; k < ACC_NC; k++) dd += D[k][i] * D[k][j];
                if (mode == 0)
                    H[i][j] = 2.0 * (p->w_e * gg + p->w_v * vv + (i == j ? p->w_u : 0.0) + p->w_du * dd);
                else
                    H[i][j] = 2.0 * (p->w_s * vv + (i == j ? p->w_u : 0.0) + p->w_du * dd);
            }
        invert(H, m->Hinv[mode], ACC_NC);
        for (r = 0; r < ACC_NCON; r++)
            for (j = 0; j < ACC_NC; j++) {
                double s = 0.0;
                for (k = 0; k < ACC_NC; k++) s += m->M[r][k] * m->Hinv[mode][k][j];
                MH[r][j] = s;
            }
        for (r = 0; r < ACC_NCON; r++)
            for (i = 0; i < ACC_NCON; i++) {
                double s = 0.0;
                for (k = 0; k < ACC_NC; k++) s += MH[r][k] * m->M[i][k];
                m->Kd[mode][r][i] = s;
            }
    }
    m->u_prev = 0.0;  m->a_hat = 0.0;
}

/* ------------------------------------------------------------ hildreth.m */
static int hildreth(double Kd[ACC_NCON][ACC_NCON], const double *dvec, double *lam,
                    const AccParams *p)
{
    int it, i, j, iters = 0;
    for (i = 0; i < ACC_NCON; i++) lam[i] = 0.0;
    for (it = 1; it <= p->hild_iter; it++) {
        double lam_old[ACC_NCON], ch = 0.0;
        memcpy(lam_old, lam, sizeof(lam_old));
        for (i = 0; i < ACC_NCON; i++) {
            double s = 0.0, w;
            for (j = 0; j < ACC_NCON; j++) s += Kd[i][j] * lam[j];
            w = -(dvec[i] + s - Kd[i][i] * lam[i]) / Kd[i][i];
            lam[i] = dmax(0.0, w);
        }
        iters = it;
        for (i = 0; i < ACC_NCON; i++) ch += (lam[i] - lam_old[i]) * (lam[i] - lam_old[i]);
        if (ch < p->hild_tol) break;
    }
    return iters;
}

/* ------------------------------------------------------------ mpc_step.m */
static double mpc_step(AccMpc *m, int spacing, double d, double v, double vL,
                       const AccParams *p, int *iters_out)
{
    double dfree[ACC_NP], vfree[ACC_NP], f[ACC_NC], gam[ACC_NCON], U0[ACC_NC], U[ACC_NC];
    double viol[ACC_NCON], lam[ACC_NCON];
    double x[3], up = m->u_prev, u;
    int i, j, k, mode = spacing ? 0 : 1, any = 0, iters = 0;

    x[0] = d; x[1] = v; x[2] = m->a_hat;                 /* 1. free response */
    for (k = 0; k < ACC_NP; k++) { model_step(x, 0.0, vL, p); dfree[k] = x[0]; vfree[k] = x[1]; }

    for (j = 0; j < ACC_NC; j++) {                       /* 2. linear cost term */
        double s1 = 0.0, s2 = 0.0;
        if (spacing) {
            double d_des = p->d0 + p->T_h * dmin(dmax(vL, 0.0), p->v_set);
            for (k = 0; k < ACC_NP; k++) {
                double e = dmin(dfree[k] - d_des, p->e_cap);
                s1 += m->Gd[k][j] * e;
                s2 += m->Gv[k][j] * (vfree[k] - vL);
            }
            f[j] = p->w_e * s1 + p->w_v * s2;
        } else {
            for (k = 0; k < ACC_NP; k++) s2 += m->Gv[k][j] * (vfree[k] - p->v_set);
            f[j] = p->w_s * s2;
        }
        /* -w_du * D' * (up * e1): only element 0 of D'(e1) is non-zero (= 1) */
        if (j == 0) f[j] -= p->w_du * up;
        f[j] *= 2.0;
    }

    for (i = 0; i < ACC_NC; i++) {                       /* 3. constraint rhs */
        gam[i] = p->a_max;
        gam[ACC_NC + i] = -p->a_min;
        gam[2 * ACC_NC + i] = p->du_max + (i == 0 ? up : 0.0);
        gam[3 * ACC_NC + i] = p->du_max - (i == 0 ? up : 0.0);
    }
    for (i = 0; i < ACC_NCI; i++) {
        gam[4 * ACC_NC + i] = p->v_set + p->v_tol - vfree[m->ci[i]];
        gam[4 * ACC_NC + ACC_NCI + i] = spacing ? dfree[m->ci[i]] - p->d_min : 1e6;
    }

    for (i = 0; i < ACC_NC; i++) {                       /* 4. unconstrained optimum */
        double s = 0.0;
        for (j = 0; j < ACC_NC; j++) s += m->Hinv[mode][i][j] * f[j];
        U0[i] = -s;
    }
    for (i = 0; i < ACC_NCON; i++) {
        double s = 0.0;
        for (j = 0; j < ACC_NC; j++) s += m->M[i][j] * U0[j];
        viol[i] = s - gam[i];
        if (viol[i] > 0.0) any = 1;
    }
    if (any) {                                           /* Hildreth only if needed */
        double dvec[ACC_NCON], Ml[ACC_NC];
        for (i = 0; i < ACC_NCON; i++) dvec[i] = -viol[i];
        iters = hildreth(m->Kd[mode], dvec, lam, p);
        for (j = 0; j < ACC_NC; j++) {
            double s = 0.0;
            for (i = 0; i < ACC_NCON; i++) s += m->M[i][j] * lam[i];
            Ml[j] = s;
        }
        for (i = 0; i < ACC_NC; i++) {
            double s = 0.0;
            for (j = 0; j < ACC_NC; j++) s += m->Hinv[mode][i][j] * Ml[j];
            U[i] = U0[i] - s;
        }
    } else {
        for (i = 0; i < ACC_NC; i++) U[i] = U0[i];
    }

    u = dmin(p->a_max, dmax(p->a_min, U[0]));             /* 5. first move only */
    m->u_prev = u;
    m->a_hat += p->Ts / p->tau * (u - m->a_hat);
    *iters_out = iters;
    return u;
}

/* ------------------------------------------------------------ pid_step.m */
static double pid_step(AccPid *c, int valid, double d, double vr, double v, const AccParams *p)
{
    double u_speed = p->Kp_v * (p->v_set - v) + p->Ki_v * c->Iv, u_space, u_raw, u, e;
    int spacing_active;
    if (valid) {
        e = d - (p->d0 + p->T_h * v);
        u_space = p->Kp_s * e + p->Kd_s * vr + p->Ki_s * c->Ie;
        u_raw = dmin(u_speed, u_space);
        spacing_active = u_space < u_speed;
    } else {
        e = 0.0; u_raw = u_speed; spacing_active = 0;
    }
    u = dmin(p->a_max, dmax(p->a_min, u_raw));
    u = dmin(c->u_prev + p->du_max, dmax(c->u_prev - p->du_max, u));
    if (u == u_raw) {
        if (spacing_active) c->Ie += e * p->Ts;
        else c->Iv += (p->v_set - v) * p->Ts;
    }
    c->u_prev = u;
    return u;
}

/* ------------------------------------------------------------ public API */
void acc_init(AccController *c, int use_mpc)
{
    acc_default_params(&c->p);
    kalman_init(&c->kf, &c->p);
    if (use_mpc) mpc_init(&c->mpc, &c->p);
    c->pid.Ie = 0.0; c->pid.Iv = 0.0; c->pid.u_prev = 0.0;
    c->spacing = 0;
    c->use_mpc = use_mpc;
}

void acc_step(AccController *c, int det, double zR, double zV,
              double v_meas, double a_meas, AccOutput *out)
{
    kalman_step(&c->kf, det, zR, zV, a_meas, &c->p);
    out->d_hat = c->kf.x[0];
    out->vr_hat = c->kf.x[1];
    out->iters = 0;
    if (c->use_mpc) {
        c->spacing = mode_logic(c->kf.valid, out->d_hat, out->vr_hat, v_meas, c->spacing, &c->p);
        out->u = mpc_step(&c->mpc, c->spacing, out->d_hat, v_meas, v_meas + out->vr_hat,
                          &c->p, &out->iters);
        out->mode = c->spacing;
    } else {
        out->u = pid_step(&c->pid, c->kf.valid, out->d_hat, out->vr_hat, v_meas, &c->p);
        out->mode = c->kf.valid;
    }
}
