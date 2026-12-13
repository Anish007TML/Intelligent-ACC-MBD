function [u, Mc, iters] = mpc_step(Mc, spacing_mode, d, v, vL, P)
%MPC_STEP  One step of the constrained MPC.
%   spacing_mode : true = follow the lead, false = cruise at set speed
%   d, v, vL     : estimated gap, ego speed, lead speed
%   u            : acceleration command for this 50 ms step [m/s^2]

Np = P.Np; Nc = P.Ncu;
a = Mc.a_hat;                         % actuator state (internal model)

% ---- 1. free response: what happens over 3 s if we command zero from now on
dfree = zeros(Np, 1); vfree = zeros(Np, 1);
x = [d; v; a];
for k = 1:Np
    x = mpc_model_step(x, 0, vL, P);
    dfree(k) = x(1); vfree(k) = x(2);
end

% ---- 2. linear term of the cost for the active mode
up = Mc.u_prev;
e1 = zeros(Nc, 1); e1(1) = 1;
if spacing_mode
    d_des = P.d0 + P.T_h * min(max(vL, 0), P.v_set);   % desired gap at the lead's speed
    efree = min(dfree - d_des, P.e_cap);               % far-away gap errors are capped
    f = 2 * (P.w_e*(Mc.Ge.'*efree) + P.w_v*(Mc.Gv.'*(vfree - vL)) - P.w_du*(Mc.D.'*(up*e1)));
    Hinv = Mc.Hinv_sp;  Kd = Mc.Kd_sp;
    dmin_rhs = dfree(Mc.ci) - P.d_min;                 % keep gap >= d_min
else
    f = 2 * (P.w_s*(Mc.Gv.'*(vfree - P.v_set)) - P.w_du*(Mc.D.'*(up*e1)));
    Hinv = Mc.Hinv_spd; Kd = Mc.Kd_spd;
    dmin_rhs = 1e6 * ones(numel(Mc.ci), 1);            % gap constraint switched off
end

% ---- 3. constraint right-hand side  (M U <= gamma)
gam = [P.a_max*ones(Nc,1); -P.a_min*ones(Nc,1); ...
       P.du_max + up*e1;   P.du_max - up*e1; ...
       P.v_set + P.v_tol - vfree(Mc.ci); dmin_rhs];

% ---- 4. solve: unconstrained optimum first, Hildreth only if a constraint is violated
U0 = -Hinv * f;
viol = Mc.M * U0 - gam;
iters = 0;
if any(viol > 0)
    [lam, iters] = hildreth(Kd, -viol, P);      % dvec = gamma - M*U0 = -viol
    U = U0 - Hinv * (Mc.M.' * lam);
else
    U = U0;
end

% ---- 5. apply only the first move (receding horizon)
u = min(P.a_max, max(P.a_min, U(1)));
Mc.u_prev = u;
Mc.a_hat  = Mc.a_hat + P.Ts/P.tau * (u - Mc.a_hat);
end
