function Mc = mpc_init(P)
%MPC_INIT  Build everything in the MPC that does not change from step to step.
%
%   Prediction over Np steps is   Y = free response + G * U
%   where U = [u(0) ... u(Ncu-1)] are the moves we optimise (last move held).
%   G (the "forced response") depends only on the model, so it is computed once
%   here by simulating a unit pulse on each decision variable.
%
%   Cost (spacing mode):  sum w_e*e^2 + w_v*(v - vL)^2 + w_u*u^2 + w_du*du^2
%   Cost (speed mode):    sum w_s*(v - v_set)^2       + w_u*u^2 + w_du*du^2
%   -> QP:  min 1/2 U'HU + f'U   s.t.  M U <= gamma
%   H and M are constant per mode, so inv(H) and M*inv(H)*M' are precomputed.

Np = P.Np; Nc = P.Ncu;
Gd = zeros(Np, Nc);  Gv = zeros(Np, Nc);
for j = 1:Nc
    x = zeros(3, 1);
    for k = 1:Np
        u = double(k == j || (j == Nc && k >= Nc));   % unit pulse; last move held
        x = mpc_model_step(x, u, 0, P);
        Gd(k, j) = x(1);
        Gv(k, j) = x(2);
    end
end
D  = eye(Nc) - diag(ones(Nc-1, 1), -1);     % U(j) - U(j-1)
Ge = Gd;                                    % spacing error sensitivity
I  = eye(Nc);

H_sp  = 2 * (P.w_e*(Ge.'*Ge) + P.w_v*(Gv.'*Gv) + P.w_u*I + P.w_du*(D.'*D));
H_spd = 2 * (P.w_s*(Gv.'*Gv) + P.w_u*I + P.w_du*(D.'*D));

ci = (P.con_step:P.con_step:Np).';          % constrained prediction steps
% Constraint rows:  u <= a_max | -u <= -a_min | du <= du_max | -du <= du_max
%                   v <= v_set + v_tol | -d <= -d_min
M  = [I; -I; D; -D; Gv(ci, :); -Gd(ci, :)];

Mc.Gd = Gd; Mc.Gv = Gv; Mc.Ge = Ge; Mc.D = D; Mc.ci = ci; Mc.M = M;
Mc.Hinv_sp  = inv(H_sp);
Mc.Hinv_spd = inv(H_spd);
Mc.Kd_sp  = M * Mc.Hinv_sp  * M.';
Mc.Kd_spd = M * Mc.Hinv_spd * M.';
Mc.u_prev = 0;        % last applied command
Mc.a_hat  = 0;        % actuator state from the internal first-order model
end
