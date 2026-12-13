function x = mpc_model_step(x, u, vL, P)
%MPC_MODEL_STEP  Discrete-time longitudinal model used inside the MPC (Ts = 50 ms).
%   x  = [gap d; ego speed v; ego acceleration a]
%   u  = commanded acceleration, vL = lead speed (assumed constant over the horizon)
%
%   d(k+1) = d + Ts*(vL - v) - Ts^2/2 * a
%   v(k+1) = v + Ts*a
%   a(k+1) = a + Ts/tau * (u - a)        first-order actuator lag

Ts = P.Ts; tau = P.tau;
d = x(1); v = x(2); a = x(3);
x = [d + Ts*(vL - v) - 0.5*Ts^2*a;
     v + Ts*a;
     a + Ts/tau*(u - a)];
end
