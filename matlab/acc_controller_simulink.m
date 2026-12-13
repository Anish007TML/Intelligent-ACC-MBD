function [u, d_hat, vr_hat, mode] = acc_controller_simulink(det, zR, zV, v_meas, a_meas)
%#codegen
%ACC_CONTROLLER_SIMULINK  Entry point for a Simulink MATLAB Function block.
%   Inputs (every 50 ms): radar detection flag, radar range and relative velocity,
%   ego speed and ego acceleration.  Output: acceleration command + estimates.
%   Keeps the Kalman filter, mode and MPC state in persistent variables, so the
%   block behaves exactly like the MATLAB loop in run_sim.m.
%   Set the block's sample time to 0.05 s.

persistent P K Mc spacing
if isempty(P)
    P  = acc_params();
    K  = kalman_init(P);
    Mc = mpc_init(P);
    spacing = false;
end

K = kalman_step(K, logical(det), zR, zV, a_meas, P);
d_hat  = K.x(1);
vr_hat = K.x(2);
spacing = mode_logic(K.valid, d_hat, vr_hat, v_meas, spacing, P);
[u, Mc] = mpc_step(Mc, spacing, d_hat, v_meas, v_meas + vr_hat, P);
mode = double(spacing);
end
