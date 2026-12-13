function [u, C] = pid_step(C, valid, d, vr, v, P)
%PID_STEP  Classic two-loop ACC with PID control (baseline for comparison).
%   Speed loop  : u_speed = Kp_v*(v_set - v) + Ki_v*integral
%   Spacing loop: u_space = Kp_s*e + Kd_s*vr + Ki_s*integral,  e = d - (d0 + T_h*v)
%   Arbitration : u = min(u_speed, u_space)   -> the safer (lower) demand wins
%   Then: saturation, jerk (rate) limit, and conditional-integration anti-windup.

Ts = P.Ts;
u_speed = P.Kp_v*(P.v_set - v) + P.Ki_v*C.Iv;
if valid
    e = d - (P.d0 + P.T_h*v);
    u_space = P.Kp_s*e + P.Kd_s*vr + P.Ki_s*C.Ie;
    u_raw = min(u_speed, u_space);
    spacing_active = u_space < u_speed;
else
    e = 0;
    u_raw = u_speed;
    spacing_active = false;
end
u = min(P.a_max, max(P.a_min, u_raw));                            % saturation
u = min(C.u_prev + P.du_max, max(C.u_prev - P.du_max, u));         % jerk limit
saturated = (u ~= u_raw);
if ~saturated                                                     % anti-windup
    if spacing_active
        C.Ie = C.Ie + e*Ts;
    else
        C.Iv = C.Iv + (P.v_set - v)*Ts;
    end
end
C.u_prev = u;
end
