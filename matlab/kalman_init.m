function K = kalman_init(P)
%KALMAN_INIT  Set up the 2-state Kalman filter that tracks the lead vehicle.
%   State x = [gap d; relative speed vr]   (vr = v_lead - v_ego)
%   Model   x(k+1) = F x(k) + G a_ego(k) + process noise
%           d  <- d + Ts*vr - Ts^2/2 * a_ego
%           vr <- vr - Ts*a_ego          (lead acceleration is the unknown "noise")
%   Measurement z = [radar range; radar relative velocity] = x + noise  (H = I)

Ts  = P.Ts;
K.F = [1 Ts; 0 1];
K.G = [-0.5*Ts^2; -Ts];
K.Q = P.sig_a^2 * [Ts^4/4, Ts^3/2; Ts^3/2, Ts^2];   % white-acceleration model
K.R = diag([P.sig_R^2, P.sig_V^2]);
K.x = [0; 0];
K.Pk = 10 * eye(2);
K.valid = false;      % true while a target is being tracked
K.miss  = 0;          % consecutive frames without a detection
end
