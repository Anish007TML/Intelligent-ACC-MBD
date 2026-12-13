function K = kalman_step(K, det, zR, zV, a_ego, P)
%KALMAN_STEP  One predict + update cycle of the lead-vehicle tracker.
%   det    : radar detection flag this frame
%   zR, zV : measured range [m] and relative velocity [m/s]
%   a_ego  : measured ego acceleration (known input to the model) [m/s^2]

if K.valid
    % ---- predict
    K.x  = K.F * K.x + K.G * a_ego;
    K.Pk = K.F * K.Pk * K.F.' + K.Q;
end

if det
    z = [zR; zV];
    if ~K.valid || abs(zR - K.x(1)) > P.gate
        % ---- new track: first detection, or the range jumped (e.g. a car cut in)
        K.x  = z;
        K.Pk = K.R;
        K.valid = true;
    else
        % ---- update (H = identity)
        S    = K.Pk + K.R;              % innovation covariance
        Kg   = K.Pk / S;                % Kalman gain = P * inv(S)
        K.x  = K.x + Kg * (z - K.x);
        K.Pk = (eye(2) - Kg) * K.Pk;
    end
    K.miss = 0;
elseif K.valid
    % ---- no detection: coast on the prediction, drop the track after max_miss frames
    K.miss = K.miss + 1;
    if K.miss > P.max_miss
        K.valid = false;
    end
end
end
