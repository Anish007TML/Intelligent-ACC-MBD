function X = radar_frame(targets, P)
%RADAR_FRAME  Simulate one 77 GHz FMCW frame of beat (IF) samples.
%   targets : K x 2 matrix, each row [range_m, radial_velocity_mps]
%             (radial velocity = lead speed - ego speed, positive = moving away)
%   X       : Ns x Nc complex matrix (fast time down the rows, chirps across columns)
%
%   A car is modelled as P.n_scat reflectors (bumper, plate, wheels) spread around
%   its rear, each with a randomly fluctuating echo, which gives realistic noise.
%
%   For one reflector the beat signal is
%       x(n,m) = A * exp( j*2*pi*( fb*n/fs + fd*m*Tc ) + j*phi0 )
%   with beat frequency fb = 2*S*R/c  (gives range)
%   and  Doppler       fd = 2*v/lambda (gives velocity, phase change chirp to chirp).

n = (0:P.Ns-1).' / P.fs;      % fast-time sample instants (column)
m = 0:P.Nc-1;                 % chirp index (row)
X = zeros(P.Ns, P.Nc);
for i = 1:size(targets, 1)
    R  = targets(i, 1);
    vr = targets(i, 2);
    A  = min(1, (P.R_ref / R)^2);          % echo amplitude falls with range
    for s = 0:P.n_scat-1
        amp  = A * abs(randn + 1j*randn) / sqrt(2);      % fluctuating echo
        Rs   = R + P.scat_spacing * (s - 1);             % spread around the rear
        vs   = vr + P.scat_vel_std * randn;              % vibration / wheels
        fb   = 2 * P.S * Rs / P.c;                       % beat frequency [Hz]
        fd   = 2 * vs / P.lam;                           % Doppler frequency [Hz]
        phi0 = 2 * pi * rand;                            % unknown starting phase
        X = X + amp * exp(1j * (2*pi*(fb*n + fd*m*P.Tc) + phi0));
    end
end
X = X + P.noise_std * (randn(size(X)) + 1j*randn(size(X)));   % receiver noise
end
