function [det, R, v] = radar_detect(Pw, P)
%RADAR_DETECT  Find the nearest target in a range-Doppler power map.
%   det : true if a target was found
%   R   : range [m]  (with parabolic sub-bin interpolation)
%   v   : relative velocity [m/s]  (positive = target moving away)
%
%   Steps
%   1) Range profile = strongest Doppler cell in each range bin.
%   2) Threshold = max( 25 x median power (noise floor, CA-CFAR style),
%                       strongest peak - 25 dB (to reject window sidelobes) ).
%   3) First local peak above the threshold = nearest in-lane target.
%   4) Parabolic interpolation around the peak for sub-bin accuracy.

dR    = P.c / (2 * P.B);                  % range bin size = 1 m
v_res = P.lam / (2 * P.Nc * P.Tc);        % velocity bin size ~ 0.6 m/s
k_max = floor(P.R_det_max / dR);          % last range bin to search (0-based)

rp    = max(Pw, [], 2);                   % range profile
noise = median(Pw(:));
thr   = max(noise * P.cfar_factor, max(rp(3:k_max+1)) * 10^(P.rel_thresh_db/10));

det = false; R = 0; v = 0;
for k0 = 2:k_max                          % k0 is the 0-based range bin
    i = k0 + 1;                           % MATLAB index
    if rp(i) > thr && rp(i) >= rp(i-1) && rp(i) >= rp(i+1)
        [~, jj] = max(Pw(i, :));          % Doppler bin of this target
        j0 = jj - 1;
        dk = parabolic(rp(i-1), rp(i), rp(i+1));
        jm = mod(j0 - 1, P.Nc) + 1;
        jp = mod(j0 + 1, P.Nc) + 1;
        dj = parabolic(Pw(i, jm), Pw(i, jj), Pw(i, jp));
        R  = (k0 + dk) * dR;
        v  = (j0 + dj - P.Nc/2) * v_res;
        det = true;
        return
    end
end
end

function d = parabolic(pm, p0, pp)
% Peak offset (in bins) of a parabola through three log-power points.
a = log(pm); b = log(p0); c = log(pp);
den = a - 2*b + c;
if den == 0
    d = 0;
else
    d = 0.5 * (a - c) / den;
end
end
