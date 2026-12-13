function Pw = range_doppler_map(X, P)
%RANGE_DOPPLER_MAP  2D FFT processing of one radar frame.
%   1) Hann window + FFT down each chirp (fast time)  -> range bins (1 m each)
%   2) Hann window + FFT across chirps (slow time)    -> Doppler (velocity) bins
%   Returns the power map |RD|^2, size Ns x Nc, Doppler centred with fftshift.

w_r = hann_sym(P.Ns);                 % column window for range
w_d = hann_sym(P.Nc).';               % row window for Doppler
RD  = fft(X .* w_r, [], 1);           % range FFT
RD  = fftshift(fft(RD .* w_d, [], 2), 2);   % Doppler FFT, zero velocity in the middle
Pw  = abs(RD).^2;
end

function w = hann_sym(N)
% Symmetric Hann window (same as hann(N) in the Signal Processing Toolbox).
w = 0.5 * (1 - cos(2*pi*(0:N-1).' / (N-1)));
end
