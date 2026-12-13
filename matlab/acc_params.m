function P = acc_params()
%ACC_PARAMS  All tunable numbers of the Adaptive Cruise Control project in one place.
%   Every other file reads its numbers from this struct, so the design can be
%   explained (and changed) from a single page.

%% Timing and driver settings (from the resume: 50 ms, 20 m/s, 1.5 s)
P.Ts      = 0.05;     % controller / radar frame period [s]  (20 Hz)
P.v_set   = 20.0;     % driver set speed [m/s]  (72 km/h)
P.T_h     = 1.5;      % time headway [s]
P.d0      = 5.0;      % standstill gap [m]
P.d_min   = 4.0;      % hard minimum gap constraint used by the MPC [m]

%% Vehicle / actuator
P.tau     = 0.5;      % powertrain + brake lag (first-order time constant) [s]
P.a_min   = -3.0;     % maximum braking [m/s^2]
P.a_max   = 2.0;      % maximum acceleration [m/s^2]
P.du_max  = 0.15;     % max change of command per step -> 3 m/s^3 jerk limit

%% 77 GHz FMCW radar (complex IQ sampling)
P.c       = 3e8;
P.fc      = 77e9;
P.lam     = P.c / P.fc;       % wavelength, about 3.9 mm
P.B       = 150e6;            % chirp bandwidth -> range resolution c/2B = 1 m
P.Ns      = 256;              % ADC samples per chirp
P.fs      = 10e6;             % ADC sample rate [Hz]
P.Tc      = P.Ns / P.fs;      % chirp duration 25.6 us
P.S       = P.B / P.Tc;       % chirp slope [Hz/s]
P.Nc      = 128;              % chirps per frame -> velocity resolution about 0.6 m/s
P.R_det_max     = 150.0;      % detection range limit [m]
P.noise_std     = 0.5;        % receiver noise per I and Q sample
P.n_scat        = 3;          % reflectors per car (bumper, plate, wheels)
P.scat_spacing  = 0.6;        % spacing of the reflectors along the car [m]
P.scat_vel_std  = 0.15;       % velocity spread of the reflectors [m/s]
P.R_ref         = 30.0;       % range where the echo amplitude is 1 (falls as 1/R^2)
P.rel_thresh_db = -25.0;      % ignore peaks 25 dB below the strongest (window sidelobes)
P.cfar_factor   = 25.0;       % detection threshold = 25 x median power (about 14 dB)

%% Kalman filter (state = [gap; relative speed])
P.sig_a    = 1.5;     % lead-vehicle acceleration uncertainty [m/s^2]
P.sig_R    = 0.4;     % radar range noise after interpolation [m]
P.sig_V    = 0.15;    % radar velocity noise after interpolation [m/s]
P.gate     = 8.0;     % innovation gate [m]; a bigger jump means a new target (cut-in)
P.max_miss = 5;       % frames without a detection before the track is dropped

%% Model Predictive Control
P.Np       = 60;      % prediction horizon: 60 steps = 3 s
P.Ncu      = 10;      % control horizon: 10 moves optimised, last one held
P.con_step = 5;       % state constraints checked every 5th step (12 points)
P.w_e      = 1.0;     % weight on spacing error
P.w_v      = 3.0;     % weight on relative speed
P.w_s      = 1.0;     % weight on speed error (speed mode)
P.w_u      = 0.5;     % weight on acceleration effort
P.w_du     = 30.0;    % weight on change of command (comfort / jerk)
P.v_tol    = 0.5;     % allowed overshoot above set speed inside the constraint [m/s]
P.a_comf   = 1.5;     % comfortable braking used by the mode switch [m/s^2]
P.d_margin = 10.0;    % extra gap before spacing mode engages [m]
P.d_hyst   = 15.0;    % hysteresis before returning to speed mode [m]
P.e_cap    = 8.0;     % cap on the positive spacing error the MPC sees [m]
P.hild_iter = 300;    % max iterations of the QP solver (bounded run time)
P.hild_tol  = 1e-9;   % QP solver convergence tolerance

%% PID baseline (for comparison)
P.Kp_s = 0.20;  P.Kd_s = 0.70;  P.Ki_s = 0.01;   % spacing loop
P.Kp_v = 0.50;  P.Ki_v = 0.05;                   % speed loop
end
