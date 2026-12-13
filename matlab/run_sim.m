function [L, rd_snapshot] = run_sim(controller, P, seed, T_end, snapshot_t)
%RUN_SIM  Closed-loop simulation of the full ACC chain.
%   controller : 'MPC' or 'PID'
%   Every 50 ms:  radar frame -> 2D FFT -> detection -> Kalman filter
%                 -> mode logic -> controller -> vehicle (10 sub-steps of 5 ms)
%   L          : struct of logged signals (one value per 50 ms step)

if nargin < 3, seed = 1; end
if nargin < 4, T_end = 85; end
if nargin < 5, snapshot_t = -1; end
rng(seed);

Ts = P.Ts; nsub = 10; dt = Ts/nsub;
N  = round(T_end/Ts);
ego = struct('x', 0, 'v', 20, 'a', 0);
S   = struct('xL', 180, 'vL', 15, 'cut_active', false, 'xC', 0, 'vC', 16);
K   = kalman_init(P);
if strcmp(controller, 'MPC'), Mc = mpc_init(P); else, C = pid_init(); end
spacing = false;
a_meas  = 0;
rd_snapshot = [];

names = {'t','v','a','u','gap_true','vrel_true','det','zR','zV','dhat','vrhat', ...
         'valid','vL_true','mode','iters','a_meas','v_meas'};
for i = 1:numel(names), L.(names{i}) = zeros(N, 1); end

for k = 1:N
    t = (k-1)*Ts;
    if ~S.cut_active && t >= 70
        S.cut_active = true;
        S.xC = ego.x + 20;                       % a car cuts in 20 m ahead
    end

    % ---- truth: targets in the lane
    tg = [S.xL - ego.x, S.vL - ego.v];
    if S.cut_active
        tg = [tg; S.xC - ego.x, S.vC - ego.v]; %#ok<AGROW>
    end
    [~, ix]   = min(tg(:, 1));
    gap_true  = tg(ix, 1);
    vrel_true = tg(ix, 2);
    vis = tg(tg(:, 1) <= 200, :);

    % ---- radar: frame -> 2D FFT -> nearest target
    X  = radar_frame(vis, P);
    Pw = range_doppler_map(X, P);
    if abs(t - snapshot_t) < 1e-6, rd_snapshot = Pw; end
    [det, zR, zV] = radar_detect(Pw, P);

    % ---- ego sensors (wheel speed with small noise)
    v_meas = ego.v + 0.05*randn;

    % ---- estimation
    K = kalman_step(K, det, zR, zV, a_meas, P);
    dhat = K.x(1); vrhat = K.x(2);

    % ---- control
    iters = 0;
    if strcmp(controller, 'MPC')
        spacing = mode_logic(K.valid, dhat, vrhat, v_meas, spacing, P);
        [u, Mc, iters] = mpc_step(Mc, spacing, dhat, v_meas, v_meas + vrhat, P);
        mode = double(spacing);
    else
        [u, C] = pid_step(C, K.valid, dhat, vrhat, v_meas, P);
        mode = double(K.valid);
    end

    % ---- log
    L.t(k) = t; L.v(k) = ego.v; L.a(k) = ego.a; L.u(k) = u;
    L.gap_true(k) = gap_true; L.vrel_true(k) = vrel_true;
    L.det(k) = det; L.zR(k) = zR; L.zV(k) = zV;
    L.dhat(k) = dhat; L.vrhat(k) = vrhat; L.valid(k) = K.valid;
    L.vL_true(k) = vrel_true + ego.v; L.mode(k) = mode; L.iters(k) = iters;
    L.a_meas(k) = a_meas; L.v_meas(k) = v_meas;

    % ---- vehicle: command held for 50 ms, dynamics integrated in 5 ms steps
    v_start = ego.v;
    for s = 0:nsub-1
        tt = t + s*dt;
        ego.a = ego.a + dt/P.tau*(u - ego.a);                 % actuator lag
        acc_total = ego.a + road_grade_accel(tt);            % + unknown disturbance
        vnew = max(0, ego.v + acc_total*dt);
        ego.x = ego.x + 0.5*(ego.v + vnew)*dt;
        ego.v = vnew;
        S = scenario_step(S, tt, dt);
    end
    a_meas = (ego.v - v_start)/Ts + 0.05*randn;              % IMU-like measurement
end
end
