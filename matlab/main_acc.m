%MAIN_ACC  Run the whole Adaptive Cruise Control project.
%   1) simulates the 85 s test scenario with the MPC and with the PID baseline
%   2) prints a comparison table
%   3) saves figures and C test vectors into ../results
%
%   Scenario (one drive, every event in the resume bullet):
%     0 s   ego at 20 m/s, slower car (15 m/s) 180 m ahead, out of radar range
%     ~6 s  radar picks it up at 150 m; ~25 s ACC switches to spacing mode
%     30-38 s  5 % uphill (unmodelled disturbance)
%     40 s  lead brakes hard at -3 m/s^2 down to 5 m/s
%     55 s  lead speeds up to 25 m/s, faster than our set speed -> back to cruise
%     70 s  a car cuts in 20 m ahead at 16 m/s

clear; clc; close all;
P = acc_params();
outdir = fullfile('..', 'results');
if ~exist(outdir, 'dir'), mkdir(outdir); end

fprintf('Running MPC ...\n');  tic; [LM, rd] = run_sim('MPC', P, 1, 85, 71); toc
fprintf('Running PID ...\n');  tic; LP = run_sim('PID', P, 1, 85);          toc

mM = compute_metrics(LM, P);
mP = compute_metrics(LP, P);
fn = fieldnames(mM);
fprintf('\n%-30s %10s %10s\n', 'Metric', 'MPC', 'PID');
for i = 1:numel(fn)
    fprintf('%-30s %10.3f %10.3f\n', fn{i}, mM.(fn{i}), mP.(fn{i}));
end

% Radar accuracy (raw measurement vs truth, and Kalman estimate vs truth)
ok = LM.det == 1 & LM.t > 10;
fprintf('\nRadar range error RMS  : %.3f m\n', sqrt(mean((LM.zR(ok) - LM.gap_true(ok)).^2)));
fprintf('Kalman range error RMS : %.3f m\n', sqrt(mean((LM.dhat(ok) - LM.gap_true(ok)).^2)));
fprintf('Max QP iterations      : %d\n', max(LM.iters));

plot_results(LM, LP, rd, P, outdir);
export_test_vectors(LM, fullfile(outdir, 'test_vectors_mpc.csv'));
export_test_vectors(LP, fullfile(outdir, 'test_vectors_pid.csv'));
save(fullfile(outdir, 'acc_results.mat'), 'LM', 'LP', 'mM', 'mP', 'P');
fprintf('\nFigures and test vectors saved in %s\n', outdir);
