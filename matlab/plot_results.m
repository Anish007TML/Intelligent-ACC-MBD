function plot_results(LM, LP, rd, P, outdir)
%PLOT_RESULTS  Figures used in the README and in the interview.

if ~exist(outdir, 'dir'), mkdir(outdir); end
t = LM.t;

%% Figure 1: range-Doppler map at t = 71 s (lead car and cut-in car both visible)
if ~isempty(rd)
    f1 = figure('Name', 'Range-Doppler map', 'Color', 'w');
    dR = P.c/(2*P.B); v_res = P.lam/(2*P.Nc*P.Tc);
    rng_axis = (0:P.Ns-1)*dR;
    vel_axis = ((0:P.Nc-1) - P.Nc/2)*v_res;
    imagesc(vel_axis, rng_axis, 10*log10(rd / max(rd(:))));
    axis xy; ylim([0 100]); caxis([-60 0]); colorbar;
    xlabel('Relative velocity [m/s]'); ylabel('Range [m]');
    title('Range-Doppler map at t = 71 s: cut-in car (near) and lead car (far)');
    saveas(f1, fullfile(outdir, 'fig1_range_doppler.png'));
end

%% Figure 2: closed-loop results, MPC vs PID
f2 = figure('Name', 'ACC results', 'Color', 'w', 'Position', [100 100 900 900]);
subplot(4,1,1);
plot(t, LM.vL_true, 'k', t, LM.v, 'b', t, LP.v, 'r'); grid on;
ylabel('Speed [m/s]'); legend('Vehicle ahead', 'Ego (MPC)', 'Ego (PID)', 'Location', 'best');
title('Approach, follow, 5 % hill (30-38 s), hard braking (40 s), lead speeds off (55 s), cut-in (70 s)');
subplot(4,1,2);
plot(t, LM.gap_true, 'b', t, LP.gap_true, 'r', t, P.d0 + P.T_h*LM.v, 'b--'); grid on;
ylim([0 160]); ylabel('Gap [m]'); legend('MPC', 'PID', 'Desired (MPC)', 'Location', 'best');
subplot(4,1,3);
plot(t, LM.a, 'b', t, LP.a, 'r'); grid on; hold on;
yline(P.a_min, 'k:'); yline(P.a_max, 'k:');
ylabel('Accel [m/s^2]'); legend('MPC', 'PID', 'Location', 'best');
subplot(4,1,4);
stairs(t, LM.mode, 'b'); grid on; ylim([-0.2 1.2]);
ylabel('MPC mode'); yticks([0 1]); yticklabels({'Speed', 'Spacing'}); xlabel('Time [s]');
saveas(f2, fullfile(outdir, 'fig2_mpc_vs_pid.png'));

%% Figure 3: Kalman filter on the radar range
f3 = figure('Name', 'Kalman filter', 'Color', 'w');
w = (t >= 44) & (t < 54);
dz = LM.det == 1;
plot(t(w & dz), LM.zR(w & dz) - LM.gap_true(w & dz), '.', 'Color', [0.6 0.6 0.6]); hold on;
plot(t(w), LM.dhat(w) - LM.gap_true(w), 'b', 'LineWidth', 1.5); grid on;
ylabel('Range error [m]'); xlabel('Time [s]');
legend('Raw radar', 'Kalman estimate');
title('Range error: raw radar vs Kalman filter');
saveas(f3, fullfile(outdir, 'fig3_kalman.png'));
end
