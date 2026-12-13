function ok = verify_c_vs_matlab(results_dir)
%VERIFY_C_VS_MATLAB  Back-to-back (software-in-the-loop) test of the C controller.
%   The C program reads the same recorded inputs as the MATLAB controller and
%   must produce the same command, estimates and mode at every step.
%
%   Before running: build the C code (see c/README section in the main README)
%       gcc -O2 -std=c99 -o acc_sil acc_controller.c main.c -lm
%       ./acc_sil MPC ../results/test_vectors_mpc.csv ../results/c_output_mpc.csv
%       ./acc_sil PID ../results/test_vectors_pid.csv ../results/c_output_pid.csv

if nargin < 1, results_dir = fullfile('..', 'results'); end
tol = 1e-9;
ok = true;
for ctrl = {'mpc', 'pid'}
    c = ctrl{1};
    ref = readmatrix(fullfile(results_dir, ['test_vectors_' c '.csv']));
    out = readmatrix(fullfile(results_dir, ['c_output_' c '.csv']));
    % ref: t,det,zR,zV,v_meas,a_meas,u,dhat,vrhat,mode   out: t,u,dhat,vrhat,mode
    err_u  = max(abs(ref(:,7) - out(:,2)));
    err_d  = max(abs(ref(:,8) - out(:,3)));
    err_vr = max(abs(ref(:,9) - out(:,4)));
    mode_mismatch = sum(ref(:,10) ~= out(:,5));
    pass = err_u < tol && err_d < tol && err_vr < tol && mode_mismatch == 0;
    fprintf('%s: max|du| = %.2e  max|dd| = %.2e  max|dvr| = %.2e  mode mismatches = %d  -> %s\n', ...
        upper(c), err_u, err_d, err_vr, mode_mismatch, ternary(pass, 'PASS', 'FAIL'));
    ok = ok && pass;
end
end

function s = ternary(c, a, b)
if c, s = a; else, s = b; end
end
