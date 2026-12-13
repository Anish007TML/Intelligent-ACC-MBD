function m = compute_metrics(L, P)
%COMPUTE_METRICS  Safety, comfort and tracking numbers for one simulation run.
t = L.t; gap = L.gap_true; v = L.v; a = L.a;
jerk = diff(a) / P.Ts;

follow = (t >= 47) & (t < 55);                      % steady following at 5 m/s
ss_err = gap(follow) - (P.d0 + P.T_h*v(follow));
grade  = (t >= 30) & (t < 38);                      % 5 % uphill disturbance

ttc = inf(size(gap));
closing = L.vrel_true < -0.1;
ttc(closing) = gap(closing) ./ -L.vrel_true(closing);
thw = gap ./ max(v, 0.1);

m.min_gap_m                  = min(gap);
m.min_time_gap_s             = min(thw(t > 10));
m.min_TTC_s                  = min(ttc);
m.max_decel_mps2             = min(a);
m.max_accel_mps2             = max(a);
m.max_speed_mps              = max(v);
m.rms_jerk_mps3              = sqrt(mean(jerk.^2));
m.spacing_err_rms_47_55s_m   = sqrt(mean(ss_err.^2));
m.max_spacing_err_on_grade_m = max(abs(gap(grade) - (P.d0 + P.T_h*v(grade))));
end
