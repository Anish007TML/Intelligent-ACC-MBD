function S = scenario_step(S, t, dt)
%SCENARIO_STEP  Move the lead vehicle and the cut-in vehicle forward by dt.
%   Lead speed profile:  15 m/s until 40 s, brakes at -3 m/s^2 to 5 m/s,
%                        accelerates at +1.5 m/s^2 to 25 m/s from 55 s.
%   Cut-in vehicle:      appears 20 m ahead of the ego car at 70 s, 16 m/s.

if t < 40
    v_tgt = 15;
elseif t < 55
    v_tgt = 5;
else
    v_tgt = 25;
end
if S.vL > v_tgt + 1e-9
    aL = -3.0;
elseif S.vL < v_tgt - 1e-9
    aL = 1.5;
else
    aL = 0;
end
vnew = S.vL + aL*dt;
if (aL < 0 && vnew < v_tgt) || (aL > 0 && vnew > v_tgt)
    vnew = v_tgt;
end
S.xL = S.xL + 0.5*(S.vL + vnew)*dt;
S.vL = vnew;
if S.cut_active
    S.xC = S.xC + S.vC*dt;
end
end
