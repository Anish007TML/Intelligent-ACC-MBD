function spacing = mode_logic(valid, d, vr, v, spacing_prev, P)
%MODE_LOGIC  Decide between SPEED mode (cruise at set speed) and SPACING mode
%            (follow the vehicle ahead at the 1.5 s time headway).
%
%   Spacing mode engages when the target is close enough that we must react:
%       d < d_des + closing_speed^2/(2*a_comf) + margin
%   i.e. desired gap + the distance needed to match speeds with comfortable
%   braking + a margin. It releases with 15 m of hysteresis so it does not chatter.
%   A target that is faster than the set speed and not too close is ignored.

if ~valid
    spacing = false;
    return
end
d_des = P.d0 + P.T_h * v;
if v + vr > P.v_set + P.v_tol && d > d_des
    spacing = false;            % lead is faster than our set speed: just cruise
    return
end
closing = max(0, -vr);
d_on = d_des + closing^2 / (2 * P.a_comf) + P.d_margin;
if spacing_prev
    spacing = d < d_on + P.d_hyst;
else
    spacing = d < d_on;
end
end
