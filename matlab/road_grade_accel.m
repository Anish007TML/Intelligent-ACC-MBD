function a = road_grade_accel(t)
%ROAD_GRADE_ACCEL  Unmodelled disturbance: a 5 % uphill from 30 s to 38 s.
%   The controller does not know about it; it is used to test disturbance rejection.
if t >= 30 && t < 38
    a = -9.81 * 0.05;
else
    a = 0;
end
end
