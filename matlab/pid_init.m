function C = pid_init()
%PID_INIT  States of the PID baseline controller.
C.Ie = 0;        % integral of spacing error
C.Iv = 0;        % integral of speed error
C.u_prev = 0;    % last command (for the jerk limit)
end
