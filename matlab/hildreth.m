function [lam, iters] = hildreth(Kd, dvec, P)
%HILDRETH  Hildreth's quadratic programming procedure (dual coordinate ascent).
%   Solves the dual of   min 1/2 U'HU + f'U  s.t. M U <= gamma
%   with Kd = M*inv(H)*M' and dvec = gamma + M*inv(H)*f.
%   Each Lagrange multiplier is updated in turn and clipped at zero.
%   Simple, needs no toolbox, has a bounded run time and ports directly to C
%   (method from L. Wang, "Model Predictive Control System Design and
%   Implementation Using MATLAB", Springer 2009).

n = numel(dvec);
lam = zeros(n, 1);
iters = 0;
for it = 1:P.hild_iter
    lam_old = lam;
    for i = 1:n
        w = -(dvec(i) + Kd(i, :) * lam - Kd(i, i) * lam(i)) / Kd(i, i);
        lam(i) = max(0, w);
    end
    iters = it;
    if sum((lam - lam_old).^2) < P.hild_tol
        break
    end
end
end
