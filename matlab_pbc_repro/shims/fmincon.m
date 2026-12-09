function [x, fval, exitflag] = fmincon(fun, x0, ~, ~, ~, ~, lb, ub, ~, opts) %#ok<INUSD>
%FMINCON  Minimal bound-constrained stand-in used only when the Optimization
%  Toolbox is not installed. Only the call pattern of ir2lowpass is supported
%  (box bounds, no linear/nonlinear constraints). Bounds are enforced with a
%  sine transform and the problem is solved with fminsearch.
%  无 Optimization Toolbox 时的替身：只支持盒约束，用 sin 变换 + fminsearch。
lb = lb(:).'; ub = ub(:).'; x0 = x0(:).';
x0 = min(max(x0, lb + 1e-9*(ub-lb)), ub - 1e-9*(ub-lb));
toX = @(z) lb + (ub - lb) .* (sin(z) + 1) / 2;
z0  = asin(2*(x0 - lb)./(ub - lb) - 1);
o = optimset('Display', 'off', 'MaxFunEvals', 4000, 'MaxIter', 4000, 'TolX', 1e-6, 'TolFun', 1e-6);
[z, fval, exitflag] = fminsearch(@(z) fun(toX(z)), z0, o);
x = toX(z);
end
