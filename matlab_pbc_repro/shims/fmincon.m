function [x, fval, exitflag] = fmincon(fun, x0, ~, ~, ~, ~, lb, ub, ~, opts) %#ok<INUSD>
%FMINCON  Minimal bound-constrained stand-in used only when the Optimization
%  Toolbox is not installed. Only the call pattern of ir2lowpass is supported
%  (box bounds, no linear/nonlinear constraints). Bounds are enforced with a
%  sine transform and the problem is solved with fminsearch.
%
%  Multi-start: a single fminsearch from x0 fell into a resonant local optimum
%  (Q ~ 9, fc = 100 Hz, 10-15x larger error) for the 8331A directivity at
%  off-axis angles >= 120 deg, which wrongly made rear origins look bad
%  (see exp_shelf_fit.m). We now start from x0 and from a fixed 5x5x5 grid
%  inside the bounds (log-spaced where the bounds are all positive), refine the
%  best 5 starts, and return the best result.
%  无 Optimization Toolbox 时的替身：盒约束 + 多起点 fminsearch。
%  单起点在 >=120° 离轴角会陷入共振型局部最优，已改为多起点。
lb = lb(:).'; ub = ub(:).'; x0 = x0(:).';
span = ub - lb;
clampIn = @(x) min(max(x, lb + 1e-6*span), ub - 1e-6*span);
toX = @(z) lb + span .* (sin(z) + 1) / 2;
toZ = @(x) asin(2*(clampIn(x) - lb)./span - 1);
g = @(z) fun(toX(z));

% candidate starts
n = 5; axes = cell(1, numel(lb));
for k = 1:numel(lb)
    if lb(k) > 0
        axes{k} = exp(linspace(log(lb(k)), log(ub(k)), n + 2));
    else
        axes{k} = linspace(lb(k), ub(k), n + 2);
    end
    axes{k} = axes{k}(2:end-1);
end
[A, B, C] = ndgrid(axes{1}, axes{2}, axes{3});
starts = [x0; A(:) B(:) C(:)];
f0 = zeros(size(starts, 1), 1);
for i = 1:size(starts, 1); f0(i) = fun(clampIn(starts(i, :))); end
[~, order] = sort(f0);
o = optimset('Display', 'off', 'MaxFunEvals', 3000, 'MaxIter', 3000, 'TolX', 1e-6, 'TolFun', 1e-6);
fval = inf; x = x0; exitflag = 0;
for i = unique([1; order(1:min(5, end))]).'
    [z, fv, ef] = fminsearch(g, toZ(starts(i, :)), o);
    if fv < fval; fval = fv; x = toX(z); exitflag = ef; end
end
end
