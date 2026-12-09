function [P_pwd, est_dirs, est_dirs_P] = sphPWDmap(sphCOV, grid_dirs, nSrc, kappa)
%SPHPWDMAP  PWD power map with peak picking, in the 4-argument / 3-output
%  form used by Tom's code (Politis' Spherical-Array-Processing, extended
%  with a von-Mises peak mask of concentration kappa and peak powers).
%  The current upstream function only has 2 outputs, which breaks
%  extrapolate_srir_180526; this shim restores the older interface.
%  Tom 代码需要 4 参数/3 输出版本的 sphPWDmap；此替身恢复该接口。
if nargin < 4 || isempty(kappa); kappa = 40; end
order = sqrt(size(sphCOV, 1)) - 1;
Y = getSH(order, [grid_dirs(:,1) pi/2 - grid_dirs(:,2)], 'real');   % nGrid x nSH
W = 4*pi/(order+1)^2 * Y;
P_pwd = real(sum((W * sphCOV) .* conj(W), 2));
if nargout < 2 || nargin < 3; return; end
xyz = unitSph2cart(grid_dirs);
P_left = P_pwd;
est_dirs = zeros(nSrc, 2);  est_dirs_P = zeros(nSrc, 1);
for k = 1:nSrc
    [~, ip] = max(P_left);
    est_dirs(k, :) = grid_dirs(ip, :);
    est_dirs_P(k) = P_pwd(ip);
    vm = kappa / (2*pi*exp(kappa) - exp(-kappa)) * exp(kappa * xyz * xyz(ip, :).');
    P_left = P_left ./ (1e-5 + vm);
end
end
