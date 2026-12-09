function m = loc_metrics(srir_test, srir_ref, fs)
%LOC_METRICS  Candidate "localisation difference" measures (Tom's exact
%  definition is unknown). All use the plane-wave decomposition settings of
%  the LAC/Tom scripts (sphPWDmap, kappa 40, first 0.3 s).
%   peaks7  : mean great-circle error (deg) of the 7 strongest PWD peaks,
%             optimally matched test<->ref (3 kHz HP, 2 deg grid, get_pwd)
%   ds      : great-circle error (deg) between the strongest peaks
%   map     : mean |dB difference| of the max-normalised PWD maps (floor -30 dB)
%   horiz7  : mean |azimuth error| (deg) of the 7 matched peaks of the
%             horizontal DoA plot (plot_doa_horiz: 2 kHz HP, 2 deg azimuth grid)
[Pt, dt] = pwd_peaks(srir_test, fs, 3000, 2, 2, false);
[Pr, dr] = pwd_peaks(srir_ref,  fs, 3000, 2, 2, false);
A = gc_deg(dt, dr);
m.peaks7 = matched_mean(A);
m.ds     = A(1, 1);
Lt = max(10*log10(Pt / max(Pt)), -30);  Lr = max(10*log10(Pr / max(Pr)), -30);
m.map    = mean(abs(Lt - Lr));
[~, ht] = pwd_peaks(srir_test, fs, 2000, 2, 90, true);
[~, hr] = pwd_peaks(srir_ref,  fs, 2000, 2, 90, true);
Ah = abs(mod(ht(:,1) - hr(:,1).' + 180, 360) - 180);
m.horiz7 = matched_mean(Ah);
end

function [P, d] = pwd_peaks(srir, fs, fhp, resAz, resEl, dropPoles)
order = sqrt(size(srir, 2)) - 1;
nSrc = 7; kappa = 40;
numSamps = min(round(fs*0.3), size(srir, 1));
grid_dirs = grid2dirs(resAz, resEl, 0, 0);
if dropPoles; grid_dirs = grid_dirs(2:end-1, :); end
[~, filtHi, ~] = ambisonic_crossover(fhp, fs);
Y = filter(filtHi, 1, srir(1:numSamps, :));
C = (Y' * Y) + eye((order+1)^2) / (4*pi);
[P, est] = sphPWDmap_compat(C, grid_dirs, nSrc, kappa);
d = est * 180/pi;    % [az el] deg, strongest first
end

function A = gc_deg(a, b)
va = [cosd(a(:,2)).*cosd(a(:,1)), cosd(a(:,2)).*sind(a(:,1)), sind(a(:,2))];
vb = [cosd(b(:,2)).*cosd(b(:,1)), cosd(b(:,2)).*sind(b(:,1)), sind(b(:,2))];
A = acosd(max(min(va * vb.', 1), -1));
end

function v = matched_mean(A)
M = matchpairs(A, 1e6);
v = mean(A(sub2ind(size(A), M(:,1), M(:,2))));
end
