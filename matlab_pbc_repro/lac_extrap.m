function srir_new = lac_extrap(srir_orig, fs, pos_src_orig, pos_list_orig, pos_src_tar, pos_list_tar, opt)
%LAC_EXTRAP  The LAC-25 extrapolation (FinalCode/srir_extrap_imgSrc_subspace_LAC.m)
%  as a plot-free function, so it can be run over many position pairs.
%  The algorithm lines are copied verbatim from the script; only plotting
%  and file output were removed.
%  LAC-25 外推算法的函数版（去掉画图与输出），算法行与脚本一致。
%
%  opt.beam      : false (paper LAC) | true (branch "beamforming-refined",
%                  utils/beam_filter.m on every window, incl. the DS)
%  opt.beta, opt.sigma : beam_filter parameters (default 0.8, 1.2)
%  opt.subspace  : true (paper) | false
%  opt.decomp    : {srir_direct, srir_resid} precomputed by lac_decomp (optional, speed only)
if nargin < 7; opt = struct(); end
if ~isfield(opt, 'beam');     opt.beam = false;     end
if ~isfield(opt, 'beta');     opt.beta = 0.8;       end
if ~isfield(opt, 'sigma');    opt.sigma = 1.2;      end
if ~isfield(opt, 'subspace'); opt.subspace = true;  end
if ~isfield(opt, 'dim_room'); opt.dim_room = [7.87 5.75 2.91]; end
if ~isfield(opt, 'ord');      opt.ord = 2;          end
dim_room = opt.dim_room;  ord_imgsrc = opt.ord;

delay_arrival_initial_samp     = 10;
arrival_dur_ms                 = 1;
delay_arrival_initial_samp_DS  = 50;
arrival_dur_ms_DS              = 4;

[delay_DS_orig_meas, ~, ~, ~] = findDirectSound(srir_orig(:,1));
ds_start_samp = delay_DS_orig_meas - 0.001*fs;
ds_end_samp   = ds_start_samp + 0.004*fs;
dir_DS_meas_orig = doa_iv(srir_orig(ds_start_samp:ds_end_samp, :));

if opt.subspace && isfield(opt, 'decomp') && ~isempty(opt.decomp)
    srir_direct = opt.decomp{1};  srir_resid = opt.decomp{2};   % precomputed (same as below)
elseif opt.subspace
    blockLenSmp = 32;  hopSizeSmp = blockLenSmp/8;  kappa = 2.5;
    numBlocksGsvSumAvg       = 32;
    residualEstimateLengthMs = 20;
    decompositionTimeLimitMs = 100;
    numBlocksSmoothThresh    = 1;
    [srir_direct, srir_resid, ~, ~, ~, ~, ~] = ...
        srirSubspaceDecomp(srir_orig, fs, blockLenSmp, hopSizeSmp, kappa, ...
            numBlocksGsvSumAvg, residualEstimateLengthMs, ...
            decompositionTimeLimitMs, numBlocksSmoothThresh);
end

[dist_imgsrc_orig, delay_imgsrc_orig, dir_imgsrc_orig, ...
 dist_DS_imgsrc_orig, delay_DS_imgsrc_orig, dir_DS_imgsrc_orig] = ...
    imgsrc_calculate(pos_list_orig, pos_src_orig, ord_imgsrc, dim_room, fs);
[dist_imgsrc_tar, delay_imgsrc_tar, dir_imgsrc_tar, ...
 dist_DS_imgsrc_tar, delay_DS_imgsrc_tar, dir_DS_imgsrc_tar] = ...
    imgsrc_calculate(pos_list_tar, pos_src_tar, ord_imgsrc, dim_room, fs);

[~, idx] = sort(mean([dist_imgsrc_orig; dist_imgsrc_tar]));
if ord_imgsrc > 1
    idx = idx(2:end);
end
dist_imgsrc_orig  = dist_imgsrc_orig(idx);
delay_imgsrc_orig = delay_imgsrc_orig(idx);
dir_imgsrc_orig   = dir_imgsrc_orig(:, idx);
dist_imgsrc_tar   = dist_imgsrc_tar(idx);
delay_imgsrc_tar  = delay_imgsrc_tar(idx);
dir_imgsrc_tar    = dir_imgsrc_tar(:, idx);

dir_diff_DS = rad2deg(angdiff(deg2rad(dir_DS_meas_orig), deg2rad(dir_DS_imgsrc_orig)));
dir_diff_threshold = 30;
if abs(dir_diff_DS(1,1)) > dir_diff_threshold
    dir_diff_DS_rnd = dir_diff_threshold * round(dir_diff_DS / dir_diff_threshold);
    dir_DS_imgsrc_orig = dir_DS_imgsrc_orig - dir_diff_DS_rnd;
    dir_DS_imgsrc_tar  = dir_DS_imgsrc_tar  - dir_diff_DS_rnd;
    dir_imgsrc_orig    = dir_imgsrc_orig    - dir_diff_DS_rnd;
    dir_imgsrc_tar     = dir_imgsrc_tar     - dir_diff_DS_rnd;
end

delay_diff_DS = delay_DS_orig_meas - delay_DS_imgsrc_orig;
delay_diff_threshold_samp = 0.1/1000 * fs;
if abs(delay_diff_DS) > delay_diff_threshold_samp
    delay_DS_imgsrc_orig = delay_DS_imgsrc_orig + round(delay_diff_DS);
    delay_imgsrc_orig    = delay_imgsrc_orig    + round(delay_diff_DS);
    delay_DS_imgsrc_tar  = delay_DS_imgsrc_tar  + round(delay_diff_DS);
    delay_imgsrc_tar     = delay_imgsrc_tar     + round(delay_diff_DS);
end

dist_diff_DS_transform  = dist_DS_imgsrc_orig ./ dist_DS_imgsrc_tar;
dist_diff_transform     = dist_imgsrc_orig    ./ dist_imgsrc_tar;

gainpowerDS = 1;  gainpower = 1;
if opt.subspace
    srir_arrival_removed = srir_direct;
    srir_unAlt           = srir_direct;
else
    srir_arrival_removed = srir_orig;
    srir_unAlt           = srir_orig;
    srir_resid           = zeros(size(srir_orig));
end

for i = 1:length(delay_imgsrc_orig)
    [srir_arrival, srir_arrival_removed] = srir_arrival_remove( ...
        srir_arrival_removed, srir_unAlt, fs, ...
        delay_imgsrc_orig(i) - delay_arrival_initial_samp, arrival_dur_ms);
    dir_arr_orig = dir_imgsrc_orig(:, i);
    dir_arr_tar  = dir_imgsrc_tar(:,  i);
    if opt.beam
        srir_arrival = beam_filter(srir_arrival, ...
            dir_arr_orig(1), dir_arr_orig(2), opt.beta, opt.sigma);
    end
    dir_rot = rad2deg(angdiff(deg2rad(dir_arr_orig), deg2rad(dir_arr_tar)));
    srir_arrival_rot = rotateHOA_N3D(srir_arrival, dir_rot(1), dir_rot(2), 0);
    s = delay_imgsrc_tar(i) - delay_arrival_initial_samp + 1;
    e = s + size(srir_arrival, 1) - 1;
    srir_arrival_removed(s:e, :) = srir_arrival_removed(s:e, :) + ...
        srir_arrival_rot .* dist_diff_transform(i) .^ gainpower;
end

[srir_arrival, srir_arrival_removed] = srir_arrival_remove( ...
    srir_arrival_removed, srir_unAlt, fs, ...
    delay_DS_imgsrc_orig - delay_arrival_initial_samp_DS, arrival_dur_ms_DS);
if opt.beam
    srir_arrival = beam_filter(srir_arrival, ...
        dir_DS_imgsrc_orig(1), dir_DS_imgsrc_orig(2), opt.beta, opt.sigma);
end
dir_rot = rad2deg(angdiff(deg2rad(dir_DS_imgsrc_orig), deg2rad(dir_DS_imgsrc_tar)));
srir_arrival_rot = rotateHOA_N3D(srir_arrival, dir_rot(1), dir_rot(2), 0);

srir_arrival_removed(1:delay_DS_imgsrc_tar - delay_arrival_initial_samp_DS + 1, :) = 0;
srir_resid          (1:delay_DS_imgsrc_tar - delay_arrival_initial_samp_DS + 1, :) = 0;

s = delay_DS_imgsrc_tar - delay_arrival_initial_samp_DS + 1;
e = s + size(srir_arrival, 1) - 1;
srir_arrival_removed(s:e, :) = srir_arrival_removed(s:e, :) + ...
    srir_arrival_rot .* dist_diff_DS_transform .^ gainpowerDS;

srir_new = srir_arrival_removed + srir_resid;
srir_new = srir_new(1:size(srir_orig,1), :);
end

%% ---- helpers copied from FinalCode/srir_extrap_imgSrc_subspace_LAC.m (plotting removed) ----
function [locD, ValD, pks, lcs] = findDirectSound(ir)
% Find the direct-sound peak after a 5 kHz high-pass.
% 用 5 kHz 高通滤波器后找到直达声峰位置与幅度。
highPassFilterFreq = 5000;
fs = 48000;
[~, filtHi, ~] = ambisonic_crossover(highPassFilterFreq, fs);
ir = filter(filtHi, 1, ir);
ir = circshift(ir, -floor(length(filtHi)/2));
absir = abs(ir);
absir = absir ./ max(absir);
[pks, lcs] = findpeaks(absir, 'MinPeakDistance', 50, 'MinPeakHeight', 0.05*max(absir));
[~, ix_max] = max(pks);
locD = lcs(ix_max);  ValD = pks(ix_max);
end

function [dist_imgsrc, delay_imgsrc, dir_imgsrc, dist_DS_imgsrc, delay_DS_imgsrc, dir_DS_imgsrc] = ...
        imgsrc_calculate(coord_rec, coord_src, ord_imgsrc, dim_room, fs)
% Calculate image sources for a shoebox room of given dimensions.
% 长方体房间内计算镜像源（坐标 / 距离 / 到达时间 / 到达方向）。
c = 343; % speed of sound (m/s)
Lx = dim_room(1); Ly = dim_room(2); Lz = dim_room(3);
x = coord_src(1); y = coord_src(2); z = coord_src(3);

if ord_imgsrc == 1
    xyz_src = [x -y -z; -x  y -z; -x -y  z; ...
               x -y -z; -x  y -z; -x -y  z].';
    xyz_room = [0 0 0; 0 0 0; 0 0 0; ...
                2*Lx 0 0; 0 2*Ly 0; 0 0 2*Lz].';
    coords_imgsrc = xyz_room - xyz_src;
else
    xyz_src = [-x -y -z; -x -y  z; -x  y -z; -x  y  z; ...
                x -y -z;  x -y  z;  x  y -z;  x  y  z].';
    nVect = -(ord_imgsrc-1):(ord_imgsrc-1);
    lVect = nVect;  mVect = nVect;
    coords_imgsrc_tot = [];
    xyz_diff_lim = [min(nVect)*2*Lx; min(lVect)*2*Ly; min(mVect)*2*Lz];
    for n = nVect
        for l = lVect
            for m = mVect
                xyz_diff = [n*2*Lx; l*2*Ly; m*2*Lz];
                coords_imgsrc = xyz_diff - xyz_src;
                delete_imgsrc = [];  i2 = 0;
                for i1 = 1:size(xyz_src, 2)
                    coord_imgsr = coords_imgsrc(:, i1);
                    if ~isempty(coord_imgsr(coord_imgsr < xyz_diff_lim))
                        i2 = i2 + 1;  delete_imgsrc(i2) = i1; %#ok<AGROW>
                    end
                end
                coords_imgsrc(:, delete_imgsrc) = [];
                coords_imgsrc_tot = [coords_imgsrc_tot coords_imgsrc]; %#ok<AGROW>
            end
        end
    end
    coords_imgsrc = coords_imgsrc_tot;
end


dist_imgsrc  = zeros(1, size(coords_imgsrc, 2));
delay_imgsrc = dist_imgsrc;
azimuth      = dist_imgsrc;
elevation    = dist_imgsrc;
for i = 1:size(coords_imgsrc, 2)
    coord_imgsrc = coords_imgsrc(:, i);
    dist_imgsrc(i)  = norm(coord_imgsrc(:) - coord_rec(:), 2);
    delay_imgsrc(i) = round((fs/c) * dist_imgsrc(i));
    xyz_diff = coord_imgsrc - coord_rec';
    hyp = sqrt(xyz_diff(1)^2 + xyz_diff(2)^2);
    elevation(i) = atan(xyz_diff(3) / (hyp + eps));
    azimuth(i)   = atan2(xyz_diff(2), xyz_diff(1));
end
dir_imgsrc = [azimuth; elevation] * 180/pi;

% Direct sound / 直达声
dist_DS_imgsrc  = norm(coord_src(:) - coord_rec(:), 2);
delay_DS_imgsrc = round((fs/c) * dist_DS_imgsrc);
xyz_diff = coord_src' - coord_rec';
hyp = sqrt(xyz_diff(1)^2 + xyz_diff(2)^2);
elevation_DS = atan(xyz_diff(3) / (hyp + eps));
azimuth_DS   = atan2(xyz_diff(2), xyz_diff(1));
dir_DS_imgsrc = [azimuth_DS; elevation_DS] * 180/pi;
end

function [srir_arrival, srir_arrival_removed] = srir_arrival_remove( ...
        srir_in, srir_unAlt, fs, time_arrival_samp, arrival_dur_ms) %#ok<INUSL>
% Extract a windowed arrival and zero it out in the parent SRIR.
% 用窗函数在原 SRIR 上抠出一段到达分量，同时返回剔除后的余量。
arrival_window_samp = [5 10];  % linear ramps to avoid clicks / 防止"咔"声
arrival_window = ones(arrival_dur_ms/1000*fs, size(srir_in, 2));
arrival_window(1:arrival_window_samp(1), :) = ...
    repmat(linspace(0, 1, arrival_window_samp(1))', 1, size(srir_in, 2));
arrival_window(end - arrival_window_samp(2) + 1:end, :) = ...
    repmat(linspace(1, 0, arrival_window_samp(2))', 1, size(srir_in, 2));
srir_extract_window = srir_in * 0;
srir_extract_window(time_arrival_samp+1 : time_arrival_samp + arrival_dur_ms/1000*fs, :) = arrival_window;
srir_arrival_removed = srir_in .* (1 - srir_extract_window);
srir_arrival = srir_in(time_arrival_samp+1 : time_arrival_samp + arrival_dur_ms/1000*fs, :) .* arrival_window;
end

function doa_deg = doa_iv(srir)
% Intensity-vector DoA over a (mostly) impulsive segment of an HOA signal.
% 用 W·[X,Y,Z] 强度向量法估计 HOA 信号的 DoA（输出度数）。
doa_samp = srir(:, 1) .* [srir(:, 4), srir(:, 2), srir(:, 3)];
idxNonZero = find(sum(doa_samp ~= 0, 2));
if isempty(idxNonZero)
    doa = mean(doa_samp, 1);
else
    doa = mean(doa_samp(idxNonZero, :), 1);
    doa = doa ./ vecnorm(doa, 2, 2);
end
[doa1(1,1), doa1(2,1), ~] = cart2sph(doa(1), doa(2), doa(3));
doa_deg = rad2deg(doa1);
end
