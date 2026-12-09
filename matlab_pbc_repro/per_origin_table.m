function per_origin_table(resDir)
%PER_ORIGIN_TABLE  Per-origin means (orig / LAC / Tom full) and win rates,
%  to see whether some fixed-origin pair set gives Tom's absolute numbers.
%  按原始位置分组的均值和胜率。
here = fileparts(mfilename('fullpath'));
if nargin < 1; resDir = fullfile(here, 'results'); end
f = dir(fullfile(resDir, 'chunk_*.mat')); R = [];
for k = 1:numel(f); S = load(fullfile(f(k).folder, f(k).name)); R = [R; S.R(:)]; end %#ok<AGROW>
T = struct2table(R); T.method = string(T.method); T.io = T.pair(:,1); T.it = T.pair(:,2);
io = col(T, "orig", "io");
fprintf('origin src rec | RMS orig/lac/tom | PBC(sm1) orig/lac/tom | locDS orig/lac/tom\n');
for o = 1:21
    s = io == o;
    v = zeros(1, 9); k = 0;
    for metric = ["rms_diff", "pbc_sm1", "loc_ds"]
        for m = ["orig", "lac", "tom_full"]
            k = k + 1; x = col(T, m, metric); v(k) = mean(x(s));
        end
    end
    fprintf('%2d  S%d R%d | %5.2f %5.2f %5.2f | %5.1f %5.1f %5.1f | %5.1f %5.1f %5.1f\n', ...
        o, mod(o-1,3)+1, floor((o-1)/3)+1, v);
end
for metric = ["rms_diff", "pbc_sm1", "loc_ds", "loc_map"]
    a = col(T, "tom_full", metric); b = col(T, "lac", metric);
    fprintf('tom_full beats LAC on %s in %.0f%% of pairs (sign test p=%.1g)\n', metric, 100*mean(a < b), sign_p(a, b));
end
b = col(T, "lac", "pbc_sm1");
fprintf('tom_nodir beats LAC on pbc_sm1 in %.0f%%\n', 100*mean(col(T, "tom_nodir", "pbc_sm1") < b));
fprintf('lac_beam beats LAC on pbc_sm1 in %.0f%%\n', 100*mean(col(T, "lac_beam", "pbc_sm1") < b));
end

function x = col(T, method, metric)
x = T.(metric)(T.method == method);
end

function p = sign_p(a, b)
% two-sided sign test p-value (normal approximation), ties dropped
d = a - b; d = d(d ~= 0); n = numel(d); k = sum(d < 0);
p = erfc(abs(k - n/2) / sqrt(n/4) / sqrt(2));
end
