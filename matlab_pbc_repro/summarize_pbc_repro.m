function T = summarize_pbc_repro(resDir, outMd)
%SUMMARIZE_PBC_REPRO  Mean metrics per method and pair subset, plus the
%  ratio to "orig" (no extrapolation), next to Tom's Aug-2025 numbers.
here = fileparts(mfilename('fullpath'));
if nargin < 1 || isempty(resDir); resDir = fullfile(here, 'results'); end
if nargin < 2; outMd = fullfile(resDir, 'summary.md'); end
f = dir(fullfile(resDir, 'chunk_*.mat'));
R = [];
for k = 1:numel(f); S = load(fullfile(f(k).folder, f(k).name)); R = [R; S.R(:)]; end %#ok<AGROW>
T = struct2table(R);
T.method = string(T.method);
P = T.pair; T.io = P(:,1); T.it = P(:,2);
recIdx = @(k) floor((k-1)/3) + 1;
T.same_src = T.src_o == T.src_t;
T.same_rec = recIdx(T.io) == recIdx(T.it);
metrics = {'rms_diff','pbc_sm1','pbc_sm0','pbc_o3aio','loc_peaks7','loc_ds','loc_map','loc_horiz7'};
methods = ["orig","lac","lac_beam","tom_full","tom_nodir","tom_bare"];
subsets = {'all', true(height(T),1); ...
           'same source, receiver moves', T.same_src & ~T.same_rec; ...
           'source moves, same receiver', ~T.same_src & T.same_rec; ...
           'both move', ~T.same_src & ~T.same_rec; ...
           'receivers 1-5 only (y = 1.3 m, in front of the loudspeakers)', recIdx(T.io) <= 5 & recIdx(T.it) <= 5; ...
           'receivers 1-5, same source', recIdx(T.io) <= 5 & recIdx(T.it) <= 5 & T.same_src; ...
           'origin or target at receivers 6-7 (y = 4.75 m, behind the loudspeakers)', recIdx(T.io) > 5 | recIdx(T.it) > 5};
fid = fopen(outMd, 'w', 'n', 'UTF-8');
fprintf(fid, '# MATLAB reproduction of Tom''s Aug-2025 table (Arni 6DoF, 50%% absorbers)\n\n');
fprintf(fid, 'Tom (orig / LAC / new): RMS 4.83 / 2.58 / 1.20, colouration 82.2 / 62.6 / 31.5, localisation 94.7 / 60.8 / 34.0\n');
fprintf(fid, 'Ratios to orig: LAC 0.53 / 0.76 / 0.64, new 0.25 / 0.38 / 0.36\n\n');
for s = 1:size(subsets,1)
    m = subsets{s,2};
    np = nnz(m & T.method == "orig");
    fprintf(fid, '## %s (%d pairs)\n\n| method | %s |\n|---|%s\n', subsets{s,1}, np, strjoin(metrics, ' | '), repmat('---|', 1, numel(metrics)));
    base = zeros(1, numel(metrics));
    for j = 1:numel(metrics); base(j) = mean(T.(metrics{j})(m & T.method == "orig")); end
    for i = 1:numel(methods)
        mm = m & T.method == methods(i);
        if ~any(mm); continue; end
        cells = strings(1, numel(metrics));
        for j = 1:numel(metrics)
            v = mean(T.(metrics{j})(mm));
            cells(j) = sprintf('%.2f (%.2f)', v, v / base(j));
        end
        fprintf(fid, '| %s | %s |\n', methods(i), strjoin(cells, ' | '));
    end
    fprintf(fid, '\nValues are means; ratio to orig in brackets.\n\n');
end
fclose(fid);
type(outMd);
end
