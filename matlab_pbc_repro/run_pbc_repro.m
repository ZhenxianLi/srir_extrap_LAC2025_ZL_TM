function run_pbc_repro(chunk, nChunks, pairSel, outDir, methods)
%RUN_PBC_REPRO  Evaluate orig / LAC / branch-beam / Tom-version extrapolation
%  on Arni 6DoF (50 % absorbers) position pairs with RMS, PBC-2 and
%  localisation measures. Results go to outDir/chunk_<k>.mat.
%  run_pbc_repro(k, K)  processes every K-th pair starting at k.
%  在 Arni 位置对上计算原始 / LAC / 分支波束法 / Tom 版外推的三项指标。
if nargin < 1; chunk = 1; end
if nargin < 2; nChunks = 1; end
if nargin < 3 || isempty(pairSel); pairSel = 'all'; end
here = fileparts(mfilename('fullpath'));
if nargin < 4 || isempty(outDir); outDir = fullfile(here, 'results'); end
if nargin < 5 || isempty(methods); methods = {'orig', 'lac', 'lac_beam', 'tom_full', 'tom_nodir', 'tom_bare'}; end
if ~isfolder(outDir); mkdir(outDir); end
cfg = repro_paths();
SOFAstart;  set(0, 'DefaultFigureVisible', 'off');
warning('off', 'all');

sofa = SOFAload(cfg.sofaFile);
fs = sofa.Data.SamplingRate;
nMeas = size(sofa.Data.IR, 1);
srirs = permute(sofa.Data.IR, [3 2 1]);          % samples x 25 x meas
SP = sofa.SourcePosition;  LP = sofa.ListenerPosition;
SV = sofa.SourceView(1, :);
dim_room = [7.87 5.75 2.91];

dec4 = make_decoder(cfg.repoRoot, 4, 0);   % Tom / student configuration
dec3 = make_decoder(cfg.repoRoot, 3, 1);   % our repo default (order 3 + AIO)

[I, J] = meshgrid(1:nMeas, 1:nMeas);
pairs = [I(:) J(:)];  pairs = pairs(pairs(:,1) ~= pairs(:,2), :);
srcIdx = @(k) mod(k-1, 3) + 1;
switch pairSel
    case 'samesrc'
        pairs = pairs(srcIdx(pairs(:,1)) == srcIdx(pairs(:,2)), :);
end
edges = round(linspace(0, size(pairs,1), nChunks+1));
pairs = pairs(edges(chunk)+1:edges(chunk+1), :);      % contiguous block: few distinct origins per process
if nChunks > 1; maxNumCompThreads(2); end
decompCache = cell(nMeas, 1);

dirDir = fileparts(which('LS_directivity_Calibrated_GENELEC_8331A.sofa'));
R = struct([]);
outFile = fullfile(outDir, sprintf('chunk_%02d_of_%02d.mat', chunk, nChunks));
for p = 1:size(pairs, 1)
    io = pairs(p, 1);  it = pairs(p, 2);  t0 = tic;
    so = srirs(:, :, io);  st = srirs(:, :, it);
    src_rec.pos_src_orig = SP(io, :);  src_rec.pos_rec_orig = LP(io, :);
    src_rec.pos_src_tar  = SP(it, :);  src_rec.pos_rec_tar  = LP(it, :);
    src_rec.view_src_orig = SV;
    out = struct(); tt = zeros(1,4); t1 = tic;
    out.orig = so;
    if isempty(decompCache{io}); decompCache{io} = lac_decomp(so, fs); end
    out.lac = lac_extrap(so, fs, SP(io,:), LP(io,:), SP(it,:), LP(it,:), struct('dim_room', dim_room, 'decomp', {decompCache{io}}));
    if any(strcmp(methods,'lac_beam'))
    out.lac_beam = lac_extrap(so, fs, SP(io,:), LP(io,:), SP(it,:), LP(it,:), struct('dim_room', dim_room, 'beam', true, 'decomp', {decompCache{io}}));
    end
    tt(1) = toc(t1); t1 = tic;
    prev = pwd; cd(dirDir);
    try
    if any(strcmp(methods,'tom_full'))
        out.tom_full  = fitlen(evalc_wrap(@() extrapolate_srir_180526(so, fs, 2, src_rec, dim_room, struct())), so);
    end
    if any(strcmp(methods,'tom_nodir'))
        out.tom_nodir = fitlen(evalc_wrap(@() extrapolate_srir_180526(so, fs, 2, src_rec, dim_room, ...
            struct('src_directivity_DS', false, 'src_directivity_ERs', false))), so);
    end
    if any(strcmp(methods,'tom_bare'))
        out.tom_bare  = fitlen(evalc_wrap(@() extrapolate_srir_180526(so, fs, 2, src_rec, dim_room, ...
            struct('src_directivity_DS', false, 'src_directivity_ERs', false, 'beamform_extract', false))), so);
    end
    catch ME
        cd(prev); rethrow(ME);
    end
    cd(prev);
    tt(2) = toc(t1); t1 = tic;

    bt4 = bin_render(st, dec4);  bt3 = bin_render(st, dec3);
    for k = 1:numel(methods)
        x = out.(methods{k});
        r.pair = [io it];  r.method = methods{k};
        r.src_o = srcIdx(io);  r.src_t = srcIdx(it);
        r.rms_diff = abs(db(rms(x(:,1))) - db(rms(st(:,1))));
        r.rms_diff_1s = abs(db(rms(x(1:fs,1))) - db(rms(st(1:fs,1))));
        b4 = bin_render(x, dec4);  b3 = bin_render(x, dec3);
        tt(3) = tt(3) + toc(t1); t1 = tic;
        r.pbc_sm1   = mckenzie2025(reshape(bt4,[],1,2), reshape(b4,[],1,2), struct('fs',fs,'smGL1',1,'nOctSm',3,'norm',false));
        r.pbc_sm0   = mckenzie2025(reshape(bt4,[],1,2), reshape(b4,[],1,2), struct('fs',fs,'smGL1',0));
        r.pbc_sm0_swap = mckenzie2025(reshape(b4,[],1,2), reshape(bt4,[],1,2), struct('fs',fs,'smGL1',0));
        r.pbc_o3aio = mckenzie2025(reshape(bt3,[],1,2), reshape(b3,[],1,2), struct('fs',fs,'smGL1',0));
        tt(4) = tt(4) + toc(t1); t1 = tic;
        lm = loc_metrics(x, st, fs);
        r.loc_peaks7 = lm.peaks7;  r.loc_ds = lm.ds;  r.loc_map = lm.map;  r.loc_horiz7 = lm.horiz7;
        tt(3) = tt(3) + toc(t1); t1 = tic;
        R = [R; r]; %#ok<AGROW>
    end
    fprintf('pair %d/%d (%d->%d) %.1fs [lac %.1f tom %.1f render %.1f pbc %.1f]\n', p, size(pairs,1), io, it, toc(t0), tt);
    save(outFile, 'R');
end
end

function y = fitlen(x, ref)
y = zeros(size(ref));
n = min(size(x,1), size(ref,1));
y(1:n, :) = x(1:n, :);
end

function y = evalc_wrap(f)
y = [];
evalc('y = f();');
end
