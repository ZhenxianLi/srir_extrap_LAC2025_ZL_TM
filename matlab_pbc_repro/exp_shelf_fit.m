function exp_shelf_fit(angles)
%EXP_SHELF_FIT  Check the shelving-filter fit used for DS directivity
%  (same objective as Tom's ir2lowpass: squared dB error 100 Hz-16.5 kHz
%  after normalising 100-200 Hz) with our fmincon shim versus a coarse
%  grid search + refinement, at several horizontal off-axis angles.
%  检查指向性 shelving 拟合：替身优化器 vs 网格搜索。
if nargin < 1; angles = 0:15:180; end
repro_paths(); warning('off', 'all');
d = SOFAload(which('LS_directivity_Calibrated_GENELEC_8331A.sofa'));
fs = d.Data.SamplingRate;
fprintf(' ang | shim: gain Q fc err | grid: gain Q fc err | measured dB @1k 4k 8k 12k\n');
for a = angles
    ir = squeeze(d.Data.IR(1, 3241 + round(abs(a)), :));
    nfft = 2^nextpow2(numel(ir));
    [H, f] = freqz(ir, 1, nfft, fs);
    mag = 20*log10(abs(H) + eps);
    mag = mag - mean(mag(f >= 100 & f <= 200));
    b1 = round(100/fs*nfft) + 1;  b2 = round(16500/fs*nfft) + 1;
    obj = @(p) shelf_err(p, mag, f, fs, b1, b2);
    xs = fmincon(obj, [6 0.7 1000], [], [], [], [], [-30 0.1 100], [30 10 0.9*fs/2], [], optimset('Display', 'off'));
    best = [0 0 0]; be = inf;
    for g = -30:2:30
        for q = [0.3 0.5 0.7 1 1.5 3]
            for fc = [300 600 1000 2000 4000 8000]
                e = obj([g q fc]); if e < be; be = e; best = [g q fc]; end
            end
        end
    end
    xg = fminsearch(obj, best, optimset('Display', 'off', 'MaxFunEvals', 3000));
    m = interp1(f, mag, [1000 4000 8000 12000]);
    fprintf('%4d | %6.1f %4.2f %6.0f %8.0f | %6.1f %4.2f %6.0f %8.0f | %6.1f %6.1f %6.1f %6.1f\n', ...
        a, xs, obj(xs), xg, obj(xg), m);
end
end

function err = shelf_err(p, mag, f, fs, b1, b2)
try
    sh = shelvingFilter(p(1), p(2), p(3), "highpass", SampleRate=fs);
    h = freqz(sh, numel(f), fs);
    err = sum((20*log10(abs(h) + eps) - mag).^2 .* ((1:numel(f))' >= b1 & (1:numel(f))' <= b2));
    if ~isfinite(err); err = 1e12; end
catch
    err = 1e12;
end
end
