function exp_directivity_parts(origins)
%EXP_DIRECTIVITY_PARTS  Which part of Tom's directivity handling breaks when
%  the origin is behind the loudspeaker? Runs extrapolate_srir_180526 with
%  none / DS-only / DS+ER directivity (ER-only is not possible: Tom's code
%  defines the source view only when the DS flag is on) for the given origins to all
%  same-source targets, and prints RMS and PBC-2 (smGL1=1).
%  逐项开关 Tom 的指向性（直达声 / 一阶反射），找出背后位置失效的来源。
if nargin < 1; origins = 16:21; end
cfg = repro_paths(); SOFAstart; warning('off', 'all');
s = SOFAload(cfg.sofaFile); fs = s.Data.SamplingRate;
SP = s.SourcePosition; LP = s.ListenerPosition; SV = s.SourceView(1, :);
dec = make_decoder(cfg.repoRoot, 4, 0);
dim_room = [7.87 5.75 2.91];
variants = {'none', struct('src_directivity_DS', false, 'src_directivity_ERs', false); ...
            'DS',   struct('src_directivity_DS', true,  'src_directivity_ERs', false); ...
            'both', struct()};
prev = pwd; cd(fileparts(which('LS_directivity_Calibrated_GENELEC_8331A.sofa'))); c = onCleanup(@() cd(prev));
fprintf('orig tar | PBC none/DS/DS+ER | RMS none/DS/DS+ER\n');
acc = [];
for o = origins
    for t = setdiff(find(mod((1:21)-1,3) == mod(o-1,3)), o)
        so = squeeze(s.Data.IR(o,:,:))';  st = squeeze(s.Data.IR(t,:,:))';
        sr.pos_src_orig = SP(o,:); sr.pos_rec_orig = LP(o,:);
        sr.pos_src_tar = SP(t,:);  sr.pos_rec_tar = LP(t,:);  sr.view_src_orig = SV;
        bt = bin_render(st, dec);  pbc = zeros(1,3); rr = zeros(1,3);
        for v = 1:3
            x = [];  f = variants{v,2};
            evalc('x = extrapolate_srir_180526(so, fs, 2, sr, dim_room, f);');
            x = x(1:size(so,1), :);
            pbc(v) = mckenzie2025(reshape(bt,[],1,2), reshape(bin_render(x, dec),[],1,2), struct('fs',fs,'smGL1',1,'nOctSm',3,'norm',false));
            rr(v) = abs(db(rms(x(:,1))) - db(rms(st(:,1))));
        end
        acc = [acc; pbc rr]; %#ok<AGROW>
        fprintf('%2d -> %2d | %5.1f %5.1f %5.1f | %5.2f %5.2f %5.2f\n', o, t, pbc, rr);
    end
end
fprintf('mean    | %5.1f %5.1f %5.1f | %5.2f %5.2f %5.2f\n', mean(acc, 1));
end
