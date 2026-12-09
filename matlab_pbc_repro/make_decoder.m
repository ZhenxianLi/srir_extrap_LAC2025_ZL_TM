function dec = make_decoder(repoRoot, ambisonic_order, aio_flag)
%MAKE_DECODER  Binaural Ambisonic decoder as in load_ambisonic_configuration,
%  but with order / ILD-optimisation as arguments. Tom's driver (via the
%  student copy) uses order 4, dual-band, time-alignment on, AIO off, DFE on.
%  The upstream submodule default is order 3 with AIO on (what our LAC script used).
%  Tom 的设置：4 阶、双频带、时间对齐、无 ILD 优化、扩散场均衡。
% delayseq (time alignment) needs the Phased Array toolbox, which is only
% installed in some MATLAB versions here, so decoders are cached to a .mat.
% 时间对齐需要 Phased Array 工具箱，故把解码器缓存为 .mat。
cacheFile = fullfile(fileparts(mfilename('fullpath')), 'decoders', ...
    sprintf('decoder_o%d_aio%d.mat', ambisonic_order, aio_flag));
if isfile(cacheFile); S = load(cacheFile); dec = S.dec; return; end
prev = pwd; c = onCleanup(@() cd(prev));
cd(fullfile(repoRoot, 'external', 'binaural_ambisonic_preprocessing'));
dualband_flag = 1;
[loudspeaker_directions, VL_hrirs_NPP, Fs] = load_hrirs_lebedev(ambisonic_order);
VL_hrirs = ambisonic_time_alignment(VL_hrirs_NPP, Fs, ambisonic_order);
dec = generate_binaural_Ambisonic_decoder(ambisonic_order, VL_hrirs, loudspeaker_directions, dualband_flag);
if aio_flag
    [dec, VL_hrirs] = ambisonic_ILD_optimisation(ambisonic_order, dec, VL_hrirs, VL_hrirs_NPP, Fs, loudspeaker_directions, dualband_flag);
end
[dec, ~] = ambisonic_diffuse_field_equalisation(ambisonic_order, dec, VL_hrirs, Fs, 0);
close all;
if ~isfolder(fileparts(cacheFile)); mkdir(fileparts(cacheFile)); end
save(cacheFile, 'dec');
end
