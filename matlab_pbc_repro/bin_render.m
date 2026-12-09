function brir = bin_render(srir, dec)
%BIN_RENDER  Convolve an ACN SRIR with a binaural SH decoder [nCh x L x 2].
%  Uses only the first size(dec,1) channels (as binSound in the LAC script).
nCh = size(dec, 1);
L = size(srir, 1) + size(dec, 2) - 1;
nfft = 2^nextpow2(L);
S = fft(srir(:, 1:nCh), nfft);
D = fft(permute(dec, [2 1 3]), nfft);       % nfft x nCh x 2
B = squeeze(sum(S .* D, 2));                % nfft x 2
brir = real(ifft(B));
brir = brir(1:L, :);
end
