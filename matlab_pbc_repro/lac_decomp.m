function decomp = lac_decomp(srir_orig, fs)
%LAC_DECOMP  Subspace decomposition with the LAC-25 settings, so it can be
%  computed once per measured position and reused by lac_extrap.
blockLenSmp = 32;  hopSizeSmp = blockLenSmp/8;  kappa = 2.5;
[srir_direct, srir_resid, ~, ~, ~, ~, ~] = srirSubspaceDecomp(srir_orig, fs, ...
    blockLenSmp, hopSizeSmp, kappa, 32, 20, 100, 1);
decomp = {srir_direct, srir_resid};
end
