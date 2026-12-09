function cfg = repro_paths(extRoot)
%REPRO_PATHS  Paths for the MATLAB PBC reproduction of Tom's Aug-2025 table.
%  extRoot holds things that are NOT in this repo (not redistributable or
%  too large): the student repo clone (Tom's extrapolate_srir_180526.m and
%  the GPLv3 mckenzie2025.m) and the Genelec 8331A directivity SOFA.
%  仓库外的依赖（学生仓库、指向性 SOFA）放在 extRoot，不入库。
if nargin < 1 || isempty(extRoot)
    extRoot = getenv('SRIR_EXT_ROOT');
    if isempty(extRoot); extRoot = 'F:\srir_work\ext'; end
end
here = fileparts(mfilename('fullpath'));
cfg.repoRoot = fileparts(here);
addpath(fullfile(cfg.repoRoot, 'utils'));
setupPaths();
addpath(here);
addpath(fullfile(here, 'shims'));                   % fmincon -> fminsearch shim (no Optimization Toolbox)
cfg.studentRoot = fullfile(extRoot, 'student');
addpath(fullfile(cfg.studentRoot, 'amtoolbox-code-mckenzie2025', 'models'), '-end');
addpath(fullfile(cfg.studentRoot, 'other_functions'), '-end');   % extrapolate_srir_180526
addpath(fullfile(extRoot, 'directivity'), '-end');               % LS_directivity_Calibrated_GENELEC_8331A.sofa
cfg.sofaFile = fullfile(cfg.repoRoot, '6dof_SRIRs_eigenmike_SH', ...
    '6DoF_SRIRs_eigenmike_SH_50percent_absorbers_enabled.sofa');
assert(exist('mckenzie2025', 'file') == 2, 'mckenzie2025 not found under %s', cfg.studentRoot);
assert(exist('extrapolate_srir_180526', 'file') == 2, 'extrapolate_srir_180526 not found');
assert(exist('LS_directivity_Calibrated_GENELEC_8331A.sofa', 'file') == 2, 'Genelec directivity SOFA not found');
end
