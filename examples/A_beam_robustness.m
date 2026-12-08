% ------------------------------------------------------------------------
% A_beam_robustness.m
%
% Description: Robustness of the FOM of the clamped soft beam to two
% modelling choices (mesh 20x4x5, nonlinear statics):
%   - integration rule of the Hex20 elements: 2x2x2 Gauss points (reduced,
%     used, avoids locking of the nearly incompressible material) vs 3x3x3
%   - Poisson's ratio: 0.499 (used) vs 0.49 and 0.45
% Static deflection of the tracked point (cases 1 and 3) and first
% frequency about the undeformed state (case 1). The mesh is varied in
% A_beam_model_variants.m. Table: A_beam_figures.m.
%
% Last modified: 03/12/2026, Mathieu Dubied, ETH Zurich
% ------------------------------------------------------------------------
clear;
close all;
clc
if ~isdeployed && usejava('desktop')
  cd(fileparts(matlab.desktop.editor.getActiveFilename));
end
dataFolder = 'Results/Data/A_beam/Robustness/';
if ~exist(dataFolder, 'dir'), mkdir(dataFolder); end
P = beam_parameters();

% [Ngauss nu], first row: nominal
cfg = [2 0.499;
       3 0.499;
       2 0.490;
       2 0.450];
res = zeros(size(cfg, 1), 3);   % [w case 1 [mm], w case 3 [mm], f1 [Hz]]
for k = 1:size(cfg, 1)
    Pk = P;
    Pk.mesh.Ngauss = cfg(k, 1); Pk.mat.nu = cfg(k, 2);
    [meshes, nodes, ~, sets] = beam_mesh(Pk);
    for j = 1:2
        A = build_FOM_beam(meshes, nodes, sets, Pk.cases(2*j-1), Pk);
        u = static_FOM_beam(A);
        res(k, j) = u(3*sets.trackNode)*1e3;
    end
    A = build_FOM_beam(meshes, nodes, sets, Pk.cases(1), Pk);
    [~, om] = eigs(A.constrain_matrix(A.DATA.K), A.constrain_matrix(A.DATA.M), 1, 'SM');
    res(k, 3) = sqrt(om)/2/pi;
end
save([dataFolder 'A_beam_robustness.mat'], 'cfg', 'res');
