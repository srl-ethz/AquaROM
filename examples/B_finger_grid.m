% ------------------------------------------------------------------------
% B_finger_grid.m
%
% Description: Soft finger (finger_parameters.m), FOM reference of the
% shape optimisation of B_finger_force.m: vertical tip displacement (top
% edge, middle node) of the finger bent by the muscle (P.finger.a) against
% the tip force P.finger.tipForce, over an nGrid x nGrid grid of the shape
% parameters (xi in [-xiMax, xiMax]^2). The figures are made by
% B_finger_figures.m. Each grid point is saved when done; a rerun
% continues an unfinished grid (OVERWRITE = false).
%
% Last modified: 08/12/2026, Mathieu Dubied, ETH Zurich
% ------------------------------------------------------------------------
clear;
close all;
clc
if ~isdeployed && usejava('desktop')
  cd(fileparts(matlab.desktop.editor.getActiveFilename));
end
dataFolder = 'Results/Data/B_finger/Grid/';
if ~exist(dataFolder, 'dir'), mkdir(dataFolder); end
OVERWRITE = false;              % restart the grid

nGrid = 7;                      % grid points per parameter

%% MODEL __________________________________________________________________
P = finger_parameters(beam_parameters());
[~, nodes0, elements, sets0] = beam_mesh(P);
[~, muscle] = finger_parameters(P, elements, nodes0);          % nominal muscle set
tip = sets0.tipTopEdge(ceil(end/2));
xiGrid = linspace(-P.finger.xiMax, P.finger.xiMax, nGrid);

%% GRID ___________________________________________________________________
file = [dataFolder 'B_finger_grid_FOM.mat'];
if isfile(file) && ~OVERWRITE
    load(file, 'G');
else
    G = struct('xiGrid', xiGrid, 'a', P.finger.a, 'tipForce', P.finger.tipForce, ...
        'w', NaN(nGrid), 'u', {cell(nGrid)}, 'time', NaN(nGrid), 'done', false(nGrid));
end
for i1 = 1:nGrid
    for i2 = 1:nGrid
        if G.done(i1, i2), continue, end
        tStart = tic;
        [meshes, nodes, ~, sets] = beam_mesh(P, [xiGrid(i1); xiGrid(i2)]);
        A = build_FOM_beam(meshes, nodes, sets, P.cases(1), P);
        actu = compute_actuation_tensors_FOM(A, muscle, P.finger.direction);
        u = static_FOM_finger(A, actu, P.finger.a, P.finger.tipForce*finger_loads(meshes, nodes, sets, P), 10);
        G.u{i1, i2} = u; G.w(i1, i2) = u(3*tip)*1e3;
        G.time(i1, i2) = toc(tStart); G.done(i1, i2) = true;
        save(file, 'G');
        fprintf('xi = [%+.3f %+.3f]: w_tip %+.2f mm (%.0f s)\n', xiGrid(i1), xiGrid(i2), G.w(i1, i2), G.time(i1, i2));
    end
end
