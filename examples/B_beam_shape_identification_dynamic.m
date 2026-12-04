% ------------------------------------------------------------------------
% B_beam_shape_identification_dynamic.m
%
% Description: Shape optimisation of the clamped soft beam, dynamic
% (nonlinear): identification of a hidden shape from the tip motion. The
% FOM simulates the release of the beam with the hidden shape xiStar and
% gives the target tip trajectory; starting from the nominal shape, the
% optimisation (optimise_shape_beam_dynamic.m) minimises the misfit
% between the model and the target trajectories. Case 1 (self-weight
% only), height only (P.shape.active = 1); height and width with a
% payload: P.shape.active = [1 2], casesID = 3. Three ways, each saved in
% its own file:
%   PROM: gradient from the PROM trajectory sensitivities
%   FD:   same optimiser, gradient from central finite differences of
%         ROMs rebuilt at xi +- epsFD (2m+1 ROM builds and simulations
%         per gradient), as the fish comparison B_fish_FD_ROM_comparison.m
%   scan: ROM misfit on a grid of xi_H (m = 1 only): landscape of the
%         misfit and position of its minimum
% Trajectory sensitivities verified in B_beam_finite_difference.m. Results
% are saved; figures and tables are made by B_beam_figures.m.
%
% Last modified: 04/12/2026, Mathieu Dubied, ETH Zurich
% ------------------------------------------------------------------------
clear;
close all;
clc
if ~isdeployed && usejava('desktop')
  cd(fileparts(matlab.desktop.editor.getActiveFilename));
end
dataFolder = 'Results/Data/B_beam/ShapeIdentification/';
if ~exist(dataFolder, 'dir'), mkdir(dataFolder); end

% methods to run (false: not computed, saved results kept); OVERWRITE:
% recompute the methods to run that are already saved. The FOM target is
% computed once (own file) and reused by all methods.
RUN = struct('PROM', true, 'FD', true, 'scan', true);
OVERWRITE = false;
P = beam_parameters();
P.shape.active = 1;             % identified parameters: 1 height, 2 width
nVM = 4;                        % vibration modes in the PROM basis
[~, nodes0] = beam_mesh(P);
U = beam_shape_variations(nodes0, P);       % w.r.t. the nominal mesh
xiStar = 0.15;                  % hidden shape (active parameters)
xi0 = 0;                        % initial shape: nominal beam
casesID = 1;
h = 0.005;                      % time step [s]
tWin = 1.0;                     % time window after release [s]
dampState = 'static';
% optimiser (optimise_shape_beam_dynamic.m)
opt = struct('gStepSize', 0.02, 'muBound', 1000, 'xiMax', 0.3, ...
    'nRebuild', 5, 'rebuildThreshold', 0.1, 'maxIteration', 200, 'convCrit', 1e-4);

epsFD = 0.01;                   % finite difference step (FD)
nScan = 13;                     % scan points over [-xiMax, xiMax] (scan)
m = numel(P.shape.active);

for ic = casesID
    xiName = 'HW'; xiName = xiName(P.shape.active);
    tag = sprintf('case%d_%s', ic, xiName);
    file = sprintf('%sB_beam_shape_identification_%s.mat', dataFolder, tag);     % PROM
    fileTarget = sprintf('%sB_beam_shape_identification_target_%s.mat', dataFolder, tag);
    fileFD = sprintf('%sB_beam_shape_identification_FD_%s.mat', dataFolder, tag);
    fileScan = sprintf('%sB_beam_shape_identification_scan_%s.mat', dataFolder, tag);
    runPROM = RUN.PROM && (~isfile(file) || OVERWRITE);
    runFD = RUN.FD && (~isfile(fileFD) || OVERWRITE);
    runScan = RUN.scan && m == 1 && (~isfile(fileScan) || OVERWRITE);
    if ~(runPROM || runFD || runScan), continue, end

    % target: FOM with the hidden shape ___________________________________
    if isfile(fileTarget)
        load(fileTarget, 'wTarget', 't', 'timeTarget');
    else
        tStart = tic;
        [wTarget, t] = fom_traj(P, xiStar, P.cases(ic), h, tWin, dampState);
        timeTarget = toc(tStart);
        fprintf('Case %d: FOM target computed (%.0f s)\n', ic, timeTarget);
        save(fileTarget, 'wTarget', 't', 'timeTarget', 'xiStar', 'ic', 'h', 'tWin', 'dampState');
    end

    % PROM optimisation from the nominal shape ____________________________
    if runPROM
        model = @(xi) prom_traj(P, xi, nVM, U, P.cases(ic), h, tWin, dampState);
        id = optimise_shape_beam_dynamic(model, wTarget, xi0, opt);
        id.nBuild = id.nModel;
        id.wStart = model(xi0);             % PROM trajectories for the figure
        id.wEnd = model(id.xiStar);
        fprintf('Case %d, PROM: xi* found %s (hidden %s) | %d iterations, %d builds, %.0f s\n', ...
            ic, mat2str(id.xiStar.', 3), mat2str(xiStar.', 3), id.nIt, id.nBuild, id.time);
        active = P.shape.active;
        save(file, 'id', 'wTarget', 't', 'timeTarget', 'xiStar', 'xi0', 'opt', 'tWin', 'ic', 'active');
    end

    % FD of ROMs from the nominal shape ___________________________________
    if runFD
        model = @(xi) rom_fd_traj(P, xi, nVM, P.cases(ic), h, tWin, dampState, epsFD);
        idFD = optimise_shape_beam_dynamic(model, wTarget, xi0, opt);
        idFD.nBuild = idFD.nModel*(2*m + 1);
        idFD.wEnd = rom_traj(P, idFD.xiStar, nVM, P.cases(ic), h, tWin, dampState);
        fprintf('Case %d, FD: xi* found %s (hidden %s) | %d iterations, %d builds, %.0f s\n', ...
            ic, mat2str(idFD.xiStar.', 3), mat2str(xiStar.', 3), idFD.nIt, idFD.nBuild, idFD.time);
        save(fileFD, 'idFD', 'epsFD');
    end

    % ROM misfit scan (m = 1) _____________________________________________
    if runScan
        tStart = tic;
        scan.xi = linspace(-opt.xiMax, opt.xiMax, nScan);
        scan.J = zeros(1, nScan);
        for k = 1:nScan
            w = rom_traj(P, scan.xi(k), nVM, P.cases(ic), h, tWin, dampState);
            scan.J(k) = mean((w - wTarget).^2)/mean(wTarget.^2);
        end
        scan.time = toc(tStart);
        [~, k] = min(scan.J);
        fprintf('Case %d, scan: minimum misfit at xi = %+.3f (hidden %+.3f) | %d builds, %.0f s\n', ...
            ic, scan.xi(k), xiStar, nScan, scan.time);
        save(fileScan, 'scan');
    end
end

%% FUNCTIONS ______________________________________________________________
function [w, t] = fom_traj(P, xi, caseStruct, h, tWin, dampState)
    % FOM tip trajectory of the tracked point for the shape xi, damping
    % matrix built in the undeformed state or at the static equilibrium
    [meshes, nodes, ~, sets] = beam_mesh(P, xi);
    A = build_FOM_beam(meshes, nodes, sets, caseStruct, P);
    if strcmp(dampState, 'static')
        A = build_FOM_beam(meshes, nodes, sets, caseStruct, P, static_FOM_beam(A));
    end
    TI = solve_EoMs_FOM_beam(A, h, tWin);
    w = TI.Solution.u(3*sets.trackNode, :);
    t = TI.Solution.time;
end

function w = rom_traj(P, xi, nVM, caseStruct, h, tWin, dampState)
    % ROM (no shape parameters) built at the shape xi: tip trajectory of
    % the tracked point
    [meshes, nodes, elements, sets] = beam_mesh(P, xi);
    ROM = build_ROM_beam(meshes, nodes, elements, P, nVM, []);
    RC = ROM_case_beam(ROM, meshes, nodes, sets, caseStruct, P, dampState);
    TI = solve_EoMs_ROM_beam(RC, h, tWin);
    w = ROM.V(3*sets.trackNode, :)*TI.Solution.q;
    fprintf('  ROM at xi = %s\n', mat2str(xi.', 3));
end

function [w, dW] = rom_fd_traj(P, xi, nVM, caseStruct, h, tWin, dampState, epsFD)
    % ROM tip trajectory and its sensitivity [m x nT] by central finite
    % differences of ROMs rebuilt at xi +- epsFD*e_j (2m+1 ROM builds)
    m = numel(xi);
    w = rom_traj(P, xi, nVM, caseStruct, h, tWin, dampState);
    dW = zeros(m, numel(w));
    for j = 1:m
        e = zeros(m, 1); e(j) = epsFD;
        dW(j, :) = (rom_traj(P, xi + e, nVM, caseStruct, h, tWin, dampState) ...
            - rom_traj(P, xi - e, nVM, caseStruct, h, tWin, dampState))/(2*epsFD);
    end
end

function [w, dW] = prom_traj(P, xi, nVM, U, caseStruct, h, tWin, dampState)
    % PROM built at the shape xi: tip trajectory of the tracked point and,
    % if requested, its sensitivity w.r.t. xi
    [meshes, nodes, elements, sets] = beam_mesh(P, xi);
    PROM = build_ROM_beam(meshes, nodes, elements, P, nVM, U);
    RC = ROM_case_beam(PROM, meshes, nodes, sets, caseStruct, P, dampState);
    Vz = PROM.V(3*sets.trackNode, :);
    if nargout > 1
        RC.dCdxi = damping_shape_derivative_beam(PROM, RC, P, xi, dampState);
        TI = solve_EoMs_and_sensitivities_beam(PROM, RC, P, h, tWin);
        nT = size(TI.Solution.q, 2);
        dW = reshape(Vz*reshape(TI.Solution.s, size(Vz, 2), []), [], nT);    % [m x nT]
    else
        TI = solve_EoMs_ROM_beam(RC, h, tWin);
    end
    w = Vz*TI.Solution.q;
    fprintf('  PROM at xi = %s\n', mat2str(xi.', 3));
end
