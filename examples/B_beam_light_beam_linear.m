% ------------------------------------------------------------------------
% B_beam_light_beam_linear.m
%
% Description: Shape optimisation of the clamped soft beam, static, small
% deflection (linear regime): lightest beam that is still stiff enough.
% Minimise the cross-sectional area W*H, with xi = [xi_H; xi_W] the
% relative height and width changes (beam_shape_variations.m, bounds
% +-30 %), such that the tip deflection under its self-weight and a 10 g
% payload grows by at most 20 % compared with the nominal beam. Each
% model uses its own nominal deflection for the limit (PROM, Timoshenko,
% Euler-Bernoulli); the FOM evaluates all final designs. The nominal beam
% is feasible and is one of the three initial shapes. References: the same
% problem solved with beam theory (Timoshenko, Euler-Bernoulli) and with
% the FOM on a 7 x 7 grid of the design space. The same
% problem in the nonlinear regime: B_beam_light_beam_nonlinear.m. PROM
% sensitivities verified in B_beam_finite_difference.m. Results are
% saved; figures and tables are made by B_beam_figures.m.
%
% Last modified: 04/12/2026, Mathieu Dubied, ETH Zurich
% ------------------------------------------------------------------------
clear;
close all;
clc
if ~isdeployed && usejava('desktop')
  cd(fileparts(matlab.desktop.editor.getActiveFilename));
end
dataFolder = 'Results/Data/B_beam/LightBeamLinear/';
if ~exist(dataFolder, 'dir'), mkdir(dataFolder); end
% parts to run (false: not computed, saved results loaded if they exist);
% OVERWRITE: recompute the parts to run that are already saved
RUN = struct('FOMgrid', true, 'PROM', true);
OVERWRITE = false;

P = beam_parameters();
nVM = 4;                        % vibration modes in the PROM basis
xiMax = 0.3;                    % bounds on xi
[~, nodes0] = beam_mesh(P);
U = beam_shape_variations(nodes0, P);       % w.r.t. the nominal mesh
area = @(xi) (1 + xi(1))*(1 + xi(2));       % W*H / (W0*H0)

% problem: self-weight + 10 g payload at the tip
payload = struct('name', 'payload', 'label', '10 g payload', 'tipMass', 0.010);
deflectionFactor = 1.2;         % allowed tip deflection: 1.2*delta0
xi0s = [0 0; 0.25 -0.20; -0.10 0.25].';     % initial shapes (feasible)

% optimiser settings (optimise_shape_beam_static.m)
opt = struct('gStepSize', 0.1, 'muBound', 1000, 'muDelta', 100, 'xiMax', xiMax, ...
    'nRebuild', 5, 'rebuildThreshold', 0.1, 'maxIteration', 200, 'convCrit', 1e-4);

%% NOMINAL DEFLECTION AND LINEARITY CHECK (FOM) ___________________________
[delta0, delta0Lin] = fom_delta(P, [0; 0], payload);
fprintf('Nominal tip deflection: FOM %.3f mm, linear FOM %.3f mm (%+.2f %%)\n', ...
    delta0*1e3, delta0Lin*1e3, 100*(delta0/delta0Lin - 1));

%% BEAM THEORY REFERENCES _________________________________________________
lb = -xiMax*[1; 1]; ub = xiMax*[1; 1];
optsFmin = optimoptions('fmincon', 'Display', 'off');
xiEB = fmincon(area, [0; 0], [], [], [], [], lb, ub, ...
    @(x) deal(beam_ratio(P, x, payload, 1) - deflectionFactor, []), optsFmin);
xiT  = fmincon(area, [0; 0], [], [], [], [], lb, ub, ...
    @(x) deal(beam_ratio(P, x, payload, 2) - deflectionFactor, []), optsFmin);
deltaFOM_T = fom_delta(P, xiT, payload);

%% FOM GRID REFERENCE _____________________________________________________
% FOM deflection on an nGrid x nGrid grid of the design space, limit from
% the FOM's own nominal deflection: best feasible grid point, and the
% optimum of the spline interpolation of the grid (~5-8 min)
nGrid = 7;
fileGrid = [dataFolder 'B_beam_light_beam_linear_FOMgrid.mat'];
gridFOM = [];
if isfile(fileGrid) && ~(RUN.FOMgrid && OVERWRITE)
    load(fileGrid, 'gridFOM');
elseif RUN.FOMgrid
    gridFOM = grid_search(@(xi) fom_delta(P, xi, payload), area, ...
        deflectionFactor*delta0, xiMax*[1; 1], nGrid);
    save(fileGrid, 'gridFOM');
end
if ~isempty(gridFOM)
    fprintf('FOM grid: best grid point [%+.3f %+.3f], area %.3f | interpolated [%+.3f %+.3f], area %.3f | %.0f s\n', ...
        gridFOM.xiStar, gridFOM.areaStar, gridFOM.xiInterp, gridFOM.areaInterp, gridFOM.time);
end

%% PROM OPTIMISATION FROM THE THREE INITIAL SHAPES ________________________
% limit from the PROM's own nominal deflection (computed before the first
% start that runs, stored with each start); each start is saved when done
model = @(xi) prom_delta(P, xi, nVM, U, payload);
delta0PROM = []; deltaMax = [];
runFile = @(r) sprintf('%sB_beam_light_beam_linear_run%d.mat', dataFolder, r);
runs = cell(1, size(xi0s, 2));
for r = 1:size(xi0s, 2)
    if isfile(runFile(r)) && ~(RUN.PROM && OVERWRITE)
        S = load(runFile(r)); runs{r} = S.run;
        continue
    end
    if ~RUN.PROM, continue, end
    if isempty(delta0PROM)
        delta0PROM = model([0; 0]);
        deltaMax = deflectionFactor*delta0PROM;
        fprintf('Nominal tip deflection: PROM %.3f mm (%+.2f %% vs FOM), limit %.3f mm\n', ...
            delta0PROM*1e3, 100*(delta0PROM/delta0 - 1), deltaMax*1e3);
    end
    runs{r} = optimise_shape_beam_static(model, deltaMax, xi0s(:, r), opt);
    runs{r}.deltaFOM = fom_delta(P, runs{r}.xiStar, payload);   % FOM check
    runs{r}.delta0PROM = delta0PROM; runs{r}.deltaMax = deltaMax;
    run = runs{r}; save(runFile(r), 'run'); clear run
    fprintf('Start [%+.2f %+.2f]: xi* [%+.3f %+.3f], area %.3f, delta/delta0 FOM %.3f | %d iterations, %d PROM builds, %.0f s\n', ...
        xi0s(:, r), runs{r}.xiStar, area(runs{r}.xiStar), runs{r}.deltaFOM/delta0, ...
        runs{r}.nIt, runs{r}.nModel, runs{r}.time);
end
k = find(~cellfun(@isempty, runs), 1);      % PROM nominal and limit (computed or loaded)
if ~isempty(k), delta0PROM = runs{k}.delta0PROM; deltaMax = runs{k}.deltaMax; end
save([dataFolder 'B_beam_light_beam_linear.mat'], 'runs', 'xi0s', 'xiEB', 'xiT', ...
    'deltaFOM_T', 'gridFOM', 'delta0', 'delta0Lin', 'delta0PROM', 'deltaMax', ...
    'deflectionFactor', 'payload', 'opt', 'P');

%% FUNCTIONS ______________________________________________________________
function [delta, deltaLin] = fom_delta(P, xi, caseStruct)
    % FOM tip deflection (positive down) of the tracked point, nonlinear
    % and linear, for the shape xi
    [meshes, nodes, ~, sets] = beam_mesh(P, xi);
    A = build_FOM_beam(meshes, nodes, sets, caseStruct, P);
    u = static_FOM_beam(A);
    delta = -u(3*sets.trackNode);
    uLin = A.unconstrain_vector(A.constrain_matrix(A.DATA.K) \ A.constrain_vector(A.DATA.fExt));
    deltaLin = -uLin(3*sets.trackNode);
end

function [delta, dDelta] = prom_delta(P, xi, nVM, U, caseStruct)
    % PROM built at the shape xi: tip deflection (positive down) of the
    % tracked point and its static sensitivity w.r.t. xi
    [meshes, nodes, elements, sets] = beam_mesh(P, xi);
    PROM = build_ROM_beam(meshes, nodes, elements, P, nVM, U);
    RC = ROM_case_beam(PROM, meshes, nodes, sets, caseStruct, P, 'undeformed');
    zDOF = 3*sets.trackNode;
    delta = -PROM.V(zDOF, :)*RC.qStatic;
    dDelta = -PROM.V(zDOF, :)*static_sensitivity_ROM_beam(PROM, RC);
    fprintf('  PROM rebuild at xi = [%+.3f %+.3f]: delta = %.4f mm\n', xi, delta*1e3);
end

function res = grid_search(model, area, deltaMax, xiMax, nGrid)
    % deflection on a regular grid (m = 2): best feasible grid point, and
    % optimum of the spline interpolation of the grid (61 x 61)
    tStart = tic;
    g1 = linspace(-xiMax(1), xiMax(1), nGrid);
    g2 = linspace(-xiMax(2), xiMax(2), nGrid);
    delta = zeros(nGrid);
    for i = 1:nGrid
        for j = 1:nGrid
            delta(i, j) = model([g1(i); g2(j)]);
        end
    end
    [X1, X2] = ndgrid(g1, g2);
    A = arrayfun(@(a, b) area([a; b]), X1, X2);
    A(delta >= deltaMax) = Inf;
    [~, k] = min(A(:));
    res.xiStar = [X1(k); X2(k)]; res.areaStar = area(res.xiStar);
    [F1, F2] = ndgrid(linspace(-xiMax(1), xiMax(1), 61), linspace(-xiMax(2), xiMax(2), 61));
    AF = arrayfun(@(a, b) area([a; b]), F1, F2);
    AF(interpn(g1, g2, delta, F1, F2, 'spline') >= deltaMax) = Inf;
    [~, k] = min(AF(:));
    res.xiInterp = [F1(k); F2(k)]; res.areaInterp = area(res.xiInterp);
    res.grid1 = g1; res.grid2 = g2; res.delta = delta; res.deltaMax = deltaMax;
    res.nBuild = nGrid^2;
    res.time = toc(tStart);
end

function r = beam_ratio(P, xi, caseStruct, model)
    % beam theory deflection ratio delta(xi)/delta(0); model 1: EB, 2: Timoshenko
    [wEB, wT] = beam_theory_deflection(P, xi, caseStruct);
    [wEB0, wT0] = beam_theory_deflection(P, [0; 0], caseStruct);
    if model == 1, r = wEB/wEB0; else, r = wT/wT0; end
end
