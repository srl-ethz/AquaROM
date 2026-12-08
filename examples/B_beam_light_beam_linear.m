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
% the FOM on a 7 x 7 grid of the design space. Also solved from the
% nominal shape with ROM finite differences (FD) and Nelder-Mead (NM) on
% ROMs rebuilt at the evaluated shapes, as in the nonlinear problem. The
% same problem in the nonlinear regime: B_beam_light_beam_nonlinear.m. PROM
% sensitivities verified in B_beam_finite_difference.m. Results are
% saved; figures and tables are made by B_beam_figures.m.
%
% Last modified: 07/12/2026, Mathieu Dubied, ETH Zurich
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
RUN = struct('FOMgrid', true, 'PROM', true, 'FD', true, 'NM', true);
OVERWRITE = false;
epsFD = 0.01;                   % finite difference step (FD)

P = beam_parameters();
nVM = 4;                        % vibration modes in the reduced bases (2 or 4)
tag = sprintf('_VM%d', nVM);    % file suffix: number of VMs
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
runFile = @(r) sprintf('%sB_beam_light_beam_linear_run%d%s.mat', dataFolder, r, tag);
runs = cell(1, size(xi0s, 2));
for r = 1:size(xi0s, 2)
    if isfile(runFile(r)) && ~(RUN.PROM && OVERWRITE)
        S = load(runFile(r)); runs{r} = S.run;
        if ~isfield(runs{r}, 'nBuild'), runs{r}.nBuild = runs{r}.nModel; end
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
    runs{r}.nBuild = runs{r}.nModel;                            % PROM builds
    runs{r}.delta0PROM = delta0PROM; runs{r}.deltaMax = deltaMax;
    run = runs{r}; save(runFile(r), 'run'); clear run
    fprintf('Start [%+.2f %+.2f]: xi* [%+.3f %+.3f], area %.3f, delta/delta0 FOM %.3f | %d iterations, %d PROM builds, %.0f s\n', ...
        xi0s(:, r), runs{r}.xiStar, area(runs{r}.xiStar), runs{r}.deltaFOM/delta0, ...
        runs{r}.nIt, runs{r}.nModel, runs{r}.time);
end
k = find(~cellfun(@isempty, runs), 1);      % PROM nominal and limit (computed or loaded)
if ~isempty(k), delta0PROM = runs{k}.delta0PROM; deltaMax = runs{k}.deltaMax; end

%% ROM FINITE DIFFERENCES AND NELDER-MEAD _________________________________
% from the nominal shape, ROMs (no shape parameters) rebuilt at the
% evaluated shapes, limit from the ROM's own nominal deflection:
%   FD: same gradient descent as the PROM, central differences of ROMs
%       (2m+1 ROM builds per gradient)
%   NM: derivative-free Nelder-Mead (fminsearch) on the same cost
cost = @(xi, d, dMax) area(xi) - sum(log(xiMax - xi) + log(xiMax + xi))/opt.muBound ...
    - log(1 - d/dMax)/opt.muDelta;
others = struct('FD', {cell(1, size(xi0s, 2))}, 'NM', {cell(1, size(xi0s, 2))});
delta0ROM = [];
for meth = {'FD', 'NM'}
    for r = 1:size(xi0s, 2)                 % same initial shapes as the PROM
        % file of the first (nominal) start without suffix, _start<r> for the others
        file = sprintf('%sB_beam_light_beam_linear_%s%s%s.mat', dataFolder, meth{1}, ...
            repmat(sprintf('_start%d', r), 1, r > 1), tag);
        if isfile(file) && ~(RUN.(meth{1}) && OVERWRITE)
            S = load(file, 'res'); others.(meth{1}){r} = S.res;
            continue
        end
        if ~RUN.(meth{1}), continue, end
        if isempty(delta0ROM)               % ROM nominal (xi = 0): limit of FD and NM
            delta0ROM = rom_delta(P, [0; 0], nVM, payload);
        end
        deltaMaxROM = deflectionFactor*delta0ROM;
        tStart = tic;
        switch meth{1}
            case 'FD'
                res = optimise_shape_beam_static(@(xi) rom_fd_delta(P, xi, nVM, payload, epsFD), ...
                    deltaMaxROM, xi0s(:, r), opt);
                res.nBuild = res.nModel*5;
            case 'NM'
                res = nelder_mead(@(xi) rom_delta(P, xi, nVM, payload), ...
                    @(xi, d) cost(xi, d, deltaMaxROM), deltaMaxROM, xiMax*[1; 1], xi0s(:, r));
        end
        res.time = toc(tStart);
        res.deltaFOM = fom_delta(P, res.xiStar, payload);               % FOM check
        res.areaStar = area(res.xiStar);
        res.xi0 = xi0s(:, r); res.delta0Model = delta0ROM; res.deltaMax = deltaMaxROM;
        save(file, 'res', 'epsFD');
        others.(meth{1}){r} = res;
        fprintf('%s, start [%+.2f %+.2f]: xi* [%+.3f %+.3f], area %.3f, delta/delta0 FOM %.3f | %d ROM builds, %.0f s\n', ...
            meth{1}, xi0s(:, r), res.xiStar, res.areaStar, res.deltaFOM/delta0, res.nBuild, res.time);
    end
end

save([dataFolder 'B_beam_light_beam_linear' tag '.mat'], 'runs', 'others', 'xi0s', 'xiEB', 'xiT', ...
    'deltaFOM_T', 'gridFOM', 'delta0', 'delta0Lin', 'delta0PROM', 'deltaMax', 'nVM', ...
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
    RC = ROM_case_beam(PROM, meshes, nodes, sets, caseStruct, P);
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

function delta = rom_delta(P, xi, nVM, caseStruct)
    % ROM (no shape parameters) built at the shape xi: deflection of the
    % tracked point (positive down)
    [meshes, nodes, elements, sets] = beam_mesh(P, xi);
    ROM = build_ROM_beam(meshes, nodes, elements, P, nVM, []);
    RC = ROM_case_beam(ROM, meshes, nodes, sets, caseStruct, P);
    delta = -ROM.V(3*sets.trackNode, :)*RC.qStatic;
    fprintf('  ROM at xi = %s: delta = %.4f mm\n', mat2str(xi.', 3), delta*1e3);
end

function [delta, dDelta] = rom_fd_delta(P, xi, nVM, caseStruct, epsFD)
    % ROM deflection and its gradient by central finite differences of
    % ROMs rebuilt at xi +- epsFD*e_j (2m+1 ROM builds)
    m = numel(xi);
    delta = rom_delta(P, xi, nVM, caseStruct);
    dDelta = zeros(1, m);
    for j = 1:m
        e = zeros(m, 1); e(j) = epsFD;
        dDelta(j) = (rom_delta(P, xi + e, nVM, caseStruct) ...
            - rom_delta(P, xi - e, nVM, caseStruct))/(2*epsFD);
    end
end

function res = nelder_mead(model, cost, deltaMax, xiMax, xi0)
    % derivative-free Nelder-Mead on the same cost (barriers included),
    % in the variables 1 + xi (fminsearch starts with 5 % steps), one ROM
    % build per evaluation; infeasible shapes get an infinite cost
    evals = [];
    function L = f(z)
        xi = z - 1;
        if any(abs(xi) >= xiMax), L = Inf; d = NaN;
        else
            d = model(xi);
            if d >= deltaMax, L = Inf; else, L = cost(xi, d); end
        end
        evals(:, end+1) = [xi; L; d];
    end
    optsNM = optimset('TolX', 1e-3, 'TolFun', 1e-5, 'MaxFunEvals', 400, 'Display', 'off');
    z = fminsearch(@f, 1 + xi0, optsNM);
    m = numel(xi0);
    res.xiStar = z - 1;
    res.xiEval = evals(1:m, :); res.LEval = evals(m+1, :); res.deltaEval = evals(m+2, :);
    res.nBuild = nnz(~isnan(res.deltaEval));
    % best cost so far, per evaluation (for the convergence figure)
    res.L = cummin(res.LEval);
end
