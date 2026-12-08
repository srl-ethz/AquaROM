% ------------------------------------------------------------------------
% B_beam_light_beam_nonlinear.m
%
% Description: Shape optimisation of the clamped soft beam, static, large
% deflection (nonlinear regime): lightest beam whose deflection under
% self-weight and 102 g at the tip (case 3) stays below deflectionFactor
% times the nominal one. Same problem as B_beam_light_beam_linear.m, but
% in the nonlinear regime. Two shape spaces:
%   m = 2: uniform height and width (xi_H, xi_W)
%   m = 4: + linear height and width tapers (xi_Ht, xi_Wt)
% Four ways to explore the shape space, all with the same reduced basis
% type (vibration modes + modal derivatives) and the same cost:
%   PROM: gradient descent with the PROM sensitivities
%         (optimise_shape_beam_static.m, rebuilds as the fish)
%   FD:   same gradient descent, with central finite differences of ROMs
%         rebuilt at the perturbed shapes (2m+1 ROM builds per gradient)
%   NM:   derivative-free Nelder-Mead (fminsearch) on ROMs rebuilt at each
%         evaluated shape
%   grid: ROM at each point of a 7 x 7 grid (m = 2 only)
% Reference: FOM on the same 7 x 7 grid (FOMgrid, m = 2 only, ~10-15 min),
% i.e. the optimum of the FOM itself up to the grid spacing (also from the
% spline interpolation of the grid).
% Each method uses its own model's nominal deflection for the limit
% (deflectionFactor*delta0 of the ROM, or of the PROM of the shape space),
% as B_beam_light_beam_linear.m; each final design is checked with the
% FOM, delta_FOM(xi*)/delta_FOM(0). Each run is saved when done
% and skipped on a rerun (OVERWRITE = false). Figures and tables are made
% by B_beam_figures.m.
%
% Last modified: 04/12/2026, Mathieu Dubied, ETH Zurich
% ------------------------------------------------------------------------
clear;
close all;
clc
if ~isdeployed && usejava('desktop')
  cd(fileparts(matlab.desktop.editor.getActiveFilename));
end
dataFolder = 'Results/Data/B_beam/LightBeamNonlinear/';
if ~exist(dataFolder, 'dir'), mkdir(dataFolder); end
% methods to run (false: not computed, saved results kept); OVERWRITE:
% recompute the methods to run that are already saved
RUN = struct('PROM', true, 'FD', true, 'NM', true, 'grid', true, 'FOMgrid', true);
OVERWRITE = false;

P = beam_parameters();
nVM = 4;                        % vibration modes in the reduced bases (2 or 4)
tag = sprintf('_VM%d', nVM);    % file suffix: number of VMs
load3 = P.cases(3);             % self-weight + 102 g at the tip
deflectionFactor = 1.2;         % allowed deflection: 1.2*delta0
xiMaxAll = [0.3; 0.3; 0.2; 0.2];            % bounds on [xi_H xi_W xi_Ht xi_Wt]
spaces = {[1 2], [1 2 3 4]};    % active shape parameters (m = 2, m = 4)
if nVM ~= 4, spaces = spaces(1); end        % m = 4 with 4 VMs only
methods = {'PROM', 'FD', 'NM', 'grid', 'FOMgrid'};
xi0s2 = [0 0; 0.25 -0.20; -0.10 0.25].';    % initial shapes for m = 2 (feasible), as B_beam_light_beam_linear.m
epsFD = 0.01;                   % finite difference step (FD)
nGrid = 7;                      % grid points per parameter (grid)
% optimiser (PROM and FD, optimise_shape_beam_static.m), as in
% B_beam_light_beam_linear.m
opt = struct('gStepSize', 0.1, 'muBound', 1000, 'muDelta', 100, ...
    'nRebuild', 5, 'rebuildThreshold', 0.1, 'maxIteration', 200, 'convCrit', 1e-4);

%% NOMINAL DEFLECTION (FOM AND ROM) _______________________________________
% FOM: reference of the final check; ROM: limit of the FD, NM and grid
% methods (the PROM nominal is computed per shape space below)
nomFile = [dataFolder 'B_beam_light_beam_nonlinear_nominal' tag '.mat'];
if isfile(nomFile) && ~OVERWRITE
    load(nomFile, 'delta0', 'delta0ROM');
else
    delta0 = fom_delta(P, [], load3);
    delta0ROM = rom_delta(P, [], nVM, load3);
    save(nomFile, 'delta0', 'delta0ROM', 'deflectionFactor', 'load3');
end
fprintf('Nominal deflection: FOM %.3f mm, ROM %.3f mm (%+.2f %%)\n', delta0*1e3, ...
    delta0ROM*1e3, 100*(delta0ROM/delta0 - 1));

%% OPTIMISATIONS __________________________________________________________
for is = 1:numel(spaces)
    P.shape.active = spaces{is};
    m = numel(P.shape.active);
    [~, nodes0] = beam_mesh(P);
    U = beam_shape_variations(nodes0, P);   % w.r.t. the nominal mesh
    xiMax = xiMaxAll(P.shape.active);
    o = opt; o.xiMax = xiMax;
    o.area = @(xi) volume_ratio(xi, P.shape.active);
    o.dArea = @(xi) volume_ratio_gradient(xi, P.shape.active);
    cost = @(xi, d, dMax) o.area(xi) - sum(log(xiMax - xi) + log(xiMax + xi))/o.muBound ...
        - log(1 - d/dMax)/o.muDelta;
    starts = zeros(m, 1);           % initial shapes: nominal beam
    if m == 2, starts = xi0s2; end  % + two other feasible shapes
    delta0PROM = [];                % PROM nominal of this shape space (if needed)

    for im = 1:numel(methods)
    meth = methods{im};
    if any(strcmp(meth, {'grid', 'FOMgrid'})) && m > 2, continue, end
    nStarts = size(starts, 2);
    if any(strcmp(meth, {'grid', 'FOMgrid'})), nStarts = 1; end
    for r = 1:nStarts
        xi0 = starts(:, r);
        % file of the first (nominal) start as before, _start<r> for the others
        file = sprintf('%sB_beam_light_beam_nonlinear_m%d_%s%s%s.mat', dataFolder, m, meth, ...
            repmat(sprintf('_start%d', r), 1, r > 1), tag);
        if strcmp(meth, 'FOMgrid')          % FOM grid independent of the reduced bases
            file = sprintf('%sB_beam_light_beam_nonlinear_m%d_FOMgrid.mat', dataFolder, m);
        end
        if ~RUN.(meth) || (isfile(file) && ~OVERWRITE), continue, end
        fprintf('\nm = %d, %s, start %s ...\n', m, meth, mat2str(xi0.', 2));

        % limit from the nominal deflection of the method's own model
        if strcmp(meth, 'PROM')
            if isempty(delta0PROM), delta0PROM = prom_delta(P, zeros(m, 1), nVM, U, load3); end
            delta0Model = delta0PROM;
        elseif strcmp(meth, 'FOMgrid')
            delta0Model = delta0;
        else
            delta0Model = delta0ROM;
        end
        deltaMax = deflectionFactor*delta0Model;
        fprintf('Nominal deflection (%s model): %.3f mm, limit %.3f mm\n', meth, ...
            delta0Model*1e3, deltaMax*1e3);

        tStart = tic;
        switch meth
            case 'PROM'
                res = optimise_shape_beam_static(@(xi) prom_delta(P, xi, nVM, U, load3), ...
                    deltaMax, xi0, o);
                res.nBuild = res.nModel;
            case 'FD'
                res = optimise_shape_beam_static(@(xi) rom_fd_delta(P, xi, nVM, load3, epsFD), ...
                    deltaMax, xi0, o);
                res.nBuild = res.nModel*(2*m + 1);
            case 'NM'
                res = nelder_mead(@(xi) rom_delta(P, xi, nVM, load3), ...
                    @(xi, d) cost(xi, d, deltaMax), deltaMax, xiMax, xi0);
            case 'grid'
                res = grid_search(@(xi) rom_delta(P, xi, nVM, load3), o.area, deltaMax, xiMax, nGrid);
            case 'FOMgrid'
                res = grid_search(@(xi) fom_delta(P, xi, load3), o.area, deltaMax, xiMax, nGrid);
        end
        res.time = toc(tStart);
        if strcmp(meth, 'FOMgrid')                          % FOM check
            res.deltaFOM = res.delta(res.grid1 == res.xiStar(1), res.grid2 == res.xiStar(2));
        else
            res.deltaFOM = fom_delta(P, res.xiStar, load3);
        end
        res.areaStar = o.area(res.xiStar);
        res.active = P.shape.active; res.method = meth; res.xi0 = xi0;
        res.delta0Model = delta0Model; res.deltaMax = deltaMax;
        save(file, 'res', 'delta0', 'deltaMax', 'o', 'epsFD');
        fprintf('m = %d, %s, start %s: xi* %s, volume %.3f, delta/delta0 FOM %.3f | %d builds, %.0f s\n', ...
            m, meth, mat2str(xi0.', 2), mat2str(res.xiStar.', 3), res.areaStar, ...
            res.deltaFOM/delta0, res.nBuild, res.time);
    end
    end
end

%% FUNCTIONS ______________________________________________________________
function V = volume_ratio(xi, active)
    % beam volume / nominal volume: integral over s = 2x/L - 1 of
    % (1 + xi_H + xi_Ht*s)*(1 + xi_W + xi_Wt*s), averaged over s in [-1 1]
    x = zeros(4, 1); x(active) = xi;
    V = (1 + x(1))*(1 + x(2)) + x(3)*x(4)/3;
end

function g = volume_ratio_gradient(xi, active)
    x = zeros(4, 1); x(active) = xi;
    g = [1 + x(2); 1 + x(1); x(4)/3; x(3)/3];
    g = g(active);
end

function delta = fom_delta(P, xi, caseStruct)
    % FOM deflection (positive down) of the tracked point for the shape xi
    [meshes, nodes, ~, sets] = beam_mesh(P, xi);
    A = build_FOM_beam(meshes, nodes, sets, caseStruct, P);
    u = static_FOM_beam(A);
    delta = -u(3*sets.trackNode);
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

function [delta, dDelta] = prom_delta(P, xi, nVM, U, caseStruct)
    % PROM built at the shape xi: deflection of the tracked point
    % (positive down) and its static sensitivity w.r.t. xi
    [meshes, nodes, elements, sets] = beam_mesh(P, xi);
    PROM = build_ROM_beam(meshes, nodes, elements, P, nVM, U);
    RC = ROM_case_beam(PROM, meshes, nodes, sets, caseStruct, P);
    zDOF = 3*sets.trackNode;
    delta = -PROM.V(zDOF, :)*RC.qStatic;
    dDelta = -PROM.V(zDOF, :)*static_sensitivity_ROM_beam(PROM, RC);
    fprintf('  PROM at xi = %s: delta = %.4f mm\n', mat2str(xi.', 3), delta*1e3);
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

function res = grid_search(model, area, deltaMax, xiMax, nGrid)
    % deflection on a regular grid (m = 2): best feasible grid point, and
    % optimum of the spline interpolation of the grid (61 x 61)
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
    res.xiStar = [X1(k); X2(k)];
    [F1, F2] = ndgrid(linspace(-xiMax(1), xiMax(1), 61), linspace(-xiMax(2), xiMax(2), 61));
    AF = arrayfun(@(a, b) area([a; b]), F1, F2);
    AF(interpn(g1, g2, delta, F1, F2, 'spline') >= deltaMax) = Inf;
    [~, k] = min(AF(:));
    res.xiInterp = [F1(k); F2(k)]; res.areaInterp = area(res.xiInterp);
    res.grid1 = g1; res.grid2 = g2; res.delta = delta;
    res.nBuild = nGrid^2;
end
