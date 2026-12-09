% ------------------------------------------------------------------------
% B_finger_force.m
%
% Description: Soft finger (finger_parameters.m), shape optimisation for
% the force the finger can apply: the finger, bent upwards by the muscle at
% the actuation level P.finger.a, pushes against a vertical (downward) tip
% force P.finger.tipForce (object, close to the blocked force of the
% nominal finger, no gravity). The vertical tip displacement under both
% loads should be as large as possible:
%   minimise    J(xi) = -w_tip(xi) [mm]   (tip: top edge, middle node)
%   subject to  |xi| <= P.finger.xiMax
% with xi the relative changes of the passive layer thickness at the clamp
% and at mid-length (beam_shape_variations.m, variations 5 and 7, bottom
% face moved, muscle layer unchanged). Optimiser
% optimise_shape_finger_static.m (no constraint), with
%   PROM: first-order model of the PROM (VM + MD + DS) rebuilt at the
%         current shape (static_sensitivity_ROM_finger.m), from the
%         nominal shape and two other initial shapes
%   FD:   geometry-specific ROMs (basis of the PROM, VM + MD + DS, built
%         at each shape), gradient from central finite differences of
%         rebuilt ROMs (2m+1 ROM builds per model call)
%   NM:   derivative-free Nelder-Mead (fminsearch) on the same ROMs and
%         the same cost with the bound barriers (one ROM build per
%         evaluation)
% Gradient check: PROM gradient against the ROM and FOM central finite
% differences, at the nominal shape and at the PROM optimum. FOM check:
% tip displacement of the nominal and final shapes. Force capacity
% (FOM): tip force with the same tip displacement as the nominal design,
% and blocked force (tip displacement zero), of the nominal and optimal
% shapes. Each part is saved when done and skipped on a rerun
% (OVERWRITE = false).
%
% Last modified: 08/12/2026, Mathieu Dubied, ETH Zurich
% ------------------------------------------------------------------------
clear;
close all;
clc
if ~isdeployed && usejava('desktop')
  cd(fileparts(matlab.desktop.editor.getActiveFilename));
end
dataFolder = 'Results/Data/B_finger/Force/';
if ~exist(dataFolder, 'dir'), mkdir(dataFolder); end
% parts to run (false: not computed, saved results kept); OVERWRITE:
% recompute the parts to run that are already saved
RUN = struct('PROM', true, 'FD', true, 'NM', true, 'gradCheck', true, 'FOM', true, 'capacity', true);
OVERWRITE = true;

%% PROBLEM ________________________________________________________________
epsFD = 0.01;                   % finite difference step (FD, gradient check)
opt = struct('gStepSize', 3e-3, 'muBound', 100, 'nRebuild', 4, 'rebuildThreshold', 0.1, ...
    'maxIteration', 60, 'convCrit', 1e-3, 'convCritRel', 2e-3, 'muDelta', 1);

P = finger_parameters(beam_parameters());
[~, nodes0, elements, sets0] = beam_mesh(P);
[~, muscle] = finger_parameters(P, elements, nodes0);          % nominal muscle set
opt.xiMax = P.finger.xiMax;
F = struct('P', P, 'elements', elements, 'muscle', muscle, ...
    'U', beam_shape_variations(nodes0, P), 'tip', sets0.tipTopEdge(ceil(end/2)));
xi0 = zeros(numel(P.shape.active), 1);
xi0s = [xi0, [-0.2; 0.3], [0.3; -0.3]];    % initial shapes of the PROM (nominal first)

%% PROM ___________________________________________________________________
% one run per initial shape; file of the nominal start without suffix,
% _start<r> for the others
fileStart = @(r) sprintf('%sB_finger_force_PROM%s.mat', dataFolder, repmat(sprintf('_start%d', r), 1, r > 1));
for r = 1:size(xi0s, 2)
    file = fileStart(r);
    if ~RUN.PROM || (isfile(file) && ~OVERWRITE), continue, end
    outPROM = optimise_shape_finger_static(@(xi) prom_model(F, xi), Inf, xi0s(:, r), opt);
    outPROM.xi0 = xi0s(:, r);
    fprintf('PROM, start %s: xi* %s | w_tip %.2f mm | %d iterations, %d PROM builds, %.1f min\n', ...
        mat2str(xi0s(:, r).', 2), mat2str(outPROM.xiStar.', 3), -outPROM.J(end), size(outPROM.xi, 2) - 1, ...
        outPROM.nModel, outPROM.time/60);
    save(file, 'outPROM', 'F', 'opt')
end

%% ROM FINITE DIFFERENCES _________________________________________________
file = [dataFolder 'B_finger_force_FD.mat'];
if RUN.FD && (~isfile(file) || OVERWRITE)
    outFD = optimise_shape_finger_static(@(xi) rom_fd_model(F, xi, epsFD), Inf, xi0, opt);
    fprintf('FD: xi* %s | w_tip %.2f mm | %d iterations, %d ROM builds, %.1f min\n', ...
        mat2str(outFD.xiStar.', 3), -outFD.J(end), size(outFD.xi, 2) - 1, ...
        outFD.nModel*(2*numel(xi0) + 1), outFD.time/60);
    save(file, 'outFD', 'F', 'opt', 'epsFD')
end

%% NELDER-MEAD ____________________________________________________________
file = [dataFolder 'B_finger_force_NM.mat'];
if RUN.NM && (~isfile(file) || OVERWRITE)
    tStart = tic;
    outNM = nelder_mead(@(xi) rom_eval(F, xi), opt.xiMax, opt.muBound, xi0);
    outNM.time = toc(tStart);
    fprintf('NM: xi* %s | %d ROM builds, %.1f min\n', mat2str(outNM.xiStar.', 3), outNM.nBuild, outNM.time/60);
    save(file, 'outNM', 'F', 'opt')
end

%% GRADIENT CHECK (PROM vs ROM AND FOM FINITE DIFFERENCES) ________________
file = [dataFolder 'B_finger_force_gradCheck.mat'];
if RUN.gradCheck && (~isfile(file) || OVERWRITE)
    S = load([dataFolder 'B_finger_force_PROM.mat'], 'outPROM');
    check.xi = [xi0, S.outPROM.xiStar];
    for k = 1:size(check.xi, 2)
        xi = check.xi(:, k);
        mP = prom_model(F, xi);
        mR = rom_fd_model(F, xi, epsFD);
        mF = fom_fd_model(F, xi, epsFD);
        [check.J(k), check.dJ(:, k)] = mP.approx(xi);
        [~, check.dJROM(:, k)] = mR.approx(xi);
        [check.JFOM(k), check.dJFOM(:, k)] = mF.approx(xi);
        fprintf('xi = %s: w_tip PROM %.3f, FOM %.3f mm | dw/dxi PROM %s, ROM FD %s, FOM FD %s\n', ...
            mat2str(xi.', 3), -check.J(k), -check.JFOM(k), mat2str(-check.dJ(:, k).', 4), ...
            mat2str(-check.dJROM(:, k).', 4), mat2str(-check.dJFOM(:, k).', 4));
    end
    save(file, 'check', 'epsFD')
end

%% FOM CHECK OF THE FINAL DESIGNS _________________________________________
% nominal design and final designs of the saved optimisations (PROM from
% each initial shape, FD, NM); designs saved after the check are added to
% it
file = [dataFolder 'B_finger_force_FOM.mat'];
designs = {'nominal', xi0};
for meth = {'PROM', 'FD', 'NM'}
    fileM = [dataFolder 'B_finger_force_' meth{1} '.mat'];
    if isfile(fileM)
        S = load(fileM, ['out' meth{1}]);
        designs(end+1, :) = {meth{1}, S.(['out' meth{1}]).xiStar}; %#ok<SAGROW>
    end
end
for r = 2:size(xi0s, 2)                     % PROM from the other initial shapes
    if isfile(fileStart(r))
        S = load(fileStart(r), 'outPROM');
        designs(end+1, :) = {sprintf('PROM start%d', r), S.outPROM.xiStar}; %#ok<SAGROW>
    end
end
if RUN.FOM
    fom = struct('names', {{}}, 'xi', zeros(numel(xi0), 0), 'w', [], 'u', {{}});
    if isfile(file) && ~OVERWRITE, load(file, 'fom'); end
    for k = 1:size(designs, 1)
        if ismember(designs{k, 1}, fom.names), continue, end
        fom.names{end+1} = designs{k, 1}; fom.xi(:, end+1) = designs{k, 2};
        [fom.w(end+1), fom.u{end+1}] = fom_eval(F, designs{k, 2});
        fprintf('FOM %-8s xi = %s: w_tip %.2f mm\n', designs{k, 1}, mat2str(designs{k, 2}.', 3), fom.w(end));
        save(file, 'fom')
    end
end

%% FORCE CAPACITY OF THE NOMINAL AND OPTIMAL DESIGNS (FOM) _______________
% tip force with the same tip displacement as the nominal design under
% P.finger.tipForce, and blocked force (tip displacement zero), at the
% actuation level P.finger.a: secant iterations on the tip force; designs
% of the FOM check (PROM from the nominal shape only) that are not yet
% evaluated are added
file = [dataFolder 'B_finger_force_capacity.mat'];
if RUN.capacity && isfile([dataFolder 'B_finger_force_FOM.mat'])
    S = load([dataFolder 'B_finger_force_FOM.mat'], 'fom');
    wTargets = [S.fom.w(1), 0];                 % nominal tip displacement, blocked
    cap = struct('names', {{}}, 'xi', zeros(numel(xi0), 0), 'wTargets', wTargets, 'force', zeros(0, 2));
    if isfile(file) && ~OVERWRITE, load(file, 'cap'); end
    for k = 1:numel(S.fom.names)
        if ismember(S.fom.names{k}, cap.names) || contains(S.fom.names{k}, 'start'), continue, end
        cap.names{end+1} = S.fom.names{k}; cap.xi(:, end+1) = S.fom.xi(:, k);
        for t = 1:2
            cap.force(numel(cap.names), t) = force_for_displacement(F, S.fom.xi(:, k), wTargets(t));
        end
        fprintf('Capacity %-8s xi = %s: F(w_tip = %.2f mm) = %.4f N, blocked force %.4f N\n', ...
            cap.names{end}, mat2str(cap.xi(:, end).', 3), wTargets(1), cap.force(end, 1), cap.force(end, 2));
        save(file, 'cap')
    end
end

%% FUNCTIONS ______________________________________________________________
function Fw = force_for_displacement(F, xi, wTarget)
    % FOM: tip force [N] for which the tip displacement is wTarget [mm] at
    % the actuation level P.finger.a (secant iterations from the design
    % force, each equilibrium continued from the previous one)
    P = F.P; a = P.finger.a;
    [meshes, nodes, ~, sets] = beam_mesh(P, xi);
    A = build_FOM_beam(meshes, nodes, sets, P.cases(1), P);
    actu = compute_actuation_tensors_FOM(A, F.muscle, P.finger.direction);
    ft = finger_loads(meshes, nodes, sets, P);
    f = [P.finger.tipForce, 1.1*P.finger.tipForce];
    u = static_FOM_finger(A, actu, a, f(1)*ft, 10);
    w = u(3*F.tip)*1e3;
    for it = 1:8
        u = static_FOM_finger(A, actu, a, f(end)*ft, 5, u, a, f(end-1)*ft);
        w(end+1) = u(3*F.tip)*1e3; %#ok<AGROW>
        if abs(w(end) - wTarget) < 1e-3, break, end
        f(end+1) = f(end) - (w(end) - wTarget)*(f(end) - f(end-1))/(w(end) - w(end-1)); %#ok<AGROW>
    end
    Fw = f(end);
end

function mdl = prom_model(F, xi)
    % PROM rebuilt at xi: first-order model of the cost J = -w_tip [mm]
    P = F.P;
    [meshes, nodes, ~, sets] = beam_mesh(P, xi);
    PROM = build_ROM_finger(meshes, nodes, F.elements, sets, P, F.muscle, P.finger.nVM, F.U);
    q = static_ROM_finger(PROM, P.finger.a, P.finger.tipForce*PROM.ft);
    S = static_sensitivity_ROM_finger(PROM, q, P.finger.a);
    w = PROM.V(3*F.tip, :)*q*1e3;
    dw = PROM.V(3*F.tip, :)*S*1e3;
    mdl.approx = @(xiNew) linear_model(-w, -dw.', xi, xiNew);
end

function J = rom_eval(F, xi)
    % geometry-specific ROM at xi (basis of the PROM: VM + MD + DS, without
    % shape derivatives): cost J = -w_tip [mm]
    P = F.P;
    [meshes, nodes, ~, sets] = beam_mesh(P, xi);
    ROM = build_ROM_finger(meshes, nodes, F.elements, sets, P, F.muscle, P.finger.nVM, F.U, false);
    q = static_ROM_finger(ROM, P.finger.a, P.finger.tipForce*ROM.ft);
    J = -ROM.V(3*F.tip, :)*q*1e3;
end

function [w, u] = fom_eval(F, xi)
    % FOM at xi: tip displacement [mm] and displacement field
    P = F.P;
    [meshes, nodes, ~, sets] = beam_mesh(P, xi);
    A = build_FOM_beam(meshes, nodes, sets, P.cases(1), P);
    actu = compute_actuation_tensors_FOM(A, F.muscle, P.finger.direction);
    u = static_FOM_finger(A, actu, P.finger.a, P.finger.tipForce*finger_loads(meshes, nodes, sets, P), 10);
    w = u(3*F.tip)*1e3;
end

function mdl = rom_fd_model(F, xi, epsFD)
    % ROM at xi and central finite differences of rebuilt ROMs, cost
    % linearised (2m+1 ROM builds)
    mdl = fd_model(@(x) rom_eval(F, x), xi, epsFD);
end

function mdl = fom_fd_model(F, xi, epsFD)
    % FOM at xi and central finite differences (2m+1 FOM solutions)
    mdl = fd_model(@(x) -fom_eval(F, x), xi, epsFD);
end

function mdl = fd_model(evaluate, xi, epsFD)
    % cost at xi and its central finite difference gradient, linear model
    m = numel(xi);
    J0 = evaluate(xi);
    dJ = zeros(m, 1);
    for j = 1:m
        e = zeros(m, 1); e(j) = epsFD;
        dJ(j) = (evaluate(xi + e) - evaluate(xi - e))/(2*epsFD);
    end
    mdl.approx = @(xiNew) linear_model(J0, dJ, xi, xiNew);
end

function res = nelder_mead(evaluate, xiMax, muBound, xi0)
    % derivative-free Nelder-Mead (fminsearch) on the cost with the log
    % barriers of the bounds, in the variables 1 + xi (fminsearch starts
    % with 5 % steps), one ROM build per evaluation
    evals = [];
    function L = f(z)
        xi = z - 1;
        if any(abs(xi) >= xiMax), L = Inf; J = NaN;
        else
            J = evaluate(xi);
            L = J - sum(log(xiMax - xi) + log(xiMax + xi))/muBound;
        end
        evals(:, end+1) = [xi; L; J];
    end
    optsNM = optimset('TolX', 1e-3, 'TolFun', 1e-4, 'MaxFunEvals', 400, 'Display', 'off');
    z = fminsearch(@f, 1 + xi0, optsNM);
    m = numel(xi0);
    res.xiStar = z - 1;
    res.xiEval = evals(1:m, :); res.LEval = evals(m+1, :); res.JEval = evals(m+2, :);
    res.nBuild = nnz(~isnan(res.JEval));
end

function [J, dJ] = linear_model(J0, dJ, xi, xiNew)
    % first-order model of the cost around xi
    J = J0 + dJ.'*(xiNew - xi);
end
