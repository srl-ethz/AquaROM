% ------------------------------------------------------------------------
% B_fish_FD_ROM_comparison.m
%
% Description: Reviewer comparison for the fish: shape optimisation SO1
% (8086 elements, 3 parameters, settings of B_fish_shape_optimisation.m), from
% the nominal shape, with the same cost (swimming distance and log
% barriers) explored in three ways:
%   PROM: gradient from the PROM sensitivities (optimise_shape_3D.m)
%   FD:   same optimiser, gradient from central finite differences of
%         geometry-specific ROMs (optimise_shape_3D_FD.m, 2m+1 ROM builds
%         and simulations per model state)
%   NM:   derivative-free Nelder-Mead (fminsearch) on geometry-specific
%         ROMs, one ROM build and simulation per evaluation
% The PROM run is repeated here so that all timings come from the same
% machine and session. All final designs (and the nominal and published
% SO1 shapes) are evaluated with a ROM built at the shape, as a common
% reference. Results go to Results/Data/B_fish/ (SO1_<method>.mat, the
% results of B_fish_shape_optimisation.m are not touched). Each method is saved when done
% and skipped on a rerun (OVERWRITE = false).
%
% Last modified: 04/12/2026, Mathieu Dubied, ETH Zurich
% ------------------------------------------------------------------------
clear;
close all;
clc
if ~isdeployed && usejava('desktop')
  cd(fileparts(matlab.desktop.editor.getActiveFilename));
end
dataFolder = 'Results/Data/B_fish/';
if ~exist(dataFolder, 'dir'), mkdir(dataFolder); end
% methods to run (false: not computed, saved results kept); OVERWRITE:
% recompute the methods to run that are already saved
RUN = struct('PROM', true, 'FD', true, 'NM', true, 'check', true);
OVERWRITE = false;

%% MODEL AND SO1 SETTINGS (as B_fish_shape_optimisation.m) _____________________
load('parameters.mat')
n_elements = 8086;
filename = strcat('InputFiles/3d_rectangle_', num2str(n_elements), 'el');
[MeshNominal, nodes, elements, nsetBC, esetBC] = create_mesh(filename, myElementConstructor, propRigid);
[Lx, Ly, Lz] = mesh_dimensions_3D(nodes);
kActu = 3.0*1e4;
[y_thinFish,z_smallFish,z_tail,z_head] = shape_variations_3D(nodes,Lx,Ly,Lz);
U = [z_tail,z_head,y_thinFish];
A = kron(eye(3), [1; -1]);
b = [0.5;0.5;0.5;0.5;0.15;0.15];
h = 0.02;
tmax = 2.0;
opt = struct('maxIteration', 40, 'convCrit', 0.004, 'convCritRel', 3e-3, ...
    'barrierParam', 10*ones(1, length(b)), 'gStepSize', 0.0004, 'nRebuild', 8, ...
    'rebuildThreshold', 0.15, 'wSize', 5, 'USEJULIA', 1);
epsFD = 0.01;                   % finite difference step (FD)
maxEvalNM = 120;                % maximum number of ROM evaluations (NM)
xiPublished = [-0.496; 0.292; 0.149];   % SO1 of the paper (previous optimiser)

%% PROM (optimise_shape_3D.m, rerun) ______________________________________
file = [dataFolder 'SO1_PROM_rerun.mat'];
if RUN.PROM && (~isfile(file) || OVERWRITE)
    tStart = tic;
    outPROM = optimise_shape_3D(myElementConstructor,nsetBC, ...
        nodes,elements,muscleBoundaries,kActu,U,h,tmax,A,b, ...
        'FORMULATION',FORMULATION,'VOLUME',VOLUME, ...
        'maxIteration',opt.maxIteration,'convCrit',opt.convCrit, ...
        'convCritRel',opt.convCritRel,'barrierParam',opt.barrierParam, ...
        'gStepSize',opt.gStepSize,'nRebuild',opt.nRebuild, ...
        'rebuildThreshold',opt.rebuildThreshold,'wSize',opt.wSize, ...
        'USEJULIA',opt.USEJULIA,'paramInit',[]);
    outPROM.time = toc(tStart);
    close all
    fprintf('PROM: xi* %s | %d iterations, %d PROM builds, %.1f min\n', mat2str(outPROM.xiStar.', 3), ...
        size(outPROM.xiEvo, 2) - 1, outPROM.nIt, outPROM.time/60);
    save(file, 'outPROM')
end

%% ROM FINITE DIFFERENCES (optimise_shape_3D_FD.m) ________________________
file = [dataFolder 'SO1_FD.mat'];
if RUN.FD && (~isfile(file) || OVERWRITE)
    tStart = tic;
    outFD = optimise_shape_3D_FD(myElementConstructor,nsetBC,nodes,elements, ...
        muscleBoundaries,kActu,U,h,tmax,A,b,epsFD,opt);
    outFD.time = toc(tStart);
    fprintf('FD: xi* %s | %d iterations, %d ROM builds, %.1f min\n', mat2str(outFD.xiStar.', 3), ...
        size(outFD.xiEvo, 2) - 1, outFD.nROM, outFD.time/60);
    save(file, 'outFD', 'epsFD')
end

%% ROM NELDER-MEAD (fminsearch) ___________________________________________
file = [dataFolder 'SO1_NM.mat'];
if RUN.NM && (~isfile(file) || OVERWRITE)
    tStart = tic;
    romCost = @(xi) optimise_shape_3D_FD(myElementConstructor,nsetBC,nodes,elements, ...
        muscleBoundaries,kActu,U,h,tmax,A,b,epsFD,setfield(opt, 'evaluate', xi));
    outNM = nelder_mead(romCost, A, b, opt.barrierParam, zeros(3, 1), maxEvalNM);
    outNM.time = toc(tStart);
    fprintf('NM: xi* %s | %d ROM builds, %.1f min\n', mat2str(outNM.xiStar.', 3), ...
        outNM.nROM, outNM.time/60);
    save(file, 'outNM', 'maxEvalNM')
end

%% COMMON CHECK: ROM AT THE FINAL SHAPES __________________________________
file = [dataFolder 'SO1_check.mat'];
if RUN.check && (~isfile(file) || OVERWRITE)
    load([dataFolder 'SO1_PROM_rerun.mat'], 'outPROM');
    load([dataFolder 'SO1_FD.mat'], 'outFD');
    load([dataFolder 'SO1_NM.mat'], 'outNM');
    o = opt; o.evaluate = [zeros(3, 1), xiPublished, outPROM.xiStar, outFD.xiStar, outNM.xiStar];
    check = optimise_shape_3D_FD(myElementConstructor,nsetBC,nodes,elements, ...
        muscleBoundaries,kActu,U,h,tmax,A,b,epsFD,o);
    check.names = {'nominal', 'published', 'PROM', 'FD', 'NM'};
    save(file, 'check')
end

%% SUMMARY ________________________________________________________________
load([dataFolder 'SO1_PROM_rerun.mat'], 'outPROM');
load([dataFolder 'SO1_FD.mat'], 'outFD');
load([dataFolder 'SO1_NM.mat'], 'outNM');
load([dataFolder 'SO1_check.mat'], 'check');
fprintf('\nSO1, PROM vs ROM finite differences (eps = %.2f) vs ROM Nelder-Mead\n', epsFD);
fprintf('Gradient at the nominal shape (no barrier): PROM %s | ROM FD %s\n', ...
    mat2str(outPROM.nablaEvo(:, 2).', 4), mat2str(outFD.nablaEvo(:, 2).', 4));
fprintf('method | iterations | builds + simulations | time [min] | xi*\n');
fprintf('PROM   | %3d | %3d PROM | %6.1f | %s\n', size(outPROM.xiEvo, 2) - 1, ...
    outPROM.nIt, outPROM.time/60, mat2str(outPROM.xiStar.', 3));
fprintf('ROM FD | %3d | %3d ROM  | %6.1f | %s\n', size(outFD.xiEvo, 2) - 1, ...
    outFD.nROM, outFD.time/60, mat2str(outFD.xiStar.', 3));
fprintf('ROM NM |   - | %3d ROM  | %6.1f | %s\n', outNM.nROM, outNM.time/60, mat2str(outNM.xiStar.', 3));
fprintf('Mean time per ROM build + simulation: %.1f s\n', mean(outFD.tROM));
fprintf('ROM cost (w/o barriers, lower = swims further):\n');
for i = 1:numel(check.cost)
    fprintf('   %-9s %.4f\n', check.names{i}, check.cost(i));
end

%% FUNCTIONS ______________________________________________________________
function out = nelder_mead(romCost, A, b, barrierParam, xi0, maxEval)
    % derivative-free Nelder-Mead on the cost of the optimisation (ROM cost
    % + log barriers), in the variables 1 + xi (fminsearch starts with 5 %
    % steps), one ROM build and simulation per evaluation; infeasible
    % shapes get an infinite cost without a ROM evaluation
    evals = [];
    function L = f(z)
        xi = z - 1;
        if any(A*xi >= b)
            L = Inf; c = NaN;
        else
            r = romCost(xi);
            c = r.cost;
            L = c - sum(1./barrierParam(:).*log(b - A*xi));
        end
        evals(:, end+1) = [xi; L; c];
    end
    optsNM = optimset('TolX', 1e-3, 'TolFun', 1e-2, 'MaxFunEvals', maxEval, 'Display', 'iter');
    z = fminsearch(@f, 1 + xi0, optsNM);
    m = numel(xi0);
    out.xiStar = z - 1;
    out.xiEval = evals(1:m, :); out.LEval = evals(m+1, :); out.costEval = evals(m+2, :);
    out.nROM = nnz(~isnan(out.costEval));
    out.L = cummin(out.LEval);              % best cost so far, per evaluation
end
