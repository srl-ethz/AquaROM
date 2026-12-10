% ------------------------------------------------------------------------
% B_fish_numerical_values.m
%
% Description: Numerical values of the fish shape optimisations SO1-SO6
% reported in the paper, read from the saved results (no computation):
%   1. optimisation settings and parameter bounds of SO1-SO6 (settings of
%      B_fish_shape_optimisation.m, not stored in the result files)
%   2. results: swimming distance of the nominal and optimal shapes (gain),
%      PROM builds, time, time per build, optimal parameters
%   3. PROM gradient of the cost (without barriers) at the nominal shape,
%      scaled by the half-range of each parameter (first-order ranking of
%      the shape variations)
%   4. comparison of SO1 with ROM finite differences (FD) and Nelder-Mead
%      (NM) (B_fish_FD_ROM_comparison.m)
% The values are printed and written to
% Results/Data/B_fish/B_fish_numerical_values.txt.
%
% Last modified: 10/12/2026, Mathieu Dubied, ETH Zurich
% ------------------------------------------------------------------------
clear;
close all;
clc
if ~isdeployed && usejava('desktop')
  cd(fileparts(matlab.desktop.editor.getActiveFilename));
end
dataFolder = 'Results/Data/B_fish/';
outFile = [dataFolder 'B_fish_numerical_values.txt'];
fid = fopen(outFile, 'w');
out = @(varargin) cellfun(@(f) fprintf(f, varargin{:}), {1, fid}, 'UniformOutput', false);   % screen and file
out('Fish shape optimisation SO1-SO6: numerical values\n');

%% 1. SETTINGS AND BOUNDS (B_fish_shape_optimisation.m) ___________________
% shape variations (indices of Fig. 14), upper and lower bounds, and
% optimiser settings: gStepSize (gamma), barrierParam (barrier weight
% 1/barrierParam), convCrit (parameter change), convCritRel (relative cost
% change), rebuildThreshold (delta), nRebuild
SO = struct('name', {'SO1', 'SO2', 'SO3', 'SO4', 'SO5', 'SO6'}, ...
    'file', {'SO1_8086_el_kActu_30000.000', 'SO2_8086_el_kActu_30000.000', 'SO3_8086_el_kActu_30000.000', ...
             'SO4_16009_el_kActu_27500.000', 'SO5_16009_el_kActu_27500.000', 'SO6_16009_el_kActu_27500.000'}, ...
    'idx', {[1 2 3], [1 2 4 5 6], [1 2 4 5 6 7 8 9], [1 2 3], [1 2 4 5 6], [1 2 4 5 6 7 8 9]}, ...
    'ub', {[0.5 0.5 0.15], [0.5 0.5 0.4 0.5 0.5], [0.5 0.5 0.3 0.4 0.4 0.25 0.25 0.2], ...
           [0.5 0.5 0.15], [0.5 0.5 0.4 0.5 0.5], [0.5 0.5 0.3 0.4 0.4 0.25 0.25 0.2]}, ...
    'lb', {-[0.5 0.5 0.15], -[0.5 0.5 0.4 0.5 0.5], -[0.5 0.5 0.3 0.4 0.4 0.25 0.25 0.01], ...
           -[0.5 0.5 0.15], -[0.5 0.5 0.4 0.5 0.5], -[0.5 0.5 0.3 0.4 0.4 0.25 0.25 0.01]}, ...
    'gStepSize', {4e-4, 5e-4, 3e-4, 2e-4, 2e-4, 3e-4}, ...
    'barrierParam', {10, 2, 2, 10, 2, 1}, ...
    'convCrit', {0.004, 0.01, 0.015, 0.002, 0.004, 0.015});
convCritRel = 3e-3; rebuildThreshold = 0.15; nRebuild = 8;
out('\n=== 1. Settings (all: delta = %.2f, rebuild every %d iterations, relative cost criterion %.0e) ===\n', ...
    rebuildThreshold, nRebuild, convCritRel);
for i = 1:numel(SO)
    out('%s: gamma %.0e, barrier weight 1/%g = %.2f, parameter criterion %.3f\n', SO(i).name, ...
        SO(i).gStepSize, SO(i).barrierParam, 1/SO(i).barrierParam, SO(i).convCrit);
end

%% 2. RESULTS _____________________________________________________________
out('\n=== 2. Results ===\n');
out('case | x nominal [cm] | x optimal [cm] | gain | builds | time [min] | time/build [min] | xi*\n');
res = cell(1, numel(SO));
for i = 1:numel(SO)
    S = load([dataFolder SO(i).file '.mat']); fn = fieldnames(S); o = S.(fn{1}); res{i} = o;
    out('%s | %5.2f | %5.2f | %4.2f | %d | %5.2f | %4.2f | %s\n', SO(i).name, 100*o.xEvo(1), ...
        100*o.xEvo(end), o.xEvo(end)/o.xEvo(1), o.nIt, o.tOpti, o.tPerIt, mat2str(o.xiStar(:).', 3));
end

%% 3. SCALED GRADIENT AT THE NOMINAL SHAPE ________________________________
% gradient of the cost without the barriers at the first iteration (nominal
% shape), times the half-range of each parameter; the stored gradient
% includes the barriers -1/barrierParam*(log(ub - xi) + log(xi - lb)),
% whose derivative at xi = 0, (1/ub + 1/lb)/barrierParam, is subtracted
out('\n=== 3. Cost gradient (without barriers) at the nominal shape x half-range of each parameter ===\n');
for i = 1:numel(SO)
    g = res{i}.nablaEvo(:, 2).' - (1./SO(i).ub + 1./SO(i).lb)/SO(i).barrierParam;
    s = g.*(SO(i).ub - SO(i).lb)/2;
    out('%s: ', SO(i).name);
    for j = 1:numel(g)
        out('xi%d %+.1f (bounds %g, %g)%s', SO(i).idx(j), s(j), SO(i).lb(j), SO(i).ub(j), repmat(' | ', 1, j < numel(g)));
    end
    out('\n');
end

%% 4. SO1: PROM VS ROM FD VS NELDER-MEAD __________________________________
file = [dataFolder 'SO1_check.mat'];
if isfile(file)
    load([dataFolder 'SO1_PROM_rerun.mat'], 'outPROM');
    load([dataFolder 'SO1_FD.mat'], 'outFD');
    load([dataFolder 'SO1_NM.mat'], 'outNM');
    load(file, 'check');
    out('\n=== 4. SO1: PROM vs ROM finite differences vs Nelder-Mead (B_fish_FD_ROM_comparison.m) ===\n');
    out('PROM:   %3d PROM builds, %5.1f min, xi* %s\n', outPROM.nIt, outPROM.time/60, mat2str(outPROM.xiStar(:).', 3));
    out('ROM FD: %3d ROM builds,  %5.1f min, xi* %s\n', outFD.nROM, outFD.time/60, mat2str(outFD.xiStar(:).', 3));
    out('ROM NM: %3d ROM builds,  %5.1f min, xi* %s\n', outNM.nROM, outNM.time/60, mat2str(outNM.xiStar(:).', 3));
    c = check.cost(strcmp(check.names, 'PROM') | strcmp(check.names, 'FD') | strcmp(check.names, 'NM'));
    out('ROM cost at the final shapes (PROM, FD, NM): %s, max. difference %.2f %%\n', mat2str(c, 5), ...
        100*(max(c) - min(c))/abs(min(c)));
    out('Time ratio vs PROM: FD x %.1f, NM x %.1f\n', outFD.time/outPROM.time, outNM.time/outPROM.time);
end

fclose(fid);
fprintf('\nWritten to %s\n', outFile);
