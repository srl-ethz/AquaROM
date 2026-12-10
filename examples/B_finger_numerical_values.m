% ------------------------------------------------------------------------
% B_finger_numerical_values.m
%
% Description: Numerical values of the soft finger shape optimisation
% reported in the paper, read from the saved results (no computation):
%   1. setup (finger_parameters.m): geometry, layers, actuation, tip
%      force, shape variations (thickness changes of the passive layer at
%      the bounds), size of the reduced basis
%   2. PROM optimisation from the three initial shapes
%      (B_finger_force.m): final shape, model and FOM tip displacement,
%      iterations, PROM builds, time
%   3. FOM check and force capacity (B_finger_force.m): tip displacement
%      of the nominal and final shapes, tip force at the nominal tip
%      displacement and blocked force
%   4. gradient check (B_finger_force.m): PROM gradient against ROM and
%      FOM central finite differences, at the nominal shape and at the
%      PROM optimum
%   5. comparison with ROM finite differences (FD) and Nelder-Mead (NM),
%      from the nominal shape
%   6. FOM grid (B_finger_grid.m): best point and interpolated optimum
% The values are printed and written to
% Results/Data/B_finger/B_finger_numerical_values.txt.
%
% Last modified: 09/12/2026, Mathieu Dubied, ETH Zurich
% ------------------------------------------------------------------------
clear;
close all;
clc
if ~isdeployed && usejava('desktop')
  cd(fileparts(matlab.desktop.editor.getActiveFilename));
end
dataFolder = 'Results/Data/B_finger/';
forceFolder = [dataFolder 'Force/'];
gridFolder = [dataFolder 'Grid/'];
outFile = [dataFolder 'B_finger_numerical_values.txt'];
fid = fopen(outFile, 'w');
out = @(varargin) cellfun(@(f) fprintf(f, varargin{:}), {1, fid}, 'UniformOutput', false);   % screen and file
out('Soft finger, shape optimisation: numerical values\n');

%% 1. SETUP _______________________________________________________________
P = finger_parameters(beam_parameters());
m = numel(P.shape.active);
nVM = P.finger.nVM;
hPass = P.geom.H - P.finger.hMuscle;
xiM = P.finger.xiMax;
out('\n=== 1. Setup ===\n');
out('Block: %.0f x %.0f x %.0f mm (L x W x H), passive layer %.0f mm, muscle layer %.0f mm\n', ...
    [P.geom.L, P.geom.W, P.geom.H, hPass, P.finger.hMuscle]*1e3);
out('Mesh: %d x %d x %d %s elements\n', P.mesh.nx, P.mesh.ny, P.mesh.nz, P.mesh.elementType);
out('Actuation (active stress): %.0f kPa, tip force: %.3f N (downward, top edge of the tip)\n', ...
    P.finger.a*1e-3, P.finger.tipForce);
out('Shape bounds: |xi| <= %.2f\n', xiM);
out('xi_base = %.2f: passive layer thickness change at the clamp %+.1f mm (%+.0f %%), zero at the tip\n', ...
    xiM, 1.5*xiM*hPass*1e3, 150*xiM);
out('xi_mid  = %.2f: passive layer thickness change at mid-length %+.1f mm (%+.0f %%), zero at clamp and tip\n', ...
    xiM, xiM*hPass*1e3, 100*xiM);
out('Reduced basis: %d VMs + %d MDs + %d PSs = %d vectors\n', nVM, nVM*(nVM + 1)/2, nVM*m, ...
    nVM + nVM*(nVM + 1)/2 + nVM*m);

%% 2. PROM OPTIMISATION FROM THE THREE INITIAL SHAPES _____________________
load([forceFolder 'B_finger_force_FOM.mat'], 'fom');
wFOM = @(name) fom.w(strcmp(fom.names, name));
out('\n=== 2. PROM optimisation ===\n');
S = load([forceFolder 'B_finger_force_PROM.mat'], 'opt'); opt = S.opt;
out('Optimiser: gamma %g, barrier weight 1/%g, delta %g, rebuild every %d iterations, parameter criterion %g, relative cost criterion %g\n', ...
    opt.gStepSize, opt.muBound, opt.rebuildThreshold, opt.nRebuild, opt.convCrit, opt.convCritRel);
startNames = {'PROM', 'PROM start2', 'PROM start3'};
tPROM = zeros(1, 3); nPROM = zeros(1, 3);
for r = 1:3
    file = sprintf('%sB_finger_force_PROM%s.mat', forceFolder, repmat(sprintf('_start%d', r), 1, r > 1));
    S = load(file, 'outPROM'); o = S.outPROM;
    tPROM(r) = o.time/60; nPROM(r) = o.nModel;
    out('Start %d, xi0 = [%+.2f %+.2f]: xi* = [%+.3f %+.3f], w_tip PROM %.2f mm, FOM %.2f mm | %d iterations, %d PROM builds, %.1f min\n', ...
        r, o.xi(:, 1), o.xi(:, end), -o.J(end), wFOM(startNames{r}), size(o.xi, 2) - 1, o.nModel, o.time/60);
end
wAll = fom.w(~strcmp(fom.names, 'nominal'));
out('Final FOM tip displacement over all optimisers: %.2f to %.2f mm (range %.2f mm)\n', ...
    min(wAll), max(wAll), max(wAll) - min(wAll));
xiAll = fom.xi(:, ~strcmp(fom.names, 'nominal'));
out('Final xi_base over all optimisers: %.3f to %.3f | xi_mid: %+.3f to %+.3f\n', ...
    min(xiAll(1, :)), max(xiAll(1, :)), min(xiAll(2, :)), max(xiAll(2, :)));

%% 3. FOM CHECK AND FORCE CAPACITY ________________________________________
out('\n=== 3. FOM check and force capacity ===\n');
w0 = wFOM('nominal'); w1 = wFOM('PROM');
out('FOM tip displacement: nominal %.2f mm, PROM optimum (start 1) %.2f mm (x %.2f, %+.0f %%)\n', ...
    w0, w1, w1/w0, 100*(w1/w0 - 1));
C = load([forceFolder 'B_finger_force_capacity.mat']); fn = fieldnames(C); c = C.(fn{1});
for k = 1:numel(c.names)
    out('%-8s tip force at w_tip = %.2f mm: %.3f N (x %.2f) | blocked force: %.3f N (x %.2f)\n', ...
        c.names{k}, c.wTargets(1), c.force(k, 1), c.force(k, 1)/c.force(1, 1), ...
        c.force(k, 2), c.force(k, 2)/c.force(1, 2));
end

%% 4. GRADIENT CHECK ______________________________________________________
Gc = load([forceFolder 'B_finger_force_gradCheck.mat']); fn = fieldnames(Gc); gc = Gc.(fn{1});
out('\n=== 4. Gradient of w_tip [mm] (PROM vs central finite differences) ===\n');
where = {'nominal shape', 'PROM optimum'};
for k = 1:2
    out('At the %s, xi = [%+.3f %+.3f]: w_tip PROM %.2f mm, FOM %.2f mm (%+.0f %%)\n', where{k}, ...
        gc.xi(:, k), -gc.J(k), -gc.JFOM(k), 100*(gc.J(k)/gc.JFOM(k) - 1));
    out('   dw/dxi: PROM [%+.2f %+.2f] | ROM FD [%+.2f %+.2f] | FOM FD [%+.2f %+.2f]\n', ...
        -gc.dJ(:, k), -gc.dJROM(:, k), -gc.dJFOM(:, k));
    out('   dw/dxi scaled by the parameter range (2 xiMax): PROM [%+.2f %+.2f] mm\n', -2*xiM*gc.dJ(:, k));
end

%% 5. COMPARISON WITH ROM FD AND NELDER-MEAD ______________________________
out('\n=== 5. Comparison of the optimisers (from the nominal shape) ===\n');
S = load([forceFolder 'B_finger_force_FD.mat'], 'outFD'); oFD = S.outFD;
S = load([forceFolder 'B_finger_force_NM.mat'], 'outNM'); oNM = S.outNM;
out('PROM:   %3d PROM builds, %5.1f min, xi* = [%+.3f %+.3f], FOM w_tip %.2f mm\n', ...
    nPROM(1), tPROM(1), fom.xi(:, strcmp(fom.names, 'PROM')), wFOM('PROM'));
out('ROM FD: %3d ROM builds, %5.1f min, xi* = [%+.3f %+.3f], FOM w_tip %.2f mm\n', ...
    oFD.nModel*(2*m + 1), oFD.time/60, fom.xi(:, strcmp(fom.names, 'FD')), wFOM('FD'));
out('ROM NM: %3d ROM builds, %5.1f min, xi* = [%+.3f %+.3f], FOM w_tip %.2f mm\n', ...
    oNM.nBuild, oNM.time/60, fom.xi(:, strcmp(fom.names, 'NM')), wFOM('NM'));
out('Time ratio vs PROM: FD x %.1f, NM x %.1f\n', oFD.time/60/tPROM(1), oNM.time/60/tPROM(1));

%% 6. FOM GRID ____________________________________________________________
load([gridFolder 'B_finger_grid_FOM.mat'], 'G');
g = G.xiGrid;
[~, kBest] = max(G.w(:)); [i1, i2] = ind2sub(size(G.w), kBest);
[X1, X2] = ndgrid(linspace(g(1), g(end), 81));
Wq = interpn(g, g, G.w, X1, X2, 'spline');
[~, kOpt] = max(Wq(:));
out('\n=== 6. FOM grid (%d x %d, %.0f min) ===\n', numel(g), numel(g), sum(G.time(:), 'omitnan')/60);
out('Best grid point: xi = [%+.3f %+.3f], w_tip %.2f mm | interpolated optimum: xi = [%+.3f %+.3f], w_tip %.2f mm\n', ...
    g(i1), g(i2), G.w(kBest), X1(kOpt), X2(kOpt), Wq(kOpt));
out('Along xi_base = %.2f: w_tip from %.2f to %.2f mm over xi_mid in [%.2f, %.2f]\n', g(end), ...
    min(G.w(end, :)), max(G.w(end, :)), g(1), g(end));

fclose(fid);
fprintf('\nWritten to %s\n', outFile);
