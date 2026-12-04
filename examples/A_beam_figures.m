% ------------------------------------------------------------------------
% A_beam_figures.m
%
% Description: Figures and tables of the clamped soft beam benchmark (part
% A), from the saved results of
%   A_beam_FOM_PROM_real.m:  sim-to-real (measured vs COMSOL, FOM, ROM,
%                            PROM) and Young's modulus cross-check
%   A_beam_model_variants.m: reduced basis, mesh, number of shape
%                            parameters, basis enrichment
%   A_beam_robustness.m:     integration rule and Poisson's ratio
% Sections whose results are missing are skipped.
%
% Last modified: 03/12/2026, Mathieu Dubied, ETH Zurich
% ------------------------------------------------------------------------
clear;
close all;
clc
if(~isdeployed)
  cd(fileparts(matlab.desktop.editor.getActiveFilename));
end
set(groot,'defaultAxesTickLabelInterpreter','latex');
set(groot,'defaulttextinterpreter','latex');
set(groot,'defaultLegendInterpreter','latex');

dataFolder = 'Results/Data/A_beam/';
figFolder = 'Results/Figures/A_beam/';
load([dataFolder 'SimToReal/A_beam_FOM_PROM_real.mat'], 'meas', 'res', 'models', ...
    'dampingStates', 'P');
load([dataFolder 'SimToReal/A_beam_E_fit.mat'], 'E_FOM');
id = find(strcmp(dampingStates, 'static'));
nCases = numel(P.cases);
nModels = numel(models);
nDamp = numel(dampingStates);
styles = {'--', '-', '-.', ':'};   % FOM, ROM, PROM m = 2, PROM m = 4
labels = strrep(strrep(models, 'PROM_m2', 'PROM ($m=2$)'), 'PROM_m4', 'PROM ($m=4$)');
co = get(groot, 'defaultAxesColorOrder');
err = @(x, ref) 100*(x./ref - 1);
nrmse = @(w, wRef) 100*sqrt(mean((w - wRef).^2))/max(abs(wRef));

%% 1. FIGURE: MESH AND SYMMETRIC VIBRATION MODES __________________________
nVMplot = 4;
[meshes, nodes, elements, sets] = beam_mesh(P);
A = Assembly(meshes.K);
[A.DATA.K, ~] = A.tangent_stiffness_and_force(zeros(meshes.K.nDOFs, 1));
A.DATA.M = Assembly(meshes.M).mass_matrix();
[VM, f0] = beam_symmetric_modes(A, nodes, P, nVMplot);
corners = elements(:, 1:8);     % plot the corner nodes only
viewAngle = [-35 20];

f0fig = figure('Units','centimeters','Position',[2 2 18 4.5]);
tiledlayout(1, nVMplot + 1, 'TileSpacing', 'none', 'Padding', 'compact');
nexttile; hold on
PlotMesh(nodes*1e3, corners, 0);
L = P.geom.L*1e3; W = P.geom.W*1e3; H = P.geom.H*1e3;
c = 8;                                                                      % clamp plate
fill3([0 0 0 0], [-c W+c W+c -c], [-c -c H+c H+c], [0.6 0.6 0.6], 'EdgeColor', 'none');
e = sets.tipTopEdge;
plot3(nodes(e,1)*1e3, nodes(e,2)*1e3, nodes(e,3)*1e3, 'r-', 'LineWidth', 2.5);  % hanging weight
plot3(P.track.node(1)*1e3, P.track.node(2)*1e3, P.track.node(3)*1e3, 'ko', ...
    'MarkerFaceColor', 'k', 'MarkerSize', 4);                               % tracked point
axis equal off; view(viewAngle)
title(sprintf('%d elements', size(elements, 1)))
for k = 1:nVMplot
    nexttile; hold on
    PlotFieldonDeformedMesh(nodes*1e3, corners, reshape(VM(:, k), 3, []).', 'factor', 12);
    axis equal off; view(viewAngle); colorbar off
    title(sprintf('VM %d: %.1f Hz', k, f0(k)))
end
exportgraphics(f0fig, [figFolder 'A_beam_mesh_modes.pdf'], 'ContentType', 'vector');

%% 2. FIGURE: TIP RESPONSES (paper: C at the static equilibrium) __________
f1 = figure('Units','centimeters','Position',[2 2 16 6.5]);
tiledlayout(1, nCases, 'TileSpacing', 'compact', 'Padding', 'compact');
for ic = 1:nCases
    nexttile; hold on; box on; grid on
    plot(meas{ic}.t, meas{ic}.w*1e3, 'k-', 'LineWidth', 1.0)
    for im = 1:nModels
        r = res.(models{im}){id, ic};
        plot(r.t, r.w*1e3, styles{im}, 'LineWidth', 1.0)
    end
    xlim([0 P.tEnd]);
    title(sprintf('Case %s: %s', P.cases(ic).name, P.cases(ic).label))
    xlabel('$t$ [s]')
    if ic == 1, ylabel('tip $\Delta z$ [mm]'), end
end
lgd = legend([{'Measured'}, labels], 'Orientation', 'horizontal');
lgd.Layout.Tile = 'north';
exportgraphics(f1, [figFolder 'A_beam_FOM_PROM_real.pdf'], 'ContentType', 'vector');

%% 3. FIGURE: TIP RESPONSES, BOTH DAMPING STATES __________________________
f2 = figure('Units','centimeters','Position',[2 2 16 11]);
tiledlayout(nDamp, nCases, 'TileSpacing', 'compact', 'Padding', 'compact');
for idp = 1:nDamp
    for ic = 1:nCases
        nexttile; hold on; box on; grid on
        plot(meas{ic}.t, meas{ic}.w*1e3, 'k-', 'LineWidth', 1.0)
        for im = 1:nModels
            r = res.(models{im}){idp, ic};
            plot(r.t, r.w*1e3, styles{im}, 'LineWidth', 1.0)
        end
        xlim([0 P.tEnd]);
        if idp == 1, title(sprintf('Case %s: %s', P.cases(ic).name, P.cases(ic).label)), end
        if idp == nDamp, xlabel('$t$ [s]'), end
        if ic == 1
            ylabel(sprintf('$\\mathbf{C}$ %s: tip $\\Delta z$ [mm]', dampingStates{idp}))
        end
    end
end
lgd = legend([{'Measured'}, labels], 'Orientation', 'horizontal');
lgd.Layout.Tile = 'north';
exportgraphics(f2, [figFolder 'A_beam_FOM_PROM_real_all.pdf'], 'ContentType', 'vector');

%% 4. TABLES: SIM-TO-REAL _________________________________________________
fprintf('E re-identified with the FOM (case 3 static): %.0f Pa vs published %.0f Pa (%+.1f%%)\n', ...
    E_FOM, P.mat.E, err(E_FOM, P.mat.E));
fprintf('\nStatic [mm] (error vs measured): measured | COMSOL | FOM | ROM | PROM\n');
for ic = 1:nCases
    fprintf('Case %s: %7.2f | %7.2f (%+5.1f%%)', P.cases(ic).name, meas{ic}.wStatic*1e3, ...
        P.cases(ic).wCOMSOL*1e3, err(P.cases(ic).wCOMSOL, meas{ic}.wStatic));
    for im = 1:nModels
        r = res.(models{im}){id, ic};
        fprintf(' | %7.2f (%+5.1f%%)', r.wStatic*1e3, err(r.wStatic, meas{ic}.wStatic));
    end
    fprintf('\n');
end
for idp = 1:nDamp
    fprintf(['\nC %s: f [Hz], zeta, NRMSE of w(t) vs FOM [%%], ' ...
        'solve / build time [s]\n'], dampingStates{idp});
    for ic = 1:nCases
        rF = res.FOM{idp, ic};
        fprintf('Case %s: measured %5.2f, %.4f', P.cases(ic).name, meas{ic}.f, meas{ic}.zeta);
        for im = 1:nModels
            r = res.(models{im}){idp, ic};
            fprintf(' | %s %5.2f, %.4f, %4.1f%%, %.1f / %.1f', models{im}, r.f, r.zeta, ...
                nrmse(r.w, rF.w), r.timeSolve, r.timeBuild);
        end
        fprintf('\n');
    end
end

%% 5. MODEL VARIANTS: REDUCED BASIS _______________________________________
mvFolder = [dataFolder 'ModelVariants/'];
if isfile([mvFolder 'settings.mat'])
    load([mvFolder 'settings.mat'], 'nVMs', 'useMDs', 'meshList', 'casesMesh', ...
        'tSimMesh', 'mList', 'enrichNames');
    mvModels = getfield(load([mvFolder 'settings.mat'], 'models'), 'models');   % FOM, ROM, PROM (m = 2)
    run_of = @(file) getfield(load(file, 'run'), 'run');

    fprintf('\nBasis (vs FOM, 20x4x5): model nVM MD | n | static err [%%] cases 1-3 | f err [%%] | NRMSE [%%] | build / solve [s]\n');
    basis = struct();
    for im = 2:3
        for iv = 1:numel(nVMs)
            for imd = 1:numel(useMDs)
                file = sprintf('%sbasis_%s_VM%d_MD%d.mat', mvFolder, mvModels{im}, nVMs(iv), useMDs(imd));
                if ~isfile(file), continue, end
                out = run_of(file);
                basis.(mvModels{im})(iv, imd) = out;
                fprintf('%4s %d %d | %2d | %+5.1f %+5.1f %+5.1f | %+5.1f %+5.1f %+5.1f | %5.1f %5.1f %5.1f | %5.1f / %.2f\n', ...
                    mvModels{im}, nVMs(iv), useMDs(imd), out.nDOFs, out.errStatic, out.errF, ...
                    out.nrmse, mean(out.timeBuild), mean(out.timeSolve));
            end
        end
    end
    if isfield(basis, 'ROM')
        f3 = figure('Units','centimeters','Position',[2 2 18 6]);
        tl = tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
        qty = {'errStatic', 'nrmse', 'timeBuild'};
        lab = {'static error vs FOM [\%]', 'NRMSE of $w(t)$ vs FOM [\%]', 'model building time [s]'};
        mk = {'o-', 's--'};            % with / without MDs
        mdLabel = {'with', 'without'};
        for iq = 1:3
            nexttile; hold on; box on; grid on
            for im = 2:3
                for imd = 1:numel(useMDs)
                    b = basis.(mvModels{im})(:, imd);
                    b = b(arrayfun(@(r) ~isempty(r.nDOFs), b));
                    n = [b.nDOFs];
                    if iq < 3
                        y = arrayfun(@(r) max(abs(r.(qty{iq}))), b);   % worst case
                    else
                        y = arrayfun(@(r) mean(r.timeBuild), b);
                    end
                    plot(n, y, mk{imd}, 'Color', co(im, :), 'LineWidth', 1.0, ...
                        'DisplayName', sprintf('%s, %s MD', mvModels{im}, mdLabel{imd}));
                end
            end
            if iq < 3, set(gca, 'YScale', 'log'), end
            xlabel('reduced DOFs'); ylabel(lab{iq})
        end
        lgd = legend('Orientation', 'horizontal'); lgd.Layout.Tile = 'north';
        exportgraphics(f3, [figFolder 'A_beam_model_variants_basis.pdf'], 'ContentType', 'vector');
    end

    %% 6. MODEL VARIANTS: MESH ____________________________________________
    fprintf('\nMesh (t = %.1f s): mesh | elements | FOM DOFs | case | static [mm] FOM ROM PROM | NRMSE vs FOM [%%] ROM PROM | build / solve [s] FOM ROM PROM\n', tSimMesh);
    meshRes = struct('nEl', [], 'time', [], 'nrmse', []);
    for k = 1:size(meshList, 1)
        for ic = casesMesh
            files = cellfun(@(m) sprintf('%smesh_%dx%dx%d_case%d_%s_t%.1f.mat', mvFolder, ...
                meshList(k,:), ic, m, tSimMesh), mvModels, 'UniformOutput', false);
            if ~all(cellfun(@isfile, files)), continue, end
            R = cellfun(run_of, files, 'UniformOutput', false);
            [F, Ro, Pr] = R{:};
            fprintf('%2dx%dx%2d | %4d | %5d | %d | %7.2f %7.2f %7.2f | %5.1f %5.1f | %.1f/%.1f %.1f/%.2f %.1f/%.2f\n', ...
                meshList(k,:), F.nElements, F.nDOFsFOM, ic, [F.wStatic, Ro.wStatic, Pr.wStatic]*1e3, ...
                nrmse(Ro.w, F.w), nrmse(Pr.w, F.w), F.timeBuild, F.timeSolve, ...
                Ro.timeBuild, Ro.timeSolve, Pr.timeBuild, Pr.timeSolve);
            meshRes.nEl(end+1, :) = [F.nElements, ic];
            meshRes.time(end+1, :) = [F.timeSolve, Ro.timeSolve, Pr.timeSolve, ...
                F.timeBuild, Ro.timeBuild, Pr.timeBuild];
            meshRes.nrmse(end+1, :) = [nrmse(Ro.w, F.w), nrmse(Pr.w, F.w)];
        end
    end
    if ~isempty(meshRes.nEl)
        f4 = figure('Units','centimeters','Position',[2 2 16 6]);
        tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
        for ip = 1:2                    % 1: simulation, 2: model building
            nexttile; hold on; box on; grid on
            for im = 1:3
                for ic = casesMesh
                    sel = meshRes.nEl(:, 2) == ic;
                    plot(meshRes.nEl(sel, 1), meshRes.time(sel, 3*(ip-1) + im), styles{im}, ...
                        'Marker', 'o', 'Color', co(im, :), 'LineWidth', 1.0, ...
                        'DisplayName', sprintf('%s, case %d', mvModels{im}, ic));
                end
            end
            set(gca, 'XScale', 'log', 'YScale', 'log');
            xlabel('elements')
            if ip == 1, ylabel(sprintf('simulation time for %.1f s [s]', tSimMesh));
            else, ylabel('model building time [s]'); end
        end
        lgd = legend('Orientation', 'horizontal', 'NumColumns', 3); lgd.Layout.Tile = 'north';
        exportgraphics(f4, [figFolder 'A_beam_model_variants_mesh.pdf'], 'ContentType', 'vector');
    end

    %% 7. MODEL VARIANTS: NUMBER OF SHAPE PARAMETERS ______________________
    fprintf('\nShape parameters (20x4x5, nVM = 4 + MD, t = %.1f s): m | n | build [s] | static err [%%] cases 1-3 | NRMSE vs FOM [%%] | solve [s] | solve with sensitivities [s]\n', P.tEnd);
    for k = 1:numel(mList)
        file = sprintf('%sshape_m%d.mat', mvFolder, mList(k));
        if ~isfile(file), continue, end
        out = run_of(file);
        sens = '-';
        if isfield(out, 'timeSolveSens'), sens = sprintf('%.1f', mean(out.timeSolveSens)); end
        fprintf('%d | %2d | %5.1f | %+5.1f %+5.1f %+5.1f | %5.1f %5.1f %5.1f | %.2f | %s\n', ...
            out.m, out.nDOFs, mean(out.timeBuild), out.errStatic, out.nrmse, mean(out.timeSolve), sens);
    end

    %% 8. MODEL VARIANTS: BASIS ENRICHMENT ________________________________
    fprintf('\nEnrichment (ROM nVM = 4 + MD, vs FOM): variant | n | static err [%%] | f err [%%] | NRMSE [%%] (cases 1-3)\n');
    for ie = 1:numel(enrichNames)
        file = sprintf('%senrich_%s.mat', mvFolder, enrichNames{ie});
        if ~isfile(file), continue, end
        out = run_of(file);
        fprintf('%-6s | %2d | %+5.2f %+5.2f %+5.2f | %+5.2f %+5.2f %+5.2f | %5.1f %5.1f %5.1f\n', ...
            enrichNames{ie}, out.nDOFs, out.errStatic, out.errF, out.nrmse);
    end
end

%% 9. ROBUSTNESS: INTEGRATION RULE AND POISSON'S RATIO ____________________
if isfile([dataFolder 'Robustness/A_beam_robustness.mat'])
    R = load([dataFolder 'Robustness/A_beam_robustness.mat'], 'cfg', 'res');
    fprintf('\nRobustness (FOM, 20x4x5): Gauss points | nu | case 1 static [mm] | case 3 static [mm] | f1 [Hz] (difference vs nominal [%%])\n');
    for k = 1:size(R.cfg, 1)
        fprintf('%d^3 | %.3f | %7.3f (%+4.1f) | %7.3f (%+4.1f) | %.3f (%+4.1f)\n', R.cfg(k, :), ...
            [R.res(k, :); err(R.res(k, :), R.res(1, :))]);
    end
end
