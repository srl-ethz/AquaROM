% ------------------------------------------------------------------------
% B_beam_figures.m
%
% Description: Figures and tables of the beam shape optimisation, from the
% results saved by the computation scripts (run them first):
%   1. shape sensitivities vs finite differences (B_beam_finite_difference.m)
%   2. lightest beam that is stiff enough, linear regime
%      (B_beam_light_beam_linear.m)
%   3. trajectory sensitivities vs finite differences (B_beam_finite_difference.m)
%   4. shape identification from the tip motion
%      (B_beam_shape_identification_dynamic.m)
%   5. lightest beam in the nonlinear regime, four methods
%      (B_beam_light_beam_nonlinear.m)
%   6. paper figure: lightest beam in both regimes, design map with the
%      PROM paths from all initial shapes and the final designs of all
%      methods, and design area versus model builds
%   7. paper figure: lightest beam, linear regime, design map with the PROM
%      paths from the three initial designs, and area over the iterations
% Sections 2, 5 and 6 use the results with nVM vibration modes in the
% reduced bases (file suffix _VM<nVM>). Each section is skipped if its
% results are missing.
%
% Last modified: 04/12/2026, Mathieu Dubied, ETH Zurich
% ------------------------------------------------------------------------
clear;
close all;
clc
if ~isdeployed && usejava('desktop')
  cd(fileparts(matlab.desktop.editor.getActiveFilename));
end
set(groot,'defaultAxesTickLabelInterpreter','latex');
set(groot,'defaulttextinterpreter','latex');
set(groot,'defaultLegendInterpreter','latex');

figFolder  = 'Results/Figures/B_beam/';
dataFolder = 'Results/Data/B_beam/';
nVM = 2;                        % vibration modes of the reduced bases (2 or 4)
tag = sprintf('_VM%d', nVM);
if ~exist(figFolder, 'dir'), mkdir(figFolder); end

%% 1. STATIC SENSITIVITIES VS FINITE DIFFERENCES __________________________
file = [dataFolder 'FiniteDifference/B_beam_FD_static' tag '.mat'];
if isfile(file)
    load(file, 'static', 'epsFD');
    xiShort = {'H', 'W', 'Ht', 'Wt'};
    fprintf('Static sensitivity dw/dxi [mm] (tracked point), PROM vs FOM central differences (eps = %.2f)\n', epsFD);
    fprintf('Problem (load) | parameter | PROM | FOM | difference [%%]\n');
    for ip = 1:numel(static)
        for j = 1:numel(static(ip).active)
            fprintf('%s (%s) | xi_%-2s | %8.3f | %8.3f | %+5.1f\n', static(ip).name, static(ip).label, ...
                xiShort{static(ip).active(j)}, static(ip).dwPROM(j)*1e3, static(ip).dwFOM(j)*1e3, ...
                100*(static(ip).dwPROM(j)/static(ip).dwFOM(j) - 1));
        end
    end
    f1 = figure('Units','centimeters','Position',[2 2 16 6]);
    tiledlayout(1, numel(static), 'TileSpacing', 'compact', 'Padding', 'compact');
    for ip = 1:numel(static)
        nexttile; hold on; box on; grid on
        v = [static(ip).dwFOM; static(ip).dwPROM].'*1e3;
        bar(v);
        ylim([min(0, min(v(:))), max(0, max(v(:)))]*1.15);
        set(gca, 'XTick', 1:numel(static(ip).active), ...
            'XTickLabel', strcat('$\xi_{', xiShort(static(ip).active), '}$'))
        ylabel('$\partial w / \partial \xi$ [mm]')
        title(sprintf('%s: %s, $m = %d$', static(ip).name, static(ip).label, numel(static(ip).active)))
    end
    lgd = legend({'FOM, central differences', 'PROM, sensitivity'}, 'Orientation', 'horizontal');
    lgd.Layout.Tile = 'south';
    exportgraphics(f1, [figFolder 'B_beam_FD_static' tag '.pdf'], 'ContentType', 'vector');
end

%% 2. LIGHTEST BEAM THAT IS STIFF ENOUGH, LINEAR REGIME ___________________
file = [dataFolder 'LightBeamLinear/B_beam_light_beam_linear' tag '.mat'];
if isfile(file)
    load(file, 'runs', 'xi0s', 'xiEB', 'xiT', 'deltaFOM_T', 'gridFOM', 'delta0', 'delta0PROM', ...
        'deflectionFactor', 'payload', 'opt', 'P');
    area = @(xi) (1 + xi(1))*(1 + xi(2));
    keep = ~cellfun(@isempty, runs);        % starts that were run
    runs = runs(keep); xi0s = xi0s(:, keep);
    nRuns = numel(runs);

    % table
    fprintf('\nLightest beam, linear regime (10 g payload, deflection <= %.1f x nominal of each model): xi_H, xi_W | area | delta/delta0 (FOM)\n', deflectionFactor);
    fprintf('Nominal deflection: FOM %.3f mm, PROM %s mm\n', delta0*1e3, num2str(delta0PROM*1e3, '%.3f'));
    fprintf('Euler-Bernoulli            | %+.3f %+.3f | %.3f | -\n', xiEB, area(xiEB));
    fprintf('Timoshenko                 | %+.3f %+.3f | %.3f | %.3f\n', xiT, area(xiT), deltaFOM_T/delta0);
    if ~isempty(gridFOM)
        fprintf('FOM grid, best point       | %+.3f %+.3f | %.3f | %.3f | %d FOM solves, %.0f s\n', gridFOM.xiStar, ...
            gridFOM.areaStar, gridFOM.delta(gridFOM.grid1 == gridFOM.xiStar(1), gridFOM.grid2 == gridFOM.xiStar(2))/delta0, ...
            gridFOM.nBuild, gridFOM.time);
        fprintf('FOM grid, interpolated     | %+.3f %+.3f | %.3f | -\n', gridFOM.xiInterp, gridFOM.areaInterp);
    end
    for r = 1:nRuns
        fprintf('PROM, start [%+.2f %+.2f] | %+.3f %+.3f | %.3f | %.3f | %d iterations, %d PROM builds, %.0f s\n', ...
            xi0s(:, r), runs{r}.xiStar, area(runs{r}.xiStar), runs{r}.deltaFOM/delta0, ...
            runs{r}.nIt, runs{r}.nModel, runs{r}.time);
    end

    % figure: paths on the design map, cost and parameters over iterations
    xiMax = opt.xiMax;
    [XH, XW] = meshgrid(linspace(-xiMax, xiMax, 61));
    ratio = @(xi, k) beam_ratio(P, xi, payload, k);
    RT  = arrayfun(@(a, b) ratio([a; b], 2), XH, XW);
    REB = arrayfun(@(a, b) ratio([a; b], 1), XH, XW);
    co = get(groot, 'defaultAxesColorOrder');
    runNames = arrayfun(@(r) sprintf('start (%+.2f, %+.2f)', xi0s(:, r)), 1:nRuns, ...
        'UniformOutput', false);

    f2 = figure('Units','centimeters','Position',[2 2 18 9]);
    tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    nexttile; hold on; box on
    contourf(XH, XW, (1 + XH).*(1 + XW), 24, 'LineColor', 'none', 'HandleVisibility', 'off');
    colormap(flipud(gray)*0.5 + 0.5);
    cb = colorbar; cb.Label.String = 'area $WH/(W_0H_0)$'; cb.Label.Interpreter = 'latex';
    contour(XH, XW, RT, deflectionFactor*[1 1], 'k-', 'LineWidth', 1.0, 'DisplayName', ...
        sprintf('Timoshenko $\\delta = %.1f\\,\\delta_0$', deflectionFactor));
    contour(XH, XW, REB, deflectionFactor*[1 1], 'k--', 'LineWidth', 1.0, 'DisplayName', ...
        sprintf('E.-B. $\\delta = %.1f\\,\\delta_0$', deflectionFactor));
    if ~isempty(gridFOM)
        DF = interpn(gridFOM.grid1, gridFOM.grid2, gridFOM.delta, XH.', XW.', 'spline').';
        contour(XH, XW, DF, gridFOM.deltaMax*[1 1], 'k:', 'LineWidth', 1.5, 'DisplayName', ...
            sprintf('FOM $\\delta = %.1f\\,\\delta_0$ (grid, interpolated)', deflectionFactor));
    end
    for r = 1:nRuns
        plot(runs{r}.xi(1, :), runs{r}.xi(2, :), '-', 'Color', co(r+1, :), 'LineWidth', 1.0, ...
            'DisplayName', runNames{r});
        plot(runs{r}.xi(1, runs{r}.rebuildIdx + 1), runs{r}.xi(2, runs{r}.rebuildIdx + 1), 'o', ...
            'Color', co(r+1, :), 'MarkerFaceColor', co(r+1, :), 'MarkerSize', 3, 'HandleVisibility', 'off');
    end
    plot(xiT(1), xiT(2), 'kp', 'MarkerFaceColor', 'k', 'MarkerSize', 8, 'DisplayName', 'Timoshenko optimum');
    if ~isempty(gridFOM)
        plot(gridFOM.xiInterp(1), gridFOM.xiInterp(2), 'kd', 'MarkerFaceColor', 'w', 'MarkerSize', 6, ...
            'DisplayName', 'FOM optimum (grid, interpolated)');
    end
    xlabel('$\xi_H$'); ylabel('$\xi_W$'); axis equal
    xlim([-xiMax xiMax] + [-0.02 0.02]); ylim([-xiMax xiMax] + [-0.02 0.02]);
    legend('Location', 'southoutside', 'FontSize', 7)

    nexttile; hold on; box on; grid on
    for r = 1:nRuns
        plot(0:numel(runs{r}.area) - 1, runs{r}.area, '-', 'Color', co(r+1, :), 'LineWidth', 1.0, ...
            'DisplayName', runNames{r});
    end
    yline(area(xiT), 'k:', 'DisplayName', 'Timoshenko optimum');
    xlabel('iteration'); ylabel('area $WH/(W_0H_0)$')
    legend('Location', 'southoutside', 'FontSize', 7)

    nexttile; hold on; box on; grid on
    for r = 1:nRuns
        it = 0:size(runs{r}.xi, 2) - 1;
        plot(it, runs{r}.xi(1, :), '-', 'Color', co(r+1, :), 'LineWidth', 1.0, ...
            'DisplayName', [runNames{r} ', $\xi_H$']);
        plot(it, runs{r}.xi(2, :), '--', 'Color', co(r+1, :), 'LineWidth', 1.0, ...
            'DisplayName', [runNames{r} ', $\xi_W$']);
    end
    yline(xiT(1), 'k-', 'HandleVisibility', 'off'); yline(xiT(2), 'k--', 'HandleVisibility', 'off');
    xlabel('iteration'); ylabel('$\xi$')
    legend('Location', 'southoutside', 'FontSize', 7)
    exportgraphics(f2, [figFolder 'B_beam_light_beam_linear' tag '.pdf'], 'ContentType', 'vector');
end

%% 3. TRAJECTORY SENSITIVITY VS FINITE DIFFERENCES ________________________
file = [dataFolder 'FiniteDifference/B_beam_FD_traj.mat'];
if isfile(file)
    load(file, 'traj', 'tWin');
    P = beam_parameters();
    xiShort = {'H', 'W', 'Ht', 'Wt'};
    m = numel(traj.active);
    f3 = figure('Units','centimeters','Position',[2 2 16 5*m + 2]);
    tiledlayout(m, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
    for j = 1:m
        nexttile; hold on; box on; grid on
        plot(traj.t, traj.dwFOM(j, :)*1e3, '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 2.0)
        plot(traj.t, traj.dwPROMFD(j, :)*1e3, '--', 'LineWidth', 1.0)
        plot(traj.t, traj.dwPROM(j, :)*1e3, '-', 'LineWidth', 1.0)
        title(sprintf('Case %d: %s', traj.ic, P.cases(traj.ic).label))
        xlabel('$t$ [s]');
        ylabel(['$\partial w / \partial \xi_{' xiShort{traj.active(j)} '}$ [mm]'])
        xlim([0 tWin])
    end
    lgd = legend({'FOM, central differences', 'PROM rebuilt, central differences', 'PROM, sensitivity'}, ...
        'Orientation', 'horizontal');
    lgd.Layout.Tile = 'south';
    exportgraphics(f3, [figFolder 'B_beam_FD_traj.pdf'], 'ContentType', 'vector');
end

%% 4. SHAPE IDENTIFICATION FROM THE TIP MOTION ___________________________
files = dir([dataFolder 'ShapeIdentification/B_beam_shape_identification_case*.mat']);
if ~isempty(files)
    P = beam_parameters();
    co = get(groot, 'defaultAxesColorOrder');
    nC = numel(files);
    fprintf('\nShape identification (hidden shape xi*): case | method | xi found | error | iterations, builds, time\n');
    f4 = figure('Units','centimeters','Position',[2 2 22 6*nC + 2]);
    tiledlayout(nC, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
    cP = co(1, :); cF = co(2, :);           % PROM, FD (as in section 5)
    for k = 1:nC
        fileP = fullfile(files(k).folder, files(k).name);
        D = load(fileP);
        id = D.id; it = 0:numel(id.J) - 1;
        fileFD = strrep(fileP, 'identification_case', 'identification_FD_case');
        fileScan = strrep(fileP, 'identification_case', 'identification_scan_case');
        idFD = []; scan = [];
        if isfile(fileFD), S = load(fileFD, 'idFD'); idFD = S.idFD; end
        if isfile(fileScan), S = load(fileScan, 'scan'); scan = S.scan; end
        prt = @(name, r) fprintf('Case %d | %-4s | %s (hidden %s) | %s | %d, %d, %.0f s\n', D.ic, name, ...
            mat2str(r.xiStar.', 3), mat2str(D.xiStar.', 3), mat2str((r.xiStar - D.xiStar).', 2), ...
            r.nIt, r.nBuild, r.time);
        prt('PROM', id);
        if ~isempty(idFD), prt('FD', idFD); end
        if ~isempty(scan)
            [~, kMin] = min(scan.J);
            fprintf('Case %d | scan | minimum at %+.3f (hidden %+.3f) | %d builds, %.0f s\n', D.ic, ...
                scan.xi(kMin), D.xiStar, numel(scan.xi), scan.time);
        end

        % misfit over the iterations
        nexttile; hold on; box on; grid on
        semilogy(it, id.J, '-', 'Color', cP, 'LineWidth', 1.0);
        if ~isempty(idFD), semilogy(0:numel(idFD.J) - 1, idFD.J, '--', 'Color', cF, 'LineWidth', 1.0); end
        set(gca, 'YScale', 'log');
        for r = id.rebuildIdx, xline(r, ':', 'Color', [0.6 0.6 0.6], 'HandleVisibility', 'off'); end
        xlabel('iteration'); ylabel('trajectory misfit')
        title(sprintf('Case %d: %s', D.ic, P.cases(D.ic).label))

        % shape parameters over the iterations
        nexttile; hold on; box on; grid on
        xiNames = {'H', 'W'};
        for j = 1:numel(D.active)
            plot(it, id.xi(j, :), '-', 'Color', cP, 'LineWidth', 1.0);
            if ~isempty(idFD)
                plot(0:size(idFD.xi, 2) - 1, idFD.xi(j, :), '--', 'Color', cF, 'LineWidth', 1.0);
            end
            yline(D.xiStar(j), 'k:', ['hidden $\xi_' xiNames{D.active(j)} '$'], 'Interpreter', 'latex');
        end
        yl = [min([id.xi(:); D.xiStar(:)]), max([id.xi(:); D.xiStar(:)])];
        ylim(yl + [-0.1 0.1]*diff(yl))
        xlabel('iteration'); ylabel('$\xi$')

        % trajectories
        nexttile; hold on; box on; grid on
        plot(D.t, D.wTarget*1e3, 'k-', 'LineWidth', 1.0);
        plot(D.t, id.wStart*1e3, ':', 'Color', cP, 'LineWidth', 1.0);
        plot(D.t, id.wEnd*1e3, '-.', 'Color', cP, 'LineWidth', 1.0);
        xlabel('$t$ [s]'); ylabel('tip $\Delta z$ [mm]')

        % misfit landscape (ROM scan, m = 1)
        nexttile; hold on; box on; grid on
        if ~isempty(scan)
            semilogy(scan.xi, scan.J, 'o-', 'Color', [0.5 0.5 0.5], 'MarkerSize', 4, 'LineWidth', 1.0);
            set(gca, 'YScale', 'log');
            xline(D.xiStar, 'k:');
            xline(id.xiStar, '-', 'Color', cP);
            if ~isempty(idFD), xline(idFD.xiStar, '--', 'Color', cF); end
            xlabel(['$\xi_' xiNames{D.active} '$']); ylabel('ROM trajectory misfit')
        end

        if k == nC
            h4 = [plot(NaN, NaN, 'k-'), plot(NaN, NaN, '-', 'Color', cP), plot(NaN, NaN, '--', 'Color', cF), ...
                plot(NaN, NaN, ':', 'Color', cP), plot(NaN, NaN, '-.', 'Color', cP), ...
                plot(NaN, NaN, 'o-', 'Color', [0.5 0.5 0.5]), plot(NaN, NaN, 'k:')];
            lgd = legend(h4, {'target (FOM, hidden shape)', 'PROM, gradient', 'ROM, finite differences', ...
                'PROM, start', 'PROM, identified', 'ROM scan', 'hidden shape'}, ...
                'Orientation', 'horizontal', 'NumColumns', 4, 'FontSize', 7);
            lgd.Layout.Tile = 'south';
        end
    end
    exportgraphics(f4, [figFolder 'B_beam_shape_identification.pdf'], 'ContentType', 'vector');
end

%% 5. LIGHTEST BEAM, NONLINEAR REGIME, FOUR METHODS + FOM GRID ____________
dataFolder3 = [dataFolder 'LightBeamNonlinear/'];
if isfile([dataFolder3 'B_beam_light_beam_nonlinear_nominal' tag '.mat'])
    load([dataFolder3 'B_beam_light_beam_nonlinear_nominal' tag '.mat'], 'delta0', 'deflectionFactor');
    methods = {'PROM', 'FD', 'NM', 'grid', 'FOMgrid'};
    methodNames = {'PROM, gradient', 'ROM, finite differences', 'ROM, Nelder-Mead', 'ROM, grid', ...
        'FOM, grid (reference)'};
    nOpt = 4;                               % methods compared on model builds
    co = get(groot, 'defaultAxesColorOrder');
    mColor = [co([1 2 5 4], :); 0 0 0];
    R = cell(4, numel(methods));            % R{m, method}
    for m = [2 4]
        for im = 1:numel(methods)
            file = sprintf('%sB_beam_light_beam_nonlinear_m%d_%s%s.mat', dataFolder3, m, methods{im}, ...
                repmat(tag, 1, ~strcmp(methods{im}, 'FOMgrid')));
            if isfile(file), S = load(file, 'res'); R{m, im} = S.res; end
        end
    end

    % table
    fprintf('\nLightest beam, nonlinear regime, 102 g (deflection <= %.1f x nominal of each model; FOM nominal %.2f mm)\n', ...
        deflectionFactor, delta0*1e3);
    fprintf('m | method                  | limit [mm] | iterations | rebuilds | builds | time [s] | volume | delta/delta0 FOM | xi*\n');
    for m = [2 4]
        for im = 1:numel(methods)
            r = R{m, im};
            if isempty(r), continue, end
            switch methods{im}
                case {'PROM', 'FD'}, nIt = sprintf('%d', r.nIt); nReb = sprintf('%d', numel(r.rebuildIdx) - 1);
                case 'NM',           nIt = sprintf('%d evals', numel(r.LEval)); nReb = '-';
                otherwise,           nIt = '-'; nReb = '-';
            end
            fprintf('%d | %-23s | %10.2f | %10s | %8s | %6d | %8.0f | %6.3f | %16.3f | %s\n', m, methodNames{im}, ...
                r.deltaMax*1e3, nIt, nReb, r.nBuild, r.time, r.areaStar, r.deltaFOM/delta0, mat2str(r.xiStar.', 3));
            if isfield(r, 'xiInterp')
                fprintf('  | %-23s | grid interpolated: volume %.3f, xi %s\n', '', r.areaInterp, ...
                    mat2str(r.xiInterp.', 3));
            end
        end
    end

    f5 = figure('Units','centimeters','Position',[2 2 18 9]);
    tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

    % (a) design map, m = 2: volume, ROM deflection limit (from the grid), paths
    nexttile; hold on; box on
    G = R{2, 4};
    if ~isempty(G)
        xiMax = max(abs(G.grid1));
        [XH, XW] = ndgrid(linspace(-xiMax, xiMax, 61));
        contourf(XH, XW, (1 + XH).*(1 + XW), 24, 'LineColor', 'none', 'HandleVisibility', 'off');
        colormap(flipud(gray)*0.5 + 0.5);
        cb = colorbar; cb.Label.String = 'volume ratio'; cb.Label.Interpreter = 'latex';
        D = interpn(G.grid1, G.grid2, G.delta, XH, XW, 'spline');
        contour(XH, XW, D, G.deltaMax*[1 1], 'k-', 'LineWidth', 1.0, 'DisplayName', ...
            sprintf('ROM $\\delta = %.1f\\,\\delta_{0,\\mathrm{ROM}}$ (grid, interpolated)', deflectionFactor));
        [G1, G2] = ndgrid(G.grid1, G.grid2);
        plot(G1(:), G2(:), '.', 'Color', mColor(4, :), 'MarkerSize', 6, 'DisplayName', methodNames{4});
        axis equal; xlim(xiMax*[-1 1] + [-0.02 0.02]); ylim(xiMax*[-1 1] + [-0.02 0.02]);
    end
    GF = R{2, 5};
    if ~isempty(GF) && ~isempty(G)
        DF = interpn(GF.grid1, GF.grid2, GF.delta, XH, XW, 'spline');
        contour(XH, XW, DF, GF.deltaMax*[1 1], 'k:', 'LineWidth', 1.5, 'DisplayName', ...
            sprintf('FOM $\\delta = %.1f\\,\\delta_0$ (grid, interpolated)', deflectionFactor));
        plot(GF.xiInterp(1), GF.xiInterp(2), 'kd', 'MarkerFaceColor', 'w', 'MarkerSize', 6, ...
            'DisplayName', 'FOM optimum (grid, interpolated)');
    end
    if ~isempty(R{2, 3})
        plot(R{2, 3}.xiEval(1, :), R{2, 3}.xiEval(2, :), 'x', 'Color', mColor(3, :), ...
            'MarkerSize', 4, 'DisplayName', [methodNames{3} ' (evaluations)']);
    end
    for im = 1:2
        if isempty(R{2, im}), continue, end
        plot(R{2, im}.xi(1, :), R{2, im}.xi(2, :), '-', 'Color', mColor(im, :), 'LineWidth', 1.0, ...
            'DisplayName', methodNames{im});
    end
    for im = 1:nOpt
        if isempty(R{2, im}), continue, end
        plot(R{2, im}.xiStar(1), R{2, im}.xiStar(2), 'o', 'Color', 'k', ...
            'MarkerFaceColor', mColor(im, :), 'MarkerSize', 5, 'HandleVisibility', 'off');
    end
    xlabel('$\xi_H$'); ylabel('$\xi_W$'); title('$m = 2$: design space')
    legend('Location', 'southoutside', 'FontSize', 7)

    % (b, c) best volume so far vs number of model builds
    for m = [2 4]
        nexttile; hold on; box on; grid on
        for im = 1:nOpt
            r = R{m, im};
            if isempty(r), continue, end
            switch methods{im}
                case {'PROM', 'FD'}     % builds so far at each iteration
                    nb = arrayfun(@(k) nnz(r.rebuildIdx <= k), 0:numel(r.area) - 1);
                    if strcmp(methods{im}, 'FD'), nb = nb*(2*m + 1); end
                    stairs(nb, r.area, '-', 'Color', mColor(im, :), 'LineWidth', 1.0);
                case 'NM'               % best feasible evaluation so far
                    vol = arrayfun(@(k) volume_ratio(r.xiEval(:, k), r.active), 1:size(r.xiEval, 2));
                    vol(~isfinite(r.LEval)) = Inf;
                    best = cummin(vol); best(isinf(best)) = NaN;
                    nb = cumsum(~isnan(r.deltaEval));
                    stairs(nb, best, '-', 'Color', mColor(im, :), 'LineWidth', 1.0);
            end
            plot(r.nBuild, r.areaStar, 'o', 'Color', 'k', 'MarkerFaceColor', mColor(im, :), 'MarkerSize', 5);
        end
        if ~isempty(R{m, 5})                    % FOM grid optimum (interpolated), reference
            yline(R{m, 5}.areaInterp, 'k:', 'LineWidth', 1.0);
        end
        set(gca, 'XScale', 'log'); xlim([1 300]);
        xlabel('model builds'); ylabel('volume ratio')
        title(sprintf('$m = %d$', m))
    end
    lgdH = gobjects(1, nOpt);
    for im = 1:nOpt
        lgdH(im) = plot(NaN, NaN, '-o', 'Color', mColor(im, :), 'MarkerEdgeColor', 'k', ...
            'MarkerFaceColor', mColor(im, :), 'MarkerSize', 5, 'DisplayName', methodNames{im});
    end
    lgdH(end+1) = plot(NaN, NaN, 'k:', 'LineWidth', 1.0, 'DisplayName', 'FOM optimum (grid, interpolated)');
    legend(lgdH, 'Location', 'southoutside', 'FontSize', 7)
    exportgraphics(f5, [figFolder 'B_beam_light_beam_nonlinear' tag '.pdf'], 'ContentType', 'vector');
end

%% 6. PAPER FIGURE: LIGHTEST BEAM, BOTH REGIMES ___________________________
% (a) design map: area contours, FOM deflection limits (FOM grids,
% interpolated), PROM paths from all initial shapes, final designs of the
% PROM, ROM finite differences (FD) and Nelder-Mead (NM), FOM grid optima
% and Timoshenko optimum (linear regime), dots: PROM rebuilds; (b) area versus model builds
% from the nominal shape (PROM, FD: area at each iteration; NM: best
% feasible evaluation so far), FOM grid optimum dotted. Colour: regime,
% line style and marker: method. Table of all runs printed.
fileL = [dataFolder 'LightBeamLinear/B_beam_light_beam_linear' tag '.mat'];
folderN = [dataFolder 'LightBeamNonlinear/'];
fileN = @(meth, r) sprintf('%sB_beam_light_beam_nonlinear_m2_%s%s%s.mat', folderN, meth, ...
    repmat(sprintf('_start%d', r), 1, r > 1), tag);
if isfile(fileL) && isfile(fileN('PROM', 1))
    L = load(fileL, 'runs', 'others', 'xi0s', 'xiT', 'gridFOM', 'delta0', 'opt');
    nS = size(L.xi0s, 2);
    reg = cell(1, 2);                       % linear, nonlinear
    reg{1} = struct('PROM', {L.runs}, 'FD', {L.others.FD}, 'NM', {L.others.NM}, ...
        'grid', L.gridFOM, 'delta0', L.delta0);
    N = load([folderN 'B_beam_light_beam_nonlinear_nominal' tag '.mat'], 'delta0');
    G = load([folderN 'B_beam_light_beam_nonlinear_m2_FOMgrid.mat'], 'res');
    reg{2} = struct('PROM', {cell(1, nS)}, 'FD', {cell(1, nS)}, 'NM', {cell(1, nS)}, ...
        'grid', G.res, 'delta0', N.delta0);
    meths = {'PROM', 'FD', 'NM'};
    for im = 1:3
        for r = 1:nS
            if isfile(fileN(meths{im}, r))
                S = load(fileN(meths{im}, r), 'res'); reg{2}.(meths{im}){r} = S.res;
            end
        end
    end
    for k = 1:2                             % PROM: final area and builds as the other methods
        for r = 1:nS
            if isempty(reg{k}.PROM{r}), continue, end
            reg{k}.PROM{r}.areaStar = prod(1 + reg{k}.PROM{r}.xiStar);
            reg{k}.PROM{r}.nBuild = reg{k}.PROM{r}.nModel;
        end
    end
    regNames = {'10 g (linear)', '102 g (nonlinear)'};
    methNames = {'PROM', 'ROM FD', 'ROM NM'};

    % table
    fprintf('\nLightest beam, %d VMs: regime | method | start | xi* | area | delta/delta0 FOM | builds | time [s]\n', nVM);
    for k = 1:2
        fprintf('%s: FOM grid optimum (interpolated) %s, area %.3f\n', regNames{k}, ...
            mat2str(reg{k}.grid.xiInterp.', 3), reg{k}.grid.areaInterp);
        for im = 1:3
            for r = 1:nS
                o = reg{k}.(meths{im}){r};
                if isempty(o), continue, end
                fprintf('%s | %-6s | %s | [%+.3f %+.3f] | %.3f | %.3f | %3d | %4.0f\n', regNames{k}, ...
                    methNames{im}, mat2str(L.xi0s(:, r).', 2), o.xiStar, o.areaStar, ...
                    o.deltaFOM/reg{k}.delta0, o.nBuild, o.time);
            end
        end
    end

    % figure
    cReg = {[0 0.4470 0.7410], [0.8500 0.3250 0.0980]};
    styles = {'-', '--', ':'}; marks = {'o', 's', '^'};
    xiMax = L.opt.xiMax;
    f6 = figure('Units','centimeters','Position',[2 2 8.8 7.2]);
    tl = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    nexttile; hold on; box on
    [XH, XW] = ndgrid(linspace(-xiMax, xiMax, 61));
    [Cc, hc] = contour(XH, XW, (1 + XH).*(1 + XW), 0.6:0.2:1.6, 'LineColor', [0.75 0.75 0.75]);
    clabel(Cc, hc, 'FontSize', 6, 'Color', [0.5 0.5 0.5], 'LabelSpacing', 200);
    for k = 1:2
        g = reg{k}.grid;
        D = interpn(g.grid1, g.grid2, g.delta, XH, XW, 'spline');
        contour(XH, XW, D, g.deltaMax*[1 1], '--', 'LineColor', cReg{k}, 'LineWidth', 1.0);
        for r = 1:nS
            o = reg{k}.PROM{r};
            if isempty(o), continue, end
            plot(o.xi(1, :), o.xi(2, :), '-', 'Color', cReg{k}, 'LineWidth', 1.0);
            plot(o.xi(1, o.rebuildIdx + 1), o.xi(2, o.rebuildIdx + 1), '.', 'Color', cReg{k}, 'MarkerSize', 8);
        end
    end
    plot(L.xi0s(1, :), L.xi0s(2, :), 'ko', 'MarkerFaceColor', 'w', 'MarkerSize', 4);
    for k = 1:2
        for im = 3:-1:1
            for r = 1:nS
                o = reg{k}.(meths{im}){r};
                if isempty(o), continue, end
                plot(o.xiStar(1), o.xiStar(2), marks{im}, 'Color', cReg{k}, 'MarkerSize', 5, ...
                    'MarkerFaceColor', cReg{k}*(im == 1) + [1 1 1]*(im > 1));
            end
        end
        plot(reg{k}.grid.xiInterp(1), reg{k}.grid.xiInterp(2), 'd', 'Color', 'k', ...
            'MarkerFaceColor', cReg{k}, 'MarkerSize', 5);
    end
    plot(L.xiT(1), L.xiT(2), 'kp', 'MarkerSize', 7);
    axis equal; xlim(xiMax*[-1 1] + [-0.02 0.02]); ylim(xiMax*[-1 1] + [-0.02 0.02]);
    xlabel('$\xi_H$'); ylabel('$\xi_W$'); title('(a)')

    nexttile; hold on; box on; grid on
    for k = 1:2
        for im = 1:3
            o = reg{k}.(meths{im}){1};
            if isempty(o), continue, end
            switch meths{im}
                case {'PROM', 'FD'}
                    nb = arrayfun(@(j) nnz(o.rebuildIdx <= j), 0:numel(o.area) - 1);
                    if strcmp(meths{im}, 'FD'), nb = nb*5; end
                    a = o.area;
                case 'NM'
                    a = arrayfun(@(j) prod(1 + o.xiEval(:, j)), 1:size(o.xiEval, 2));
                    a(~isfinite(o.LEval)) = Inf;
                    a = cummin(a); a(isinf(a)) = NaN;
                    nb = cumsum(~isnan(o.deltaEval));
            end
            stairs(nb, a, styles{im}, 'Color', cReg{k}, 'LineWidth', 1.0);
            plot(o.nBuild, o.areaStar, marks{im}, 'Color', cReg{k}, 'MarkerSize', 5, ...
                'MarkerFaceColor', cReg{k}*(im == 1) + [1 1 1]*(im > 1));
        end
        yline(reg{k}.grid.areaInterp, ':', 'Color', cReg{k}, 'LineWidth', 1.0);
    end
    set(gca, 'XScale', 'log', 'XMinorGrid', 'off'); xlim([1 100]); ylim([0.65 1.05])
    xlabel('model builds'); ylabel('area $WH/(W_0H_0)$'); title('(b)')

    h = [plot(NaN, NaN, '-', 'Color', cReg{1}, 'LineWidth', 1.2), ...
         plot(NaN, NaN, '-', 'Color', cReg{2}, 'LineWidth', 1.2), ...
         plot(NaN, NaN, 'k--', 'LineWidth', 1.0), ...
         plot(NaN, NaN, 'k-o', 'MarkerFaceColor', 'k', 'MarkerSize', 4), ...
         plot(NaN, NaN, 'k--s', 'MarkerFaceColor', 'w', 'MarkerSize', 4), ...
         plot(NaN, NaN, 'k:^', 'MarkerFaceColor', 'w', 'MarkerSize', 4), ...
         plot(NaN, NaN, 'kd', 'MarkerFaceColor', [0.5 0.5 0.5], 'MarkerSize', 4), ...
         plot(NaN, NaN, 'kp', 'MarkerSize', 6), ...
         plot(NaN, NaN, 'ko', 'MarkerFaceColor', 'w', 'MarkerSize', 4)];
    lg = legend(h, [regNames, {'FOM limit $\delta = 1.2\,\delta_0$'}, methNames, ...
        {'FOM grid', 'Timoshenko', 'initial shapes'}], ...
        'NumColumns', 3, 'FontSize', 7);
    lg.ItemTokenSize = [18 8];
    lg.Layout.Tile = 'south';
    exportgraphics(f6, [figFolder 'B_beam_light_beam' tag '.pdf'], 'ContentType', 'vector');
end

%% 7. PAPER FIGURE: LIGHTEST BEAM, LINEAR REGIME __________________________
% (a) design map: area contours, FOM deflection limit (FOM grid,
% interpolated, labelled along the line), PROM paths from the three initial
% designs (dots: PROM rebuilds), FOM grid and Timoshenko optima; (b) area
% over the iterations, FOM grid optimum dotted. Colour and line style:
% initial design. Both panels have the same height, one legend below
% (contour value written on the legend line of the area).
file = [dataFolder 'LightBeamLinear/B_beam_light_beam_linear' tag '.mat'];
if isfile(file)
    L = load(file, 'runs', 'xi0s', 'gridFOM', 'opt', 'xiT');
    nS = size(L.xi0s, 2);
    xiMax = L.opt.xiMax;
    co = get(groot, 'defaultAxesColorOrder');
    styles = {'-', '--', '-.'};
    ticks = [-0.3 -0.15 0 0.15 0.3];
    wFig = 8.8; hAx = 3.6; yAx = 2.2;           % figure width, axes height and bottom [cm]
    f7 = figure('Units', 'centimeters', 'Position', [2 2 wFig yAx + hAx + 0.3]);

    % (a) design map
    ax1 = axes('Units', 'centimeters', 'Position', [1.2 yAx hAx hAx]); hold on; box on
    [XH, XW] = ndgrid(linspace(-xiMax, xiMax, 61));
    [Cc, hc] = contour(XH, XW, (1 + XH).*(1 + XW), 0.6:0.2:1.6, 'LineColor', [0.75 0.75 0.75]);
    clabel(Cc, hc, [0.6 0.8 1.2 1.4], 'FontSize', 6, 'Color', [0.5 0.5 0.5], 'LabelSpacing', 200);
    g = L.gridFOM;
    D = interpn(g.grid1, g.grid2, g.delta, XH, XW, 'spline');
    h = gobjects(1, nS + 3);
    Cd = contour(XH, XW, D, g.deltaMax*[1 1], 'k-', 'LineWidth', 1.2);
    % limit written along the contour, left of it, at xi_W = yLab
    pts = Cd(:, 2:Cd(2, 1) + 1); yLab = 0.08;
    xL = interp1(pts(2, :), pts(1, :), yLab + [-0.05 0 0.05]);
    ang = atan2d(-0.1, xL(1) - xL(3));      % read from top to bottom
    text(xL(2) - 0.02, yLab, '$\delta = 1.2\,\delta_0$', 'Rotation', ang, 'FontSize', 7, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
    for r = 1:nS
        o = L.runs{r};
        h(r) = plot(o.xi(1, :), o.xi(2, :), styles{r}, 'Color', co(r, :), 'LineWidth', 1.2);
        plot(o.xi(1, o.rebuildIdx + 1), o.xi(2, o.rebuildIdx + 1), '.', 'Color', co(r, :), 'MarkerSize', 9);
        plot(L.xi0s(1, r), L.xi0s(2, r), 'o', 'Color', co(r, :), 'MarkerFaceColor', 'w', 'MarkerSize', 4);
        text(L.xi0s(1, r) + 0.03, L.xi0s(2, r), sprintf('start %d', r), 'Color', co(r, :), ...
            'FontSize', 7, 'VerticalAlignment', 'middle');
    end
    h(nS + 1) = plot(g.xiInterp(1), g.xiInterp(2), 'kd', 'MarkerFaceColor', 'w', 'MarkerSize', 5);
    h(nS + 2) = plot(L.xiT(1), L.xiT(2), 'kx', 'MarkerSize', 6, 'LineWidth', 1.0);
    h(nS + 3) = plot(NaN, NaN, '-', 'Color', [0.75 0.75 0.75]);
    xlim(xiMax*[-1 1] + [-0.02 0.02]); ylim(xiMax*[-1 1] + [-0.02 0.02]);   % square axes: equal scales
    set(ax1, 'XTick', ticks, 'YTick', ticks)
    xlabel('$\xi_\mathrm{H}$'); ylabel('$\xi_\mathrm{W}$')

    % (b) area over the iterations
    ax2 = axes('Units', 'centimeters', 'Position', [1.2 + hAx + 1.3, yAx, wFig - hAx - 2.7, hAx]);
    hold on; box on; grid on
    for r = 1:nS
        o = L.runs{r}; it = 0:numel(o.area) - 1;
        plot(it, o.area, styles{r}, 'Color', co(r, :), 'LineWidth', 1.2);
        plot(it(o.rebuildIdx + 1), o.area(o.rebuildIdx + 1), '.', 'Color', co(r, :), 'MarkerSize', 9);
        plot(0, o.area(1), 'o', 'Color', co(r, :), 'MarkerFaceColor', 'w', 'MarkerSize', 4);
    end
    yline(g.areaInterp, 'k:', 'LineWidth', 1.0);
    xlabel('iteration'); ylabel('area $WH/(W_0H_0)$')

    labels = [arrayfun(@(r) sprintf('PROM, start %d', r), 1:nS, 'UniformOutput', false), ...
        {'FOM optimum (grid)', 'Timoshenko optimum', 'area $WH/(W_0H_0)$'}];
    lg = legend(h, labels, 'NumColumns', 2, 'FontSize', 7, 'Units', 'centimeters');
    lg.ItemTokenSize = [24 8];
    lg.Position(1:2) = [(wFig - lg.Position(3))/2, 0.3];
    % contour value on the middle of the legend line of the area (last item:
    % column 2, row 3); column widths from the label widths, cTok: distance
    % from the left of a column to the middle of its line [cm]
    hFig = f7.Position(4);
    axO = axes('Units', 'centimeters', 'Position', [0 0 wFig hFig], 'Visible', 'off', ...
        'XLim', [0 wFig], 'YLim', [0 hFig]);
    wLab = zeros(1, numel(labels));
    for j = 1:numel(labels)
        tt = text(axO, 0, 0, labels{j}, 'FontSize', 7, 'Units', 'centimeters');
        wLab(j) = tt.Extent(3); delete(tt);
    end
    p = lg.Position;
    w1 = max(wLab(1:nS)); w2 = max(wLab(nS+1:end));
    a = (p(3) - w1 - w2)/2;                     % column width without its label
    cTok = 0.53;
    xTok = p(1) + a + w1 + cTok;
    text(axO, xTok, p(2) + p(4)/6, '0.8', 'FontSize', 6, 'Interpreter', 'latex', ...
        'Color', [0.5 0.5 0.5], 'BackgroundColor', 'w', 'Margin', 0.5, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
    exportgraphics(f7, [figFolder 'B_beam_light_beam_linear_paper' tag '.pdf'], 'ContentType', 'vector');
end

%% FUNCTIONS ______________________________________________________________
function V = volume_ratio(xi, active)
    % beam volume / nominal volume (as in B_beam_light_beam_nonlinear.m)
    x = zeros(4, 1); x(active) = xi;
    V = (1 + x(1))*(1 + x(2)) + x(3)*x(4)/3;
end

function r = beam_ratio(P, xi, caseStruct, model)
    % beam theory deflection ratio delta(xi)/delta(0); model 1: EB, 2: Timoshenko
    [wEB, wT] = beam_theory_deflection(P, xi, caseStruct);
    [wEB0, wT0] = beam_theory_deflection(P, [0; 0], caseStruct);
    if model == 1, r = wEB/wEB0; else, r = wT/wT0; end
end
