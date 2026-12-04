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
% Each section is skipped if its results are missing.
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
if ~exist(figFolder, 'dir'), mkdir(figFolder); end

%% 1. STATIC SENSITIVITIES VS FINITE DIFFERENCES __________________________
file = [dataFolder 'FiniteDifference/B_beam_FD_static.mat'];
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
        title(sprintf('%s regime: %s', static(ip).name, static(ip).label))
    end
    lgd = legend({'FOM, central differences', 'PROM, sensitivity'}, 'Orientation', 'horizontal');
    lgd.Layout.Tile = 'south';
    exportgraphics(f1, [figFolder 'B_beam_FD_static.pdf'], 'ContentType', 'vector');
end

%% 2. LIGHTEST BEAM THAT IS STIFF ENOUGH, LINEAR REGIME ___________________
file = [dataFolder 'LightBeamLinear/B_beam_light_beam_linear.mat'];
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
    exportgraphics(f2, [figFolder 'B_beam_light_beam_linear.pdf'], 'ContentType', 'vector');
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
if isfile([dataFolder3 'B_beam_light_beam_nonlinear_nominal.mat'])
    load([dataFolder3 'B_beam_light_beam_nonlinear_nominal.mat'], 'delta0', 'deflectionFactor');
    methods = {'PROM', 'FD', 'NM', 'grid', 'FOMgrid'};
    methodNames = {'PROM, gradient', 'ROM, finite differences', 'ROM, Nelder-Mead', 'ROM, grid', ...
        'FOM, grid (reference)'};
    nOpt = 4;                               % methods compared on model builds
    co = get(groot, 'defaultAxesColorOrder');
    mColor = [co([1 2 5 4], :); 0 0 0];
    R = cell(4, numel(methods));            % R{m, method}
    for m = [2 4]
        for im = 1:numel(methods)
            file = sprintf('%sB_beam_light_beam_nonlinear_m%d_%s.mat', dataFolder3, m, methods{im});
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
    exportgraphics(f5, [figFolder 'B_beam_light_beam_nonlinear.pdf'], 'ContentType', 'vector');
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
