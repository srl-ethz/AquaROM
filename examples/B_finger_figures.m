% ------------------------------------------------------------------------
% B_finger_figures.m
%
% Description: Figures of the soft finger examples (finger_parameters.m),
% from the saved results of B_finger_force.m and B_finger_grid.m (each
% section is skipped if its results are missing):
%   1. summary: shape variations, design map (FOM grid) with the PROM,
%      FD and Nelder-Mead optima, and nominal and optimal bent fingers
%   2. convergence: tip displacement and shape parameters of the PROM and
%      FD rebuilds versus the number of model builds
%
% Last modified: 09/12/2026, Mathieu Dubied, ETH Zurich
% ------------------------------------------------------------------------
clear;
close all;
clc
if ~isdeployed && usejava('desktop')
  cd(fileparts(matlab.desktop.editor.getActiveFilename));
end
set(groot,'defaulttextinterpreter','latex');
set(groot,'defaultAxesTickLabelInterpreter','latex');
set(groot,'defaultLegendInterpreter','latex');
forceFolder = 'Results/Data/B_finger/Force/';
gridFolder = 'Results/Data/B_finger/Grid/';
figFolder = 'Results/Figures/B_finger/';
if ~exist(figFolder, 'dir'), mkdir(figFolder); end

P = finger_parameters(beam_parameters());
[~, nodes0, elements, sets0] = beam_mesh(P);
[~, muscle] = finger_parameters(P, elements, nodes0);
tip = sets0.tipTopEdge(ceil(end/2));
co = get(groot, 'defaultAxesColorOrder');
cPass = [0.85 0.85 0.85]; cMus = co(2, :);
side = side_faces(nodes0, elements);
act = P.shape.active; m = numel(act);
xiNames = {5, '$\xi_\mathrm{base}$'; 6, '$\xi_\mathrm{tip}$'; 7, '$\xi_\mathrm{mid}$'};
xiLabel = @(j) xiNames{[xiNames{:, 1}] == act(j), 2};
outPROM = []; outFD = [];
if isfile([forceFolder 'B_finger_force_PROM.mat'])
    S = load([forceFolder 'B_finger_force_PROM.mat'], 'outPROM'); outPROM = S.outPROM;
end
if isfile([forceFolder 'B_finger_force_FD.mat'])
    S = load([forceFolder 'B_finger_force_FD.mat'], 'outFD'); outFD = S.outFD;
end

fileFOM = [forceFolder 'B_finger_force_FOM.mat'];
fileGrid = [gridFolder 'B_finger_grid_FOM.mat'];
% nominal finger and each shape variation at +xiMax (side views)
xiM = P.finger.xiMax;
rows = [{zeros(m, 1), 'nominal'}; cell(m, 2)];
for j = 1:m
    e = zeros(m, 1); e(j) = xiM;
    name = xiLabel(j);
    rows(j + 1, :) = {e, [name(1:end-1) ' = \pm ' num2str(xiM) '$']};
end
nR = size(rows, 1);

%% 1. SUMMARY: SHAPE VARIATIONS, DESIGN MAP AND BENT FINGERS ____________
% one column: (top left) nominal finger and the shape variations at
% +-xiMax (side view); (top right) design map as the beam paper
% figure (B_beam_figures.m, 7.): FOM tip displacement contours (grid,
% interpolated), PROM paths from the three initial shapes (dots: PROM
% rebuilds), FOM grid, ROM FD and Nelder-Mead optima; (middle) legend;
% (bottom) nominal and optimal (PROM) fingers bent by the muscle against
% the tip force (FOM)
if isfile(fileGrid) && isfile(fileFOM)
    load(fileGrid, 'G'); load(fileFOM, 'fom');
    fs = 8;                                     % font size [pt]
    styles = {'-', '--', '-.'};
    ticks = [-0.4 -0.2 0 0.2 0.4];
    wFig = 8.8; hAx = 3.6; yAx = 4.35;          % figure width, map size and bottom [cm]
    hFig = yAx + hAx + 0.25;
    f = figure('Units', 'centimeters', 'Position', [2 2 wFig hFig]);

    % top left: nominal finger and shape variations
    limS = {[-3 108], [-13 24]};                % [mm]
    wS = 3.75; hS = wS*diff(limS{2})/diff(limS{1});
    for r = 1:nR
        axes('Units', 'centimeters', 'Position', [0.05, yAx + hAx - r*hS - (r - 1)*0.05, wS, hS]); hold on
        [~, nodes] = beam_mesh(P, rows{r, 1});
        plot_side(nodes*1e3, side, muscle, cPass, cMus);
        if r > 1
            [~, nodes] = beam_mesh(P, -rows{r, 1});
            [xo, zo] = side_outline(nodes*1e3, side);
            plot(xo, zo, 'k--', 'LineWidth', 0.6);
        end
        plot([0 0], [-9 17], 'k-', 'LineWidth', 1.5);           % clamp
        axis equal off; xlim(limS{1}); ylim(limS{2})
        text(2, 18, rows{r, 2}, 'VerticalAlignment', 'bottom', 'FontSize', fs)
    end

    % top right: design map
    ax1 = axes('Units', 'centimeters', 'Position', [wFig - hAx - 0.15, yAx, hAx, hAx]); hold on; box on
    g = G.xiGrid;
    [X1, X2] = ndgrid(linspace(g(1), g(end), 81));
    Wq = interpn(g, g, G.w, X1, X2, 'spline');
    [Cc, hc] = contour(X1, X2, Wq, 0:1:8, 'LineColor', [0.75 0.75 0.75]);
    clabel(Cc, hc, [0 2 4 6 8], 'FontSize', fs - 1, 'Color', [0.5 0.5 0.5], 'LabelSpacing', 200);
    h = gobjects(1, 7);
    for r = 1:3
        file = sprintf('%sB_finger_force_PROM%s.mat', forceFolder, repmat(sprintf('_start%d', r), 1, r > 1));
        S = load(file, 'outPROM'); o = S.outPROM;
        h(r) = plot(o.xi(1, :), o.xi(2, :), styles{r}, 'Color', co(r, :), 'LineWidth', 1.2);
        plot(o.xiRebuild(1, :), o.xiRebuild(2, :), '.', 'Color', co(r, :), 'MarkerSize', 9);
        plot(o.xi(1, 1), o.xi(2, 1), 'o', 'Color', co(r, :), 'MarkerFaceColor', 'w', 'MarkerSize', 4);
        text(o.xi(1, 1) - 0.03, o.xi(2, 1), sprintf('start %d', r), 'Color', co(r, :), ...
            'FontSize', fs, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle');
    end
    [~, kOpt] = max(Wq(:));
    fprintf('FOM grid optimum (interpolated): xi = [%+.3f %+.3f], w_tip = %.2f mm\n', ...
        X1(kOpt), X2(kOpt), Wq(kOpt));
    h(4) = plot(X1(kOpt), X2(kOpt), 'kd', 'MarkerFaceColor', 'w', 'MarkerSize', 5);
    xiFD = fom.xi(:, strcmp(fom.names, 'FD')); xiNM = fom.xi(:, strcmp(fom.names, 'NM'));
    h(5) = plot(xiFD(1), xiFD(2), 'ks', 'MarkerSize', 5);
    h(6) = plot(xiNM(1), xiNM(2), 'k^', 'MarkerSize', 5);
    h(7) = plot(NaN, NaN, '-', 'Color', [0.75 0.75 0.75]);
    xlim(P.finger.xiMax*[-1 1] + [-0.02 0.02]); ylim(P.finger.xiMax*[-1 1] + [-0.02 0.02]);
    set(ax1, 'XTick', ticks, 'YTick', ticks, 'FontSize', fs)
    xlabel(xiLabel(1)); ylabel(xiLabel(2))

    % legend, below the top panels
    labels = {'PROM, start 1', 'PROM, start 2', 'PROM, start 3', 'FOM grid opt.', ...
        'ROM FD opt.', 'Nelder--Mead opt.', '$w_\mathrm{tip}$ [mm]'};
    lg = legend(h, labels, 'NumColumns', 3, 'FontSize', fs, 'Units', 'centimeters');
    lg.ItemTokenSize = [12 8];
    lg.Position(1:2) = [(wFig - lg.Position(3))/2, yAx - 0.85 - lg.Position(4)];
    % contour value on the middle of the legend line of w_tip (last item:
    % column 3, row 1); column widths from the label widths, cTok: distance
    % from the left of a column to the middle of its line [cm]
    axO = axes('Units', 'centimeters', 'Position', [0 0 wFig hFig], 'Visible', 'off', ...
        'XLim', [0 wFig], 'YLim', [0 hFig]);
    wLab = zeros(1, numel(labels));
    for j = 1:numel(labels)
        tt = text(axO, 0, 0, labels{j}, 'FontSize', fs, 'Units', 'centimeters');
        wLab(j) = tt.Extent(3); delete(tt);
    end
    p = lg.Position;
    wCol = [max(wLab(1:3)), max(wLab(4:6)), wLab(7)];
    a = (p(3) - sum(wCol))/3;                   % column width without its label
    cTok = 0.33;
    xTok = p(1) + 2*a + wCol(1) + wCol(2) + cTok;
    yTok = p(2) + 5*p(4)/6 - 0.045;              % middle of row 1, digit centred on the line
    text(axO, xTok, yTok, '6', 'FontSize', fs - 1, 'Interpreter', 'none', 'FontName', get(groot, 'defaultTextFontName'), ...
        'Color', [0.5 0.5 0.5], 'BackgroundColor', 'w', 'Margin', 0.5, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');

    % bottom: nominal and optimal fingers bent against the tip force
    limB = {[-3 108], [-13 36]};
    wB = (wFig - 0.3)/2; hB = wB*diff(limB{2})/diff(limB{1});
    shown = find(ismember(fom.names, {'nominal', 'PROM'}));
    titles = {'nominal', 'optimized'};
    for k = 1:2
        axes('Units', 'centimeters', 'Position', [0.05 + (k - 1)*(wB + 0.2), 0.05, wB, hB]); hold on
        [~, nodes] = beam_mesh(P, fom.xi(:, shown(k)));
        nodesDef = nodes + reshape(fom.u{shown(k)}, 3, []).';
        [xo, zo] = side_outline(nodes*1e3, side);
        plot(xo, zo, 'k:', 'LineWidth', 0.6);
        plot_side(nodesDef*1e3, side, muscle, cPass, cMus);
        pt = nodesDef(tip, [1 3])*1e3;
        % tip force: shaft and filled head [mm], with its name
        plot(pt(1)*[1 1], pt(2) + [11 4], 'k-', 'LineWidth', 1.0);
        patch(pt(1) + [-1.8 1.8 0], pt(2) + [4.5 4.5 0.5], 'k', 'EdgeColor', 'none');
        text(pt(1) - 2.5, pt(2) + 9, '$\mathbf{f}_c$', 'FontSize', fs, ...
            'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle');
        plot([0 0], [-9 17], 'k-', 'LineWidth', 1.5);           % clamp
        axis equal off; xlim(limB{1}); ylim(limB{2})
        text(2, 23, sprintf('%s: $w_\\mathrm{tip} = %.1f$ mm', titles{k}, fom.w(shown(k))), ...
            'VerticalAlignment', 'bottom', 'FontSize', fs)
    end
    exportgraphics(f, [figFolder 'B_finger_summary.pdf'], 'ContentType', 'vector');
end

%% 2. CONVERGENCE _________________________________________________________
% tip displacement (first-order model at the rebuilds, FOM of the initial
% and final shapes: squares, filled: PROM, open: FD) and shape parameters
% of the rebuilt models versus the number of model builds (PROM: 1 per
% rebuild, ROM FD: 2m+1 per rebuild); line style: method, colour:
% parameter; legend below, with line-only entries for the methods and the
% parameters
if ~isempty(outPROM)
    outs = {outPROM, outFD}; names = {'PROM', 'ROM FD'}; fomNames = {'PROM', 'FD'}; styles = {'-', '--'};
    perBuild = [1, 2*m + 1];
    fom = []; if isfile(fileFOM), load(fileFOM, 'fom'); end
    f = figure('Units', 'centimeters', 'Position', [2 2 8.8 7.5]);
    tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
    ax1 = nexttile; hold on; box on; grid on
    ax2 = nexttile; hold on; box on; grid on
    for k = 1:2
        o = outs{k};
        if isempty(o), continue, end
        nb = perBuild(k)*(1:numel(o.rebuildIdx));
        plot(ax1, nb, -o.JRebuild, [styles{k} 'o'], 'Color', 'k', 'LineWidth', 1.2, ...
            'MarkerSize', 3, 'MarkerFaceColor', 'k');
        if ~isempty(fom) && any(strcmp(fom.names, fomNames{k}))
            plot(ax1, nb(end), fom.w(strcmp(fom.names, fomNames{k})), 's', 'Color', co(3, :), ...
                'MarkerFaceColor', co(3, :)*(k == 1) + [1 1 1]*(k == 2), 'MarkerSize', 6, 'LineWidth', 1.2);
        end
        for j = 1:m
            plot(ax2, nb, o.xiRebuild(j, :), [styles{k} 'o'], 'Color', co(j, :), 'LineWidth', 1.2, ...
                'MarkerSize', 3, 'MarkerFaceColor', co(j, :));
        end
    end
    if ~isempty(fom)
        plot(ax1, 1, fom.w(1), 's', 'Color', co(3, :), 'MarkerFaceColor', co(3, :), 'MarkerSize', 6);
    end
    ylabel(ax1, '$w_\mathrm{tip}$ [mm]'); ylabel(ax2, '$\xi$'); xlabel(ax2, 'model builds')
    ylim(ax2, xiM*[-1 1]*1.05); linkaxes([ax1 ax2], 'x'); set(ax1, 'XTickLabel', [])
    h = [plot(ax2, NaN, NaN, 'k-', 'LineWidth', 1.2), plot(ax2, NaN, NaN, 'k--', 'LineWidth', 1.2), ...
        arrayfun(@(j) plot(ax2, NaN, NaN, '-', 'Color', co(j, :), 'LineWidth', 1.2), 1:m), ...
        plot(ax2, NaN, NaN, 's', 'Color', co(3, :), 'MarkerFaceColor', co(3, :), 'MarkerSize', 6), ...
        plot(ax2, NaN, NaN, 's', 'Color', co(3, :), 'MarkerFaceColor', 'w', 'MarkerSize', 6, 'LineWidth', 1.2)];
    labels = [names, arrayfun(xiLabel, 1:m, 'UniformOutput', false), {'FOM (PROM shape)', 'FOM (FD shape)'}];
    lg = legend(ax2, h, labels, 'NumColumns', 3, 'FontSize', 8);
    lg.Layout.Tile = 'south';
    exportgraphics(f, [figFolder 'B_finger_convergence.pdf'], 'ContentType', 'vector');
end

%% FUNCTIONS ______________________________________________________________
function side = side_faces(nodes0, elements)
    % corner nodes of the element faces on the side y = 0 (one row per
    % element, NaN if the element has no face there), ordered around the
    % face in the x-z plane
    side = nan(size(elements, 1), 4);
    yMin = min(nodes0(:, 2));
    for e = 1:size(elements, 1)
        c = elements(e, 1:8);
        c = c(abs(nodes0(c, 2) - yMin) < 1e-9);
        if numel(c) ~= 4, continue, end
        xz = nodes0(c, [1 3]);
        [~, o] = sort(atan2(xz(:, 2) - mean(xz(:, 2)), xz(:, 1) - mean(xz(:, 1))));
        side(e, :) = c(o);
    end
end

function [hp, hm] = plot_side(nodes, side, muscle, cPass, cMus)
    % side faces in the x-z plane: passive and muscle elements filled, mesh
    % edges in grey
    has = ~isnan(side(:, 1));
    opts = {'EdgeColor', [0.4 0.4 0.4], 'LineWidth', 0.3};
    fp = side(has & ~muscle, :); fm = side(has & muscle, :);
    hp = patch('Faces', fp, 'Vertices', nodes(:, [1 3]), 'FaceColor', cPass, opts{:});
    hm = patch('Faces', fm, 'Vertices', nodes(:, [1 3]), 'FaceColor', cMus, opts{:});
end

function [X, Z] = side_outline(nodes, side)
    % outline of the side faces (edges belonging to a single face), joined
    % into one closed line: x and z coordinates
    side = side(~isnan(side(:, 1)), :);
    E = [side(:, [1 2]); side(:, [2 3]); side(:, [3 4]); side(:, [4 1])];
    [Es, ~, id] = unique(sort(E, 2), 'rows');
    Eb = Es(accumarray(id, 1) == 1, :);
    loop = Eb(1, :); Eb(1, :) = [];
    while ~isempty(Eb)
        [r, c] = find(Eb == loop(end), 1);
        loop(end+1) = Eb(r, 3 - c); %#ok<AGROW>
        Eb(r, :) = [];
    end
    X = nodes(loop, 1); Z = nodes(loop, 3);
end
