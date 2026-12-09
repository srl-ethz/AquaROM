% ------------------------------------------------------------------------
% A_fish_figures.m
%
% Description: Figures of the FOM / (P)ROM comparison of the fish, from
% the saved results of A_fish_FOM_PROM_comparison.m
% (Results/Data/A_fish/A_results_<n>el.csv, no computation):
%   1. computational time: (A) total time of the FOM, ROM and PROMs versus
%      the number of elements, averaged over the actuation levels; (B)
%      build and simulation time of the ROM and of the PROM (3 parameters)
%   2. accuracy heat maps: absolute and relative error of the maximum head
%      displacement of the ROM against the FOM, over the number of
%      elements and the FOM tail amplitude; the case of the trajectory
%      figure (largest amplitude at 8086 elements) is framed
%
% Last modified: 09/12/2026, Mathieu Dubied, ETH Zurich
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
dataFolder = 'Results/Data/A_fish/';
figFolder = 'Results/Figures/A_fish/';

%% READ RESULTS ___________________________________________________________
% Columns:  [num_elements, kActu, ...
%  3-4      max_uHead_FOM, max_uTail_FOM, ...
%  5-6      max_uHead_ROM, max_uTail_ROM, ...
%  7-8      max_uHead_PROM_3, max_uTail_PROM_3, ...
%  9-10     max_uHead_PROM_5, max_uTail_PROM_5, ...
%  11-12    max_uHead_PROM_8, max_uTail_PROM_8, ...
%  13-15    timeFOMBuild, timeFOMSolve, timeFOM, ...
%  16-18    timeROMBuild, timeROMSolve, timeROM, ...
%  19-21    timePROMBuild_3, timePROMSolve_3, timePROM_3, ...
%  22-24    timePROMBuild_5, timePROMSolve_5, timePROM_5, ...
%  25-27    timePROMBuild_8, timePROMSolve_8, timePROM_8]
nElementsList = [1272, 4270, 8086, 16009, 24822];
resultSummary = [];
for i = 1:numel(nElementsList)
    resultSummary = [resultSummary; readmatrix(sprintf('%sA_results_%del.csv', dataFolder, nElementsList(i)))]; %#ok<AGROW>
end
cases = unique(resultSummary(:, 1));
avgResults = zeros(numel(cases), size(resultSummary, 2));
for i = 1:numel(cases)
    avgResults(i, :) = mean(resultSummary(resultSummary(:, 1) == cases(i), :), 1, 'omitnan');
end
n = avgResults(:, 1);
co = get(groot, 'defaultAxesColorOrder');

%% 1. COMPUTATIONAL TIME __________________________________________________
% axes positions in cm; legend of (A) above its axes, legend of (B) inside;
% panel labels left of the legend of (A), and at the same height above (B),
% aligned with the left edge of the y-label
wFig = 9; hFig = 10.4;
f = figure('Units', 'centimeters', 'Position', [3 3 wFig hFig]);
axPos = {[1.5 5.55 7.2 3.3], [1.5 1.0 7.2 3.3]};

ax1 = axes('Units', 'centimeters', 'Position', axPos{1}); hold on; grid on; box on
p = gobjects(1, 5);
p(1) = plot(n, avgResults(:, 15), '--', 'Color', co(1, :), 'LineWidth', 1.0);
p(2) = plot(n, avgResults(:, 18), '-', 'Color', co(2, :), 'LineWidth', 1.0);
p(3) = plot(n, avgResults(:, 21), '-.', 'Color', co(3, :), 'LineWidth', 1.0);
p(4) = plot(n, avgResults(:, 24), '-.', 'Color', co(4, :), 'LineWidth', 1.0);
p(5) = plot(n, avgResults(:, 27), '-.', 'Color', co(5, :), 'LineWidth', 1.0);
xlim([1272 24822]); set(ax1, 'YScale', 'log'); yticks([100 1000])
xlabel('Number of finite elements'); yl1 = ylabel('Computation effort [s]');
lg = legend(p, {'FOM', 'ROM', 'PROM 3p', 'PROM 5p', 'PROM 8p'}, 'NumColumns', 3, 'Units', 'centimeters');
lg.Position(1:2) = [axPos{1}(1) + (axPos{1}(3) - lg.Position(3))/2, axPos{1}(2) + axPos{1}(4) + 0.15];

ax2 = axes('Units', 'centimeters', 'Position', axPos{2}); hold on; grid on; box on
fillArea = @(y0, y1, c, a, name) fill([n; flipud(n)], [y0; flipud(y1)], c, 'FaceAlpha', a, ...
    'EdgeColor', 'none', 'DisplayName', name);
fillArea(zeros(size(n)), avgResults(:, 19), co(3, :), 0.3, 'Build PROM 3p');
fillArea(avgResults(:, 19), avgResults(:, 21), co(3, :), 0.6, 'Simulate PROM 3p');
fillArea(zeros(size(n)), avgResults(:, 16), co(2, :), 0.3, 'Build ROM');
fillArea(avgResults(:, 16), avgResults(:, 18), co(2, :), 0.6, 'Simulate ROM');
xlim([1272 24822]); ylim([0, 1.55*max(avgResults(:, 21))])
xlabel('Number of finite elements'); ylabel('Computation effort [s]')
legend('Location', 'northeast', 'NumColumns', 2);
axO = axes('Units', 'centimeters', 'Position', [0 0 wFig hFig], 'Visible', 'off', ...
    'XLim', [0 wFig], 'YLim', [0 hFig]);
yLab = lg.Position(2) + lg.Position(4)/2 - (axPos{1}(2) + axPos{1}(4));   % above the top of the axes
yl1.Units = 'centimeters'; xLab = axPos{1}(1) + yl1.Extent(1);              % left edge of the y-label
text(axO, xLab, axPos{1}(2) + axPos{1}(4) + yLab, '(A)', 'FontSize', 10, 'VerticalAlignment', 'middle')
text(axO, xLab, axPos{2}(2) + axPos{2}(4) + yLab, '(B)', 'FontSize', 10, 'VerticalAlignment', 'middle')
exportgraphics(f, [figFolder 'A_results_computational_time.pdf'], 'Resolution', 600);

%% 2. ACCURACY HEAT MAPS __________________________________________________
X = resultSummary(:, 1);            % number of elements
Y = resultSummary(:, 4);            % FOM tail amplitude [cm]
[~, kFrame] = max(Y.*(X == 8086));  % case of the trajectory figure
errNames = {'abs', 'rel'};
for ie = 1:2
    if ie == 1
        values = resultSummary(:, 5) - resultSummary(:, 3);
        cbLabel = '$x$(ROM) - $x$(FOM) [cm]';
    else
        values = (resultSummary(:, 5) - resultSummary(:, 3))./resultSummary(:, 3)*100;
        cbLabel = '[$x$(ROM) - $x$(FOM)] / $x$(FOM) [\%]';
    end
    f = figure('Units', 'centimeters', 'Position', [3 3 9 7]); hold on
    gridres = 500;
    [xq, yq] = meshgrid(linspace(min(X), max(X), gridres), linspace(min(Y), max(Y), gridres));
    Vq = griddata(X, Y, values, xq, yq, 'linear');
    hm = pcolor(xq, yq, Vq); hm.EdgeColor = [.5 .5 .5];
    cb = colorbar('TickLabelInterpreter', 'latex');
    colormap jet
    shading interp
    plot(X, Y, 'kx', 'MarkerSize', 8, 'LineWidth', 1.0);
    contour(xq, yq, Vq, [0 0], 'LineColor', 'k', 'LineWidth', 1)
    xlabel('Number of finite elements')
    ylabel('Tail $y$-oscillation amplitude [cm]')
    xlim([650 24822]); ylim([0.4 2.6])
    cb.Label.Interpreter = 'latex'; cb.Label.String = cbLabel;
    % frame centred on the case of the trajectory figure [data units]
    dx = 900; dy = 0.13;
    rectangle('Position', [X(kFrame) - dx, Y(kFrame) - dy, 2*dx, 2*dy], 'EdgeColor', 'k', 'LineWidth', 1.5);
    % zero line on the colour bar
    drawnow
    cl = caxis(); zp = (0 - cl(1))/(cl(2) - cl(1));
    if zp > 0 && zp < 1
        cbp = cb.Position; yz = cbp(2) + zp*cbp(4);
        annotation('line', [cbp(1), cbp(1) + cbp(3)], [yz yz], 'Color', 'k', 'LineWidth', 1.0);
    end
    hold off
    exportgraphics(f, sprintf('%sA_results_%s_error_forward.pdf', figFolder, errNames{ie}), 'Resolution', 600);
end
fprintf('Framed case: %d elements, kActu %.0f, FOM tail amplitude %.2f cm\n', ...
    X(kFrame), resultSummary(kFrame, 2), Y(kFrame));
