% ------------------------------------------------------------------------
% C_fish_figures.m
%
% Description: Figure and numerical values of the multi-objective
% co-optimisation of the fish (shape and actuation amplitude), from the
% saved results of C_fish_co_optimisation.m (no computation):
%   1. cost trajectories: energy and distance objectives of all iterations
%      for each weight w1 (w2 = 1 - w1), with the optima, the Pareto front
%      (interpolated through the optima) and the weights in the legend
%   2. numerical values: weights, alpha, optimal amplitude and shape
%      parameters, objectives, iterations and stopping criterion of each
%      run, printed and written to
%      Results/Data/C_fish/C_fish_numerical_values.txt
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
set(groot,'defaultLegendInterpreter','latex');
set(groot,'defaultAxesTickLabelInterpreter','latex');
dataFolder = 'Results/Data/C_fish/';
figFolder = 'Results/Figures/C_fish/';

% runs of C_fish_co_optimisation.m
kActu = 3.0e4;
alphaActu = 800;
w1List = [0.2 0.3 0.4 0.5 0.7];
fileCo = @(w1) sprintf('%sC_w1_%.2f_w2_%.2f_kActu_%.0f_alpha_%.0f.mat', dataFolder, w1, 1 - w1, kActu, alphaActu);
outs = cell(1, numel(w1List));
for i = 1:numel(w1List)
    S = load(fileCo(w1List(i)), 'out');
    outs{i} = S.out;
end
X = cellfun(@(o) o.LObj2Evo, outs, 'UniformOutput', false);
Y = cellfun(@(o) o.LObj1Evo, outs, 'UniformOutput', false);

%% 1. COST TRAJECTORIES ___________________________________________________
% axes positioned in cm, legend of the weights on the right side, arrows
% (energy consumption, swimming distance) along the top and right sides
wFig = 9; hFig = 8.8;
f = figure('Units', 'centimeters', 'Position', [3 3 wFig hFig]);
ax = axes('Units', 'centimeters', 'Position', [1.35 1.1 6.75 6.75]); hold on
co = get(groot, 'defaultAxesColorOrder');

% Pareto front through the optima
xe = cellfun(@(v) v(end), X); ye = cellfun(@(v) v(end), Y);
[xe, idx] = sort(xe); ye = ye(idx);
xq = linspace(min(xe), max(xe), 200);
plot(xq, interp1(xe, ye, xq, 'pchip'), '--', 'LineWidth', 1.0, 'Color', 'k');
% leader to the front between the optima of w1 = 0.4 and 0.5 (no trajectory there)
xT = mean(xe(3:4)); yT = interp1(xe, ye, xT, 'pchip');
quiver(xT - 9, yT - 150, 9, 150, 0, 'MaxHeadSize', 0, 'Color', 'k')
text(xT - 21, yT - 185, 'Pareto front', 'FontSize', 10)
text(xT - 19, yT - 255, '(optima)', 'FontSize', 10)

% trajectories and optima
h = gobjects(1, numel(X));
for k = 1:numel(X)
    plot(X{k}, Y{k}, '-o', 'LineWidth', 1, 'Color', co(k, :));
    h(k) = plot(X{k}(end), Y{k}(end), 'o', 'MarkerFaceColor', co(k, :), 'Color', co(k, :), ...
        'MarkerSize', 8, 'LineWidth', 2);
end
plot(X{1}(1), Y{1}(1), 'x', 'Color', 'k', 'MarkerSize', 15, 'LineWidth', 2);    % start
text(34, -60, 'nominal', 'FontSize', 10)
text(2, -40, '$w_2 > w_1$', 'FontSize', 10)                % low-energy end of the front
text(xe(end) - 5, ye(end) - 20, '$w_1 > w_2$', 'FontSize', 10, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle')   % high-distance end
xlabel('$L_{energy}$'); ylabel('$L_{distance}$')
xlim([0 75]); ylim([-1200 0]); grid on

% legend of the weights (w1, w2), right side of the axes
labels = arrayfun(@(w) sprintf('$(%.1f,\\,%.1f)$', w, 1 - w), w1List, 'UniformOutput', false);
hL = arrayfun(@(k) plot(NaN, NaN, 'o', 'MarkerFaceColor', co(k, :), 'Color', co(k, :), 'MarkerSize', 5), 1:numel(X));   % legend markers, smaller than the optima
lg = legend(hL, labels, 'Location', 'east', 'FontSize', 9);
title(lg, '$(w_1,\,w_2)$', 'FontSize', 8, 'FontWeight', 'normal');
lg.Units = 'centimeters'; lg.Position(2) = lg.Position(2) + 0.7;

% arrows along the top (energy consumption) and the right side (swimming
% distance), in normalised figure units
ax.Units = 'normalized'; axpos = ax.Position;
x1 = axpos(1) + 0.04; x2 = axpos(1) + axpos(3) - 0.04; y = axpos(2) + axpos(4) + 0.03;
annotation(f, 'arrow', [x1 x2], [y y]);
annotation(f, 'textbox', [mean([x1 x2]) y - 0.01 0.001 0.001], ...
    'String', '{-  \hspace{0.4cm}  energy consumption  \hspace{0.4cm}  +}', 'Interpreter', 'latex', ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
x = axpos(1) + axpos(3) + 0.04; y1 = axpos(2) + axpos(4) - 0.04; y2 = axpos(2) + 0.04;
annotation(f, 'arrow', [x x], [y1 y2]);
axO = axes('Position', [0 0 1 1], 'Color', 'none', 'XLim', [0 1], 'YLim', [0 1], 'Visible', 'off');
text(axO, x + 0.01, mean([y1 y2]), '-  \hspace{0.4cm}swimming distance\hspace{0.4cm} +', ...
    'Rotation', -90, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
exportgraphics(f, [figFolder 'cost_trajectories_co_optimization.pdf'], 'Resolution', 1200);

%% 2. NUMERICAL VALUES ____________________________________________________
% parameters: xi_1, xi_2, xi_4, xi_5, xi_6 (shape variations of SO2), a
outFile = [dataFolder 'C_fish_numerical_values.txt'];
fid = fopen(outFile, 'w');
out = @(varargin) cellfun(@(f) fprintf(f, varargin{:}), {1, fid}, 'UniformOutput', false);   % screen and file
out('Fish co-optimisation: kActu = %.0f, alpha = %.0f, initial amplitude a0 = 0.2 (nominal shape)\n', kActu, alphaActu);
out('w1    w2    | a*     | xi1     xi2     xi4     xi5     xi6     | L_energy  L_distance | steps | stop\n');
for i = 1:numel(w1List)
    o = outs{i}; p = o.pStar(:).';
    out('%.2f  %.2f  | %.3f  | %+.3f  %+.3f  %+.3f  %+.3f  %+.3f  | %7.1f  %9.1f   | %4d  | %s\n', ...
        w1List(i), 1 - w1List(i), p(end), p(1:end-1), X{i}(end), Y{i}(end), numel(X{i}) - 1, strtrim(o.exitMsg));
end
fclose(fid);
fprintf('\nWritten to %s\n', outFile);
