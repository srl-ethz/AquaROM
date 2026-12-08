% ------------------------------------------------------------------------
% A_beam_table.m
%
% Description: LaTeX table of the clamped soft beam models for the paper:
% accuracy with respect to the measurements and computational cost, load
% cases 1/2/3, from the saved results of
%   A_beam_FOM_PROM_real.m:  measurements and FOM
%   A_beam_model_variants.m: ROMs and PROMs (m = 2) with different reduced
%                            bases (section 1)
% Static error: tip deflection relative to the measured one. NRMSE: RMS
% difference between the simulated and measured tip trajectories after
% release (model interpolated at the measured samples), relative to the
% largest measured deflection. The table is printed and written to
% Results/Tables/A_beam_models.tex.
%
% Last modified: 07/12/2026, Mathieu Dubied, ETH Zurich
% ------------------------------------------------------------------------
clear;
close all;
clc
if ~isdeployed && usejava('desktop')
  cd(fileparts(matlab.desktop.editor.getActiveFilename));
end
dataFolder = 'Results/Data/A_beam/';
tableFolder = 'Results/Tables/';
if ~exist(tableFolder, 'dir'), mkdir(tableFolder); end

% reduced models: model, VMs, MDs, file of A_beam_model_variants.m (section 1)
rows = {'ROM',  '2', '\ding{55}', 'basis_ROM_VM2_MD0'
        'ROM',  '4', '\ding{55}', 'basis_ROM_VM4_MD0'
        'ROM',  '2', '\ding{51}', 'basis_ROM_VM2_MD1'
        'PROM', '2', '\ding{51}', 'basis_PROM_VM2_MD1'
        'ROM',  '4', '\ding{51}', 'basis_ROM_VM4_MD1'
        'PROM', '4', '\ding{51}', 'basis_PROM_VM4_MD1'};

%% MEASUREMENTS AND FOM ___________________________________________________
load([dataFolder 'SimToReal/A_beam_FOM_PROM_real.mat'], 'meas', 'res', 'P');
nCases = numel(P.cases);
meshes = beam_mesh(P);
nFOM = numel(meshes.K.EBC.unconstrainedDOFs);
F = res.FOM;
timeStaticFOM = [];
if isfield(F{1}, 'timeStatic'), timeStaticFOM = cellfun(@(r) r.timeStatic, F); end
lines = {table_row('FOM & -- & --', nFOM, cellfun(@(r) r.wStatic, F), cellfun(@(r) {r.t}, F), ...
    cellfun(@(r) {r.w}, F), cellfun(@(r) r.timeBuild, F), timeStaticFOM, ...
    cellfun(@(r) r.timeSolve, F), meas)};

%% REDUCED MODELS _________________________________________________________
for k = 1:size(rows, 1)
    S = load([dataFolder 'ModelVariants/' rows{k, 4} '.mat'], 'run');
    o = S.run;
    timeStatic = [];
    if isfield(o, 'timeStatic'), timeStatic = o.timeStatic; end
    lines{end+1} = table_row(strjoin(rows(k, 1:3), ' & '), o.nDOFs, o.wStatic, o.t, o.w, ...
        o.timeBuild, timeStatic, o.timeSolve, meas); %#ok<SAGROW>
end

%% LATEX __________________________________________________________________
tex = [{'\begin{table}[tbp]'
    '    \centering'
    ['    \caption{Clamped beam: accuracy with respect to the measurements and computational cost ' ...
     'of the models for load cases 1/2/3. Static error: tip deflection relative to the measured one. ' ...
     'NRMSE: root-mean-square error of the tip trajectory normalised by the maximum measured deflection, ' ...
     '$\sqrt{\frac{1}{N}\sum_{k=1}^{N}(w_k-w_k^\mathrm{meas})^2}\,/\max_k|w_k^\mathrm{meas}|$. ' ...
     'Time: model building/static solution/dynamic simulation.}']
    '    \label{tab:beam_models}'
    '    \scriptsize'
    '    \setlength{\tabcolsep}{2.5pt}'
    '    \begin{tabular}{lccrccc}'
    '        \toprule'
    '        Model & VMs & MDs & $n$ & Static err. [\%] & NRMSE [\%] & Time [\si{s}] \\'
    '        \midrule'}; lines(:)
    {'        \bottomrule'
    '    \end{tabular}'
    '\end{table}'}];
fid = fopen([tableFolder 'A_beam_models.tex'], 'w');
fprintf(fid, '%s\n', tex{:});
fclose(fid);
fprintf('%s\n', tex{:});

%% FUNCTIONS ______________________________________________________________
function s = table_row(label, n, wStatic, t, w, timeBuild, timeStatic, timeSolve, meas)
    % one row: static error and NRMSE vs the measurements, mean times of
    % the model building, static solution ('--' if not stored) and time
    % integration
    nCases = numel(meas);
    errStatic = zeros(1, nCases); nrmse = zeros(1, nCases);
    for ic = 1:nCases
        m = meas{ic};
        errStatic(ic) = 100*(wStatic(ic)/m.wStatic - 1);
        keep = m.t >= 0 & m.t <= t{ic}(end);
        wModel = interp1(t{ic}, w{ic}, m.t(keep));
        wMeas = m.w(keep);
        nrmse(ic) = 100*sqrt(mean((wModel(:) - wMeas(:)).^2))/max(abs(wMeas));
    end
    if isempty(timeStatic), tStatic = '--'; else, tStatic = time_str(mean(timeStatic)); end
    s = sprintf('        %s & %d & %s & %s & %s\\,/\\,%s\\,/\\,%s \\\\', label, n, triple(errStatic, true), ...
        triple(nrmse, false), time_str(mean(timeBuild)), tStatic, time_str(mean(timeSolve)));
end

function s = time_str(x)
    % time [s]: 3 decimals below 0.01 s, 2 below 0.1 s, 1 below 10 s,
    % rounded above
    if x < 0.01, s = sprintf('%.3f', x);
    elseif x < 0.1, s = sprintf('%.2f', x);
    else, s = num(x);
    end
end

function s = num(x)
    % number with 1 decimal below 10, rounded above
    if abs(x) < 10, s = sprintf('%.1f', x); else, s = sprintf('%.0f', x); end
end

function s = triple(x, signed)
    % three values (load cases 1/2/3) separated by slashes, signed values
    % in math mode (0.0 without sign)
    c = cell(1, numel(x));
    for i = 1:numel(x)
        v = num(x(i));
        if signed
            if str2double(v) == 0, v = '0.0';
            elseif x(i) > 0, v = ['+' v];
            end
            v = ['$' v '$'];
        end
        c{i} = v;
    end
    s = strjoin(c, '\\,/\\,');
end
