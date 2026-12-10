% ------------------------------------------------------------------------
% B_beam_numerical_values.m
%
% Description: Numerical values of the clamped-beam shape optimisation
% reported in the paper, read from the saved results (no computation):
%   1. lightest beam, linear regime (B_beam_light_beam_linear.m): nominal
%      deflection and limit, beam theory optima, FOM grid optimum, PROM,
%      ROM finite differences (FD) and Nelder-Mead (NM) from the three
%      initial designs (final design, area, FOM deflection ratio, number
%      of iterations, model builds, time)
%   2. lightest beam, nonlinear regime (B_beam_light_beam_nonlinear.m, m = 2)
%   3. static sensitivities vs FOM central differences
%      (B_beam_finite_difference.m)
%   4. shape identification (B_beam_shape_identification_dynamic.m)
%   5. build time vs number of VMs and shape parameters
%      (A_beam_model_variants.m, section 5)
% Results with nVM vibration modes in the reduced bases (file suffix
% _VM<nVM>). The values are printed and written to
% Results/Data/B_beam/B_beam_numerical_values<suffix>.txt.
%
% Last modified: 08/12/2026, Mathieu Dubied, ETH Zurich
% ------------------------------------------------------------------------
clear;
close all;
clc
if ~isdeployed && usejava('desktop')
  cd(fileparts(matlab.desktop.editor.getActiveFilename));
end
dataFolder = 'Results/Data/B_beam/';
nVM = 2;                        % vibration modes of the reduced bases (2 or 4)
tag = sprintf('_VM%d', nVM);
outFile = [dataFolder 'B_beam_numerical_values' tag '.txt'];
fid = fopen(outFile, 'w');
out = @(varargin) cellfun(@(f) fprintf(f, varargin{:}), {1, fid}, 'UniformOutput', false);   % screen and file
methNames = {'PROM', 'ROM FD', 'ROM NM'};
out('Clamped beam, shape optimisation: numerical values (%d VMs in the reduced bases)\n', nVM);

%% 1. LIGHTEST BEAM, LINEAR REGIME ________________________________________
file = [dataFolder 'LightBeamLinear/B_beam_light_beam_linear' tag '.mat'];
if isfile(file)
    L = load(file);
    out('\n=== 1. Lightest beam, linear regime (%s) ===\n', L.payload.label);
    out('Nominal tip deflection: FOM %.3f mm (linear FOM %.3f mm, %+.2f %%), PROM %.3f mm (%+.2f %% vs FOM)\n', ...
        L.delta0*1e3, L.delta0Lin*1e3, 100*(L.delta0/L.delta0Lin - 1), L.delta0PROM*1e3, ...
        100*(L.delta0PROM/L.delta0 - 1));
    out('Deflection limit: %.1f x nominal (PROM: %.3f mm)\n', L.deflectionFactor, L.deltaMax*1e3);
    out('Optimiser: gamma %g, barrier weights 1/%g (bounds) and 1/%g (deflection), delta %g, rebuild every %d iterations, parameter criterion %g\n', ...
        L.opt.gStepSize, L.opt.muBound, L.opt.muDelta, L.opt.rebuildThreshold, L.opt.nRebuild, L.opt.convCrit);
    out('Euler-Bernoulli optimum: xi = [%+.3f %+.3f], area %.3f\n', L.xiEB, prod(1 + L.xiEB));
    out('Timoshenko optimum: xi = [%+.3f %+.3f], area %.3f, FOM delta/delta0 %.3f (%+.1f %% vs limit)\n', ...
        L.xiT, prod(1 + L.xiT), L.deltaFOM_T/L.delta0, 100*(L.deltaFOM_T/L.delta0/L.deflectionFactor - 1));
    g = L.gridFOM;
    out('FOM grid (%d x %d, %d FOM solves, %.0f s): best point [%+.3f %+.3f], area %.3f | interpolated [%+.3f %+.3f], area %.3f\n', ...
        numel(g.grid1), numel(g.grid2), g.nBuild, g.time, g.xiStar, g.areaStar, g.xiInterp, g.areaInterp);
    res = {L.runs, L.others.FD, L.others.NM};
    print_runs(out, res, L.xi0s, L.delta0, methNames, g.areaInterp);
end

%% 2. LIGHTEST BEAM, NONLINEAR REGIME (m = 2) _____________________________
folderN = [dataFolder 'LightBeamNonlinear/'];
fileN = @(meth, r) sprintf('%sB_beam_light_beam_nonlinear_m2_%s%s%s.mat', folderN, meth, ...
    repmat(sprintf('_start%d', r), 1, r > 1), tag);
if isfile(fileN('PROM', 1))
    N = load([folderN 'B_beam_light_beam_nonlinear_nominal' tag '.mat']);
    out('\n=== 2. Lightest beam, nonlinear regime (%s, m = 2) ===\n', N.load3.label);
    out('Nominal tip deflection: FOM %.3f mm, ROM %.3f mm (%+.2f %% vs FOM)\n', N.delta0*1e3, ...
        N.delta0ROM*1e3, 100*(N.delta0ROM/N.delta0 - 1));
    S = load(fileN('PROM', 1), 'res');
    out('PROM nominal deflection %.3f mm (%+.2f %% vs FOM), limit %.3f mm\n', S.res.delta0Model*1e3, ...
        100*(S.res.delta0Model/N.delta0 - 1), S.res.deltaMax*1e3);
    G = load([folderN 'B_beam_light_beam_nonlinear_m2_FOMgrid.mat'], 'res'); g = G.res;
    out('FOM grid (%d x %d, %d FOM solves, %.0f s): best point [%+.3f %+.3f], area %.3f | interpolated [%+.3f %+.3f], area %.3f\n', ...
        numel(g.grid1), numel(g.grid2), g.nBuild, g.time, g.xiStar, g.areaStar, g.xiInterp, g.areaInterp);
    meths = {'PROM', 'FD', 'NM'};
    nS = 3; res = cell(1, 3); xi0s = zeros(2, nS);
    for im = 1:3
        res{im} = cell(1, nS);
        for r = 1:nS
            if ~isfile(fileN(meths{im}, r)), continue, end
            S = load(fileN(meths{im}, r), 'res'); res{im}{r} = S.res; xi0s(:, r) = S.res.xi0;
        end
    end
    print_runs(out, res, xi0s, N.delta0, methNames, g.areaInterp);
end

%% 3. STATIC SENSITIVITIES VS FOM CENTRAL DIFFERENCES _____________________
file = [dataFolder 'FiniteDifference/B_beam_FD_static' tag '.mat'];
if isfile(file)
    S = load(file, 'static', 'epsFD');
    xiNames = {'H', 'W', 'Ht', 'Wt'};
    out('\n=== 3. Static sensitivity dw/dxi of the tip, PROM vs FOM central differences (eps = %.2f) ===\n', S.epsFD);
    for ip = 1:numel(S.static)
        st = S.static(ip);
        out('%s (%s, m = %d): w PROM %.3f / FOM %.3f mm (%+.1f %%)\n', st.name, st.label, ...
            numel(st.active), abs(st.wPROM)*1e3, abs(st.wFOM)*1e3, 100*(st.wPROM/st.wFOM - 1));
        for j = 1:numel(st.active)
            out('   dw/dxi_%-2s: PROM %8.3f / FOM %8.3f mm (%+.1f %%)\n', xiNames{st.active(j)}, ...
                st.dwPROM(j)*1e3, st.dwFOM(j)*1e3, 100*(st.dwPROM(j)/st.dwFOM(j) - 1));
        end
        out('   gradient: PROM %s mm, FOM %s mm, relative error |PROM - FOM|/|FOM| = %.1f %%, angle %.1f deg\n', ...
            mat2str(st.dwPROM*1e3, 4), mat2str(st.dwFOM*1e3, 4), ...
            100*norm(st.dwPROM - st.dwFOM)/norm(st.dwFOM), ...
            acosd(min(1, dot(st.dwPROM, st.dwFOM)/(norm(st.dwPROM)*norm(st.dwFOM)))));
    end
end

%% 4. SHAPE IDENTIFICATION ________________________________________________
files = dir([dataFolder 'ShapeIdentification/B_beam_shape_identification_case*.mat']);
if ~isempty(files)
    out('\n=== 4. Shape identification from the tip motion ===\n');
    for k = 1:numel(files)
        fileP = fullfile(files(k).folder, files(k).name);
        D = load(fileP);
        prt = @(name, r) out('Case %d | %-4s | xi %s (hidden %s) | %d iterations, %d builds, %.0f s\n', ...
            D.ic, name, mat2str(r.xiStar.', 3), mat2str(D.xiStar.', 3), r.nIt, r.nBuild, r.time);
        prt('PROM', D.id);
        fileFD = strrep(fileP, 'identification_case', 'identification_FD_case');
        if isfile(fileFD), S = load(fileFD, 'idFD'); prt('FD', S.idFD); end
        fileScan = strrep(fileP, 'identification_case', 'identification_scan_case');
        if isfile(fileScan)
            S = load(fileScan, 'scan'); [~, kMin] = min(S.scan.J);
            out('Case %d | scan | minimum at %+.3f | %d builds, %.0f s\n', D.ic, S.scan.xi(kMin), ...
                numel(S.scan.xi), S.scan.time);
        end
    end
end
%% 5. BUILD TIME VERSUS VMS AND SHAPE PARAMETERS __________________________
% build files of A_beam_model_variants.m (section 5); a central finite-
% difference gradient needs 2m+1 ROM builds against one PROM build
folderB = [dataFolder(1:end-7) 'A_beam/ModelVariants/'];
nVMsBuild = [2 4 6]; mBuild = [0 2 4];
if isfile(sprintf('%sbuild_VM%d_m%d.mat', folderB, nVMsBuild(1), mBuild(1)))
    out('\n=== 5. Build time vs number of VMs (with MDs) and shape parameters m (case 1) ===\n');
    out('VMs | m | DOFs | build [s] | static [s] | 1 PROM build / (2m+1) ROM builds\n');
    for iv = 1:numel(nVMsBuild)
        tROM = NaN;
        for k = 1:numel(mBuild)
            fileB = sprintf('%sbuild_VM%d_m%d.mat', folderB, nVMsBuild(iv), mBuild(k));
            if ~isfile(fileB), continue, end
            S = load(fileB, 'run'); r = S.run;
            if r.m == 0
                tROM = r.timeBuild;
                out('%3d | %d | %4d | %9.1f | %10.3f | -\n', r.nVM, r.m, r.nDOFs, r.timeBuild, r.timeStatic);
            else
                out('%3d | %d | %4d | %9.1f | %10.3f | %.2f\n', r.nVM, r.m, r.nDOFs, r.timeBuild, ...
                    r.timeStatic, r.timeBuild/((2*r.m + 1)*tROM));
            end
        end
    end
end
fclose(fid);
fprintf('\nWritten to %s\n', outFile);

%% FUNCTIONS ______________________________________________________________
function print_runs(out, res, xi0s, delta0, methNames, areaRef)
    % one line per method and initial design, the range over the initial
    % designs (builds, time), and the builds and time of each method
    % relative to the PROM from the same initial design
    out('method | initial design | xi* | area (vs FOM grid optimum) | FOM delta/delta0 | iterations | builds | time [s]\n');
    B = nan(numel(res), numel(res{1})); T = B;
    for im = 1:numel(res)
        nb = []; tt = [];
        for r = 1:numel(res{im})
            o = res{im}{r};
            if isempty(o), continue, end
            a = prod(1 + o.xiStar);
            if isfield(o, 'nIt'), nIt = sprintf('%d', o.nIt); else, nIt = sprintf('%d evals', numel(o.LEval)); end
            if isfield(o, 'nBuild'), b = o.nBuild; else, b = o.nModel; end
            out('%-6s | [%+.2f %+.2f] | [%+.3f %+.3f] | %.3f (%+.1f %%) | %.3f | %s | %d | %.0f\n', methNames{im}, ...
                xi0s(:, r), o.xiStar, a, 100*(a/areaRef - 1), o.deltaFOM/delta0, nIt, b, o.time);
            nb(end+1) = b; tt(end+1) = o.time; %#ok<AGROW>
            B(im, r) = b; T(im, r) = o.time;
        end
        if ~isempty(nb)
            out('%-6s | range over the initial designs: %d-%d builds, %.0f-%.0f s\n', methNames{im}, ...
                min(nb), max(nb), min(tt), max(tt));
        end
    end
    for im = 2:numel(res)
        rb = B(im, :)./B(1, :); rt = T(im, :)./T(1, :);
        out('%-6s / PROM, same initial design: builds x%.1f-%.1f, time x%.1f-%.1f (mean x%.1f)\n', ...
            methNames{im}, min(rb), max(rb), min(rt), max(rt), mean(rt, 'omitnan'));
    end
end
