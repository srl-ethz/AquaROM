% ------------------------------------------------------------------------
% A_beam_model_variants.m
%
% Description: Accuracy and computation time of the FOM, ROM and PROM of
% the clamped soft beam in other configurations than the nominal one of
% A_beam_FOM_PROM_real.m:
%   1. reduced basis: number of vibration modes, with / without modal
%      derivatives (mesh 20x4x5, the three cases, vs the FOM results of
%      A_beam_FOM_PROM_real.m)
%   2. mesh: number of elements (cases 1 and 3, FOM vs ROM vs PROM on the
%      same mesh)
%   3. number of shape parameters m of the PROM (m = 2: height and width,
%      m = 4: + tapers, beam_shape_variations.m): size, model building
%      time, simulation time with and without the shape sensitivities
% Times: model building (offline (P)ROM + case part, ROM.time + RC.time,
% per case) and simulation (time integration).
%   4. basis enrichment diagnostic (ROM, 20x4x5): which deformation is
%      missing in the loaded cases? Not a method: it uses FOM solutions.
%   5. build time versus the number of vibration modes and of shape
%      parameters (ROM: m = 0, PROM: m = 2, 4; 2, 4, 6 VMs with MDs, case
%      1): model building and static solution only, in one session, to
%      estimate the optimisation time (number of builds x build time)
% Each run is saved in its own file and skipped if the file exists, so
% meshes or longer simulations can be added later (e.g. overnight).
% Run A_beam_FOM_PROM_real.m first: its FOM results are the
% reference of sections 1 and 4. Tables and figures: A_beam_figures.m.
%
% Last modified: 10/12/2026, Mathieu Dubied, ETH Zurich
% ------------------------------------------------------------------------
clear;
close all;
clc
if ~isdeployed && usejava('desktop')
  cd(fileparts(matlab.desktop.editor.getActiveFilename));
end

RUN_BASIS = true;               % section 1 (~30 min)
RUN_MESH  = false;              % section 2 (hours, FOM on the fine meshes)
RUN_SHAPE = false;              % section 3 (~5 min)
RUN_ENRICH = false;              % section 4 (~5 min)
RUN_BUILD = true;               % section 5 (~30 min)
OVERWRITE = false;              % recompute runs that are already saved
dataFolder = 'Results/Data/A_beam/ModelVariants/';
if ~exist(dataFolder, 'dir'), mkdir(dataFolder); end

P = beam_parameters();
models = {'FOM', 'ROM', 'PROM'};
h = 0.005;                      % time step [s]
nrmse = @(w, wRef) 100*sqrt(mean((w - wRef).^2))/max(abs(wRef));
err = @(x, ref) 100*(x/ref - 1);
nCycles = 5;                    % cycles used for f (as A_beam_FOM_PROM_real.m)
S = load('Results/Data/A_beam/SimToReal/A_beam_FOM.mat');   % FOM, 20x4x5, from A_beam_FOM_PROM_real.m
FOM = S.data;
for ic = 1:numel(FOM)
    [~, FOM{ic}.f] = beam_damping_ratio(FOM{ic}.t, FOM{ic}.w, nCycles);
end

%% 1. REDUCED BASIS _______________________________________________________
nVMs = [1 2 3 4 6];
useMDs = [true false];
if RUN_BASIS
    [meshes, nodes, elements, sets] = beam_mesh(P);
    zDOF = 3*sets.trackNode;
    U = beam_shape_variations(nodes, P);
    for im = 2:3
        for iv = 1:numel(nVMs)
            for imd = 1:numel(useMDs)
                file = sprintf('%sbasis_%s_VM%d_MD%d.mat', dataFolder, models{im}, ...
                    nVMs(iv), useMDs(imd));
                if isfile(file) && ~OVERWRITE, continue, end
                if nVMs(iv) == 1 && ~useMDs(imd), continue, end   % 1 DOF ROM
                if im == 2, Uk = []; else, Uk = U; end
                ROM = build_ROM_beam(meshes, nodes, elements, P, nVMs(iv), Uk, useMDs(imd));
                out = struct('nDOFs', size(ROM.V, 2));
                for ic = 1:numel(P.cases)
                    RC = ROM_case_beam(ROM, meshes, nodes, sets, P.cases(ic), P);
                    out.timeBuild(ic) = ROM.time + RC.time;
                    out.timeStatic(ic) = RC.timeStatic;
                    tStart = tic;
                    TI = solve_EoMs_ROM_beam(RC, h, P.tEnd);
                    out.timeSolve(ic) = toc(tStart);
                    w = ROM.V(zDOF, :)*TI.Solution.q;
                    [~, f] = beam_damping_ratio(TI.Solution.time, w, nCycles);
                    out.errStatic(ic) = err(ROM.V(zDOF, :)*RC.qStatic, FOM{ic}.wStatic);
                    out.errF(ic) = err(f, FOM{ic}.f);
                    out.nrmse(ic) = nrmse(w, FOM{ic}.w);
                    % response of the tracked point, for the comparison
                    % with the measurements (A_beam_table.m)
                    out.wStatic(ic) = ROM.V(zDOF, :)*RC.qStatic;
                    out.f(ic) = f;
                    out.t{ic} = TI.Solution.time;
                    out.w{ic} = w;
                end
                S = struct('run', out); save(file, '-struct', 'S');   % stored as 'run'
            end
        end
    end
end

%% 2. MESH ________________________________________________________________
% [nx ny nz]; nz multiple of 5 keeps a node at the tracked point
meshList = [10 2 5; 20 4 5; 30 6 5; 30 6 10];       % add [40 8 10] later
casesMesh = [1 3];
tSimMesh = 0.5;                 % simulated time [s] (2.0 overnight)
nVM = 4;
if RUN_MESH
    for k = 1:size(meshList, 1)
        Pk = P;
        Pk.mesh.nx = meshList(k,1); Pk.mesh.ny = meshList(k,2); Pk.mesh.nz = meshList(k,3);
        [meshes, nodes, elements, sets] = beam_mesh(Pk);
        zDOF = 3*sets.trackNode;
        for im = 1:3
            ROM = [];
            for ic = casesMesh
                file = sprintf('%smesh_%dx%dx%d_case%d_%s_t%.1f.mat', dataFolder, ...
                    meshList(k,:), ic, models{im}, tSimMesh);
                if isfile(file) && ~OVERWRITE, continue, end
                out = struct('nElements', size(elements, 1), ...
                    'nDOFsFOM', numel(meshes.K.EBC.unconstrainedDOFs));
                if im == 1
                    tStart = tic;
                    A = build_FOM_beam(meshes, nodes, sets, Pk.cases(ic), Pk);
                    u = static_FOM_beam(A);
                    out.timeBuild = toc(tStart);
                    out.wStatic = u(zDOF);
                    tStart = tic;
                    TI = solve_EoMs_FOM_beam(A, h, tSimMesh);
                    out.timeSolve = toc(tStart);
                    out.w = TI.Solution.u(zDOF, :);
                else
                    if isempty(ROM)
                        if im == 2, Uk = []; else, Uk = beam_shape_variations(nodes, Pk); end
                        ROM = build_ROM_beam(meshes, nodes, elements, Pk, nVM, Uk);
                    end
                    RC = ROM_case_beam(ROM, meshes, nodes, sets, Pk.cases(ic), Pk);
                    out.timeBuild = ROM.time + RC.time;
                    out.wStatic = ROM.V(zDOF, :)*RC.qStatic;
                    tStart = tic;
                    TI = solve_EoMs_ROM_beam(RC, h, tSimMesh);
                    out.timeSolve = toc(tStart);
                    out.w = ROM.V(zDOF, :)*TI.Solution.q;
                    out.nDOFs = size(ROM.V, 2);
                end
                out.t = TI.Solution.time;
                S = struct('run', out); save(file, '-struct', 'S');   % stored as 'run'
                fprintf('mesh %dx%dx%d, case %d, %s: build %.1f s, solve %.1f s\n', ...
                    meshList(k,:), ic, models{im}, out.timeBuild, out.timeSolve);
            end
        end
    end
end

%% 3. NUMBER OF SHAPE PARAMETERS __________________________________________
% PROM (nVM = 4, with MDs, 20x4x5) at the nominal shape with m = 2 or 4
% shape parameters; m = 0 is the ROM. Simulation of the three cases with
% and without the shape sensitivities (as in the dynamic optimisation,
% B_beam_shape_identification_dynamic.m)
mList = [0 2 4];
if RUN_SHAPE
    [meshes, nodes, elements, sets] = beam_mesh(P);
    zDOF = 3*sets.trackNode;
    for k = 1:numel(mList)
        file = sprintf('%sshape_m%d.mat', dataFolder, mList(k));
        if isfile(file) && ~OVERWRITE, continue, end
        Pk = P; Pk.shape.active = 1:mList(k);
        U = [];
        if mList(k) > 0, U = beam_shape_variations(nodes, Pk); end
        ROM = build_ROM_beam(meshes, nodes, elements, Pk, nVM, U);
        out = struct('m', mList(k), 'nDOFs', size(ROM.V, 2));
        for ic = 1:numel(P.cases)
            RC = ROM_case_beam(ROM, meshes, nodes, sets, P.cases(ic), Pk);
            out.timeBuild(ic) = ROM.time + RC.time;
            tStart = tic;
            TI = solve_EoMs_ROM_beam(RC, h, P.tEnd);
            out.timeSolve(ic) = toc(tStart);
            w = ROM.V(zDOF, :)*TI.Solution.q;
            out.errStatic(ic) = err(ROM.V(zDOF, :)*RC.qStatic, FOM{ic}.wStatic);
            out.nrmse(ic) = nrmse(w, FOM{ic}.w);
            if mList(k) > 0
                tStart = tic;
                RC.dCdxi = damping_shape_derivative_beam(ROM, Pk, zeros(mList(k), 1));
                solve_EoMs_and_sensitivities_beam(ROM, RC, Pk, h, P.tEnd);
                out.timeSolveSens(ic) = toc(tStart);
            end
        end
        S = struct('run', out); save(file, '-struct', 'S');   % stored as 'run'
        fprintf('m = %d: %d DOFs, build %.1f s\n', mList(k), out.nDOFs, mean(out.timeBuild));
    end
end

%% 4. BASIS ENRICHMENT DIAGNOSTIC ________________________________________
% ROM (nVM = 4, with MDs) enriched with
%   'tip':    linear static response to the hanging weight, K\f_tip (local
%             deformation under the loaded edge?)
%   'static': FOM nonlinear static solutions of cases 2 and 3 (large
%             deflection content?)
% Note: with the case 3 static solution alone, the ROM static solver
% (load stepping from 0) converges to a spurious equilibrium (-26.03 mm),
% although the FOM solution is an equilibrium of the ROM too (residual
% 1e-11): one large-amplitude shape adds equilibria to the reduced SVK
% model. With the case 2 solution also included, the load path reaches the
% right one.
enrichNames = {'none', 'tip', 'static'};
enrichDone = all(cellfun(@(e) isfile(sprintf('%senrich_%s.mat', dataFolder, e)), enrichNames));
if RUN_ENRICH && (~enrichDone || OVERWRITE)
    [meshes, nodes, elements, sets] = beam_mesh(P);
    zDOF = 3*sets.trackNode;
    A = build_FOM_beam(meshes, nodes, sets, P.cases(1), P);
    nDOFs = size(A.DATA.K, 1);
    [fTip, ~] = beam_loads(sparse(nDOFs, nDOFs), nodes, sets, 1, 1);   % unit weight
    uTip = A.unconstrain_vector(A.constrain_matrix(A.DATA.K) \ A.constrain_vector(fTip));
    uStatic = zeros(nDOFs, 2);
    for ic = 2:3
        uStatic(:, ic-1) = static_FOM_beam(build_FOM_beam(meshes, nodes, sets, P.cases(ic), P));
    end
    extras = {[], uTip, uStatic};
    for ie = 1:numel(enrichNames)
        file = sprintf('%senrich_%s.mat', dataFolder, enrichNames{ie});
        if isfile(file) && ~OVERWRITE, continue, end
        ROM = build_ROM_beam(meshes, nodes, elements, P, 4, [], true, extras{ie});
        out = struct('nDOFs', size(ROM.V, 2));
        for ic = 1:numel(P.cases)
            RC = ROM_case_beam(ROM, meshes, nodes, sets, P.cases(ic), P);
            TI = solve_EoMs_ROM_beam(RC, h, P.tEnd);
            w = ROM.V(zDOF, :)*TI.Solution.q;
            [~, f] = beam_damping_ratio(TI.Solution.time, w, nCycles);
            out.errStatic(ic) = err(ROM.V(zDOF, :)*RC.qStatic, FOM{ic}.wStatic);
            out.errF(ic) = err(f, FOM{ic}.f);
            out.nrmse(ic) = nrmse(w, FOM{ic}.w);
        end
        S = struct('run', out); save(file, '-struct', 'S');   % stored as 'run'
    end
end
%% 5. BUILD TIME VERSUS VMS AND SHAPE PARAMETERS __________________________
% ROM (m = 0) and PROM (m = 2: height and width, m = 4: + tapers) with
% nVM vibration modes and their MDs, case 1: building time (offline (P)ROM
% + case part) and static solution time
nVMsBuild = [2 4 6];
mBuild = [0 2 4];
if RUN_BUILD
    [meshes, nodes, elements, sets] = beam_mesh(P);
    for iv = 1:numel(nVMsBuild)
        for k = 1:numel(mBuild)
            file = sprintf('%sbuild_VM%d_m%d.mat', dataFolder, nVMsBuild(iv), mBuild(k));
            if isfile(file) && ~OVERWRITE, continue, end
            Pk = P; Pk.shape.active = 1:mBuild(k);
            U = [];
            if mBuild(k) > 0, U = beam_shape_variations(nodes, Pk); end
            ROM = build_ROM_beam(meshes, nodes, elements, Pk, nVMsBuild(iv), U, true);
            RC = ROM_case_beam(ROM, meshes, nodes, sets, P.cases(1), Pk);
            out = struct('nVM', nVMsBuild(iv), 'm', mBuild(k), 'nDOFs', size(ROM.V, 2), ...
                'timeBuild', ROM.time + RC.time, 'timeStatic', RC.timeStatic);
            S = struct('run', out); save(file, '-struct', 'S');   % stored as 'run'
            fprintf('%d VMs, m = %d: %d DOFs, build %.1f s, static %.3f s\n', out.nVM, out.m, ...
                out.nDOFs, out.timeBuild, out.timeStatic);
        end
    end
end

save([dataFolder 'settings.mat'], 'nVMs', 'useMDs', 'meshList', 'casesMesh', ...
    'tSimMesh', 'mList', 'enrichNames', 'models', 'nVMsBuild', 'mBuild');
