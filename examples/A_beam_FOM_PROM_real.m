% ------------------------------------------------------------------------
% A_beam_FOM_PROM_real.m
%
% Description: Sim-to-real comparison on the clamped soft beam (Dubied et
% al., RA-L 2022): measured tip response (motion capture) vs COMSOL (statics,
% Dubied et al. 2022), FOM, ROM and PROM (nominal shape), for the three release
% cases. The PROM depends on its shape parameters: it is built with m = 2
% (height, width) and m = 4 (+ tapers, beam_shape_variations.m).
% Published material parameters, see src/Beam/beam_parameters.m;
% their Young's modulus (COMSOL, static deflection of case 3) is
% cross-checked by re-identifying it with the FOM.
% The constant Rayleigh damping matrix C = alpha*M + beta*Kshear is built
% either in the undeformed configuration or at the static equilibrium of
% each case (of each model). All results are saved; the figures and tables
% are made by A_beam_figures.m.
%
% Last modified: 03/12/2026, Mathieu Dubied, ETH Zurich
% ------------------------------------------------------------------------
clear;
close all;
clc
if(~isdeployed)
  cd(fileparts(matlab.desktop.editor.getActiveFilename));
end

% models to (re)compute; false: load the saved results (E: ~1 min, FOM:
% ~40 min per damping state, ROM and PROM: a few minutes)
RUN = struct('E', false, 'FOM', false, 'ROM', true, 'PROM_m2', true, 'PROM_m4', true);
dampingStates = {'undeformed', 'static'};    % state at which C is built
nVM = 4;                        % vibration modes in the (P)ROM basis
dataFolder = 'Results/Data/A_beam/SimToReal/';
if ~exist(dataFolder, 'dir'), mkdir(dataFolder); end

P = beam_parameters();
models = {'FOM', 'ROM', 'PROM_m2', 'PROM_m4'};
mShape = [NaN 0 2 4];           % number of shape parameters of each (P)ROM
nModels = numel(models);
nCases = numel(P.cases);
nDamp = numel(dampingStates);
h = 0.005;                      % time step [s]
tSim = P.tEnd;                  % simulated time after release [s]
nCycles = 5;                    % cycles used for f and the damping ratio

%% 1. MEASUREMENTS ________________________________________________________
meas = cell(1, nCases);
for ic = 1:nCases
    meas{ic} = beam_measurement(P.cases(ic), P);
    [meas{ic}.zeta, meas{ic}.f] = beam_damping_ratio(meas{ic}.t, meas{ic}.w, nCycles);
end

%% 2. YOUNG'S MODULUS CROSS-CHECK ________________________________________
% E re-identified with the FOM on the static deflection of case 3, as done
% with COMSOL in Dubied et al. 2022: fixed-point iteration E <- E*w_FOM/w_meas
% (deflection ~ 1/E), starting from the published value
if RUN.E
    ic = 3;
    E = P.mat.E;
    for it = 1:6
        Pk = P; Pk.mat.E = E;
        [meshesE, nodesE, ~, setsE] = beam_mesh(Pk);    % E enters via the material
        A = build_FOM_beam(meshesE, nodesE, setsE, Pk.cases(ic), Pk);
        u = static_FOM_beam(A);
        ratio = u(3*setsE.trackNode)/meas{ic}.wStatic;
        if abs(ratio - 1) < 1e-3, break; end
        E = E*ratio;
    end
    E_FOM = E;
    save([dataFolder 'A_beam_E_fit.mat'], 'E_FOM');
else
    load([dataFolder 'A_beam_E_fit.mat'], 'E_FOM');
end
fprintf('E: FOM %.0f Pa, published (COMSOL) %.0f Pa (%+.1f%%)\n', E_FOM, P.mat.E, ...
    100*(E_FOM/P.mat.E - 1));

%% 3. FOM, ROM AND PROM ___________________________________________________
% res.(model){id, ic}: tip response of the tracked point (wStatic, t, w),
% timeBuild (model construction, incl. offline (P)ROM), timeSolve (time
% integration). One file per model and damping state. zeta and f are
% computed below, also for the loaded results.
[meshes, nodes, elements, sets] = beam_mesh(P);
zDOF = 3*sets.trackNode;
res = struct();
for im = 1:nModels
    model = models{im};
    if ~RUN.(model)
        for id = 1:nDamp
            S = load([dataFolder 'A_beam_' model '_C_' dampingStates{id} '.mat']);
            fn = fieldnames(S);
            res.(model)(id, :) = S.(fn{1});
        end
        continue
    end

    % offline (P)ROM, common to all cases and damping states
    if mShape(im) >= 0
        Pk = P; Pk.shape.active = 1:mShape(im);
        U = [];
        if mShape(im) > 0, U = beam_shape_variations(nodes, Pk); end
        ROM = build_ROM_beam(meshes, nodes, elements, Pk, nVM, U);
    end

    for id = 1:nDamp
        for ic = 1:nCases
            r = struct();
            if strcmp(model, 'FOM')
                tStart = tic;
                A = build_FOM_beam(meshes, nodes, sets, P.cases(ic), P);
                u = static_FOM_beam(A);
                if strcmp(dampingStates{id}, 'static')
                    A = build_FOM_beam(meshes, nodes, sets, P.cases(ic), P, u);
                end
                r.timeBuild = toc(tStart);
                r.wStatic = u(zDOF);
                tStart = tic;
                TI = solve_EoMs_FOM_beam(A, h, tSim);
                r.timeSolve = toc(tStart);
                r.w = TI.Solution.u(zDOF, :);
            else
                RC = ROM_case_beam(ROM, meshes, nodes, sets, P.cases(ic), P, dampingStates{id});
                r.timeBuild = ROM.time + RC.time;
                r.wStatic = ROM.V(zDOF, :)*RC.qStatic;
                tStart = tic;
                TI = solve_EoMs_ROM_beam(RC, h, tSim);
                r.timeSolve = toc(tStart);
                r.w = ROM.V(zDOF, :)*TI.Solution.q;
                r.nDOFs = size(ROM.V, 2);
            end
            r.t = TI.Solution.time;
            res.(model){id, ic} = r;
        end
        data = res.(model)(id, :);
        save([dataFolder 'A_beam_' model '_C_' dampingStates{id} '.mat'], 'data');
    end
end

% f and zeta of every response (computed or loaded), same extraction as
% for the measurements
for im = 1:nModels
    for id = 1:nDamp
        for ic = 1:nCases
            r = res.(models{im}){id, ic};
            [r.zeta, r.f] = beam_damping_ratio(r.t, r.w, nCycles);
            res.(models{im}){id, ic} = r;
        end
    end
end
save([dataFolder 'A_beam_FOM_PROM_real.mat'], 'meas', 'res', 'models', ...
    'mShape', 'dampingStates', 'P', 'nVM', 'nCycles', 'E_FOM');
