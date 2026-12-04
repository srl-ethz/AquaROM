% ------------------------------------------------------------------------
% B_beam_finite_difference.m
%
% Description: Verification of the PROM shape sensitivities of the clamped
% soft beam against central finite differences of the FOM, before using
% them in the beam shape optimisations, as B_appendix_finite_difference.m
% for the fish. Each section checks the gradient of one optimisation, for
% its load case and shape parameters (beam_shape_variations.m), at the
% nominal shape:
%   1. static sensitivity of the tip deflection, used by the lightest-beam
%      problems (~6 min):
%      - linear regime (B_beam_light_beam_linear.m): self-weight + 10 g
%        payload, xi_H and xi_W
%      - nonlinear regime (B_beam_light_beam_nonlinear.m): case 3
%        (self-weight + 102 g), xi_H, xi_W and the two tapers
%   2. trajectory sensitivity of the tip motion, used by the shape
%      identification (B_beam_shape_identification_dynamic.m): case 1, xi_H,
%      same time window and damping matrix (~15 min). Also compared with
%      central differences of PROMs rebuilt at the perturbed shapes.
% Each section is skipped if RUN is false or its results are saved (OVERWRITE = false).
% The figures and tables are made by B_beam_figures.m.
%
% Last modified: 04/12/2026, Mathieu Dubied, ETH Zurich
% ------------------------------------------------------------------------
clear;
close all;
clc
if ~isdeployed && usejava('desktop')
  cd(fileparts(matlab.desktop.editor.getActiveFilename));
end
dataFolder = 'Results/Data/B_beam/FiniteDifference/';
if ~exist(dataFolder, 'dir'), mkdir(dataFolder); end
% sections to run (false: not computed, saved results kept); OVERWRITE:
% recompute the sections to run that are already saved
RUN = struct('static', true, 'trajectory', true);
OVERWRITE = false;

P = beam_parameters();
nVM = 4;                        % vibration modes in the PROM basis
epsFD = 0.01;                   % central difference step on xi
xiNames = {'H', 'W', 'Ht', 'Wt'};   % height, width, height taper, width taper

%% 1. STATIC SENSITIVITY (LIGHTEST-BEAM PROBLEMS) _________________________
% load cases and shape parameters as in the optimisation scripts
payload = struct('name', 'payload', 'label', '10 g payload', 'tipMass', 0.010);
problems = struct('name', {'linear', 'nonlinear'}, 'load', {payload, P.cases(3)}, ...
    'active', {[1 2], [1 2 3 4]});
file = [dataFolder 'B_beam_FD_static.mat'];
if RUN.static && (~isfile(file) || OVERWRITE)
    static = struct();
    for ip = 1:numel(problems)
        pb = problems(ip);
        Pk = P; Pk.shape.active = pb.active;
        m = numel(pb.active);

        % PROM sensitivity
        [meshes, nodes, elements, sets] = beam_mesh(Pk);
        zDOF = 3*sets.trackNode;
        U = beam_shape_variations(nodes, Pk);
        PROM = build_ROM_beam(meshes, nodes, elements, Pk, nVM, U);
        RC = ROM_case_beam(PROM, meshes, nodes, sets, pb.load, Pk, 'undeformed');
        wPROM = PROM.V(zDOF, :)*RC.qStatic;
        dwPROM = PROM.V(zDOF, :)*static_sensitivity_ROM_beam(PROM, RC);

        % FOM, central differences
        wFOM = fom_static_w(Pk, zeros(m, 1), pb.load);
        dwFOM = zeros(1, m);
        for j = 1:m
            e = zeros(m, 1); e(j) = epsFD;
            dwFOM(j) = (fom_static_w(Pk, e, pb.load) - fom_static_w(Pk, -e, pb.load))/(2*epsFD);
        end

        static(ip).name = pb.name; static(ip).label = pb.load.label;
        static(ip).active = pb.active;
        static(ip).wPROM = wPROM; static(ip).dwPROM = dwPROM;
        static(ip).wFOM = wFOM;   static(ip).dwFOM = dwFOM;
        fprintf('%s (%s): w PROM %.3f / FOM %.3f mm\n', pb.name, pb.load.label, wPROM*1e3, wFOM*1e3);
        for j = 1:m
            fprintf('   dw/dxi_%s: PROM %.3f / FOM %.3f mm (%+.1f %%)\n', xiNames{pb.active(j)}, ...
                dwPROM(j)*1e3, dwFOM(j)*1e3, 100*(dwPROM(j)/dwFOM(j) - 1));
        end
    end
    save(file, 'static', 'epsFD', 'nVM', 'problems', 'P');
end

%% 2. TRAJECTORY SENSITIVITY (SHAPE IDENTIFICATION) _______________________
% settings as in B_beam_shape_identification_dynamic.m
ic = 1;                         % load case
active = 1;                     % shape parameters (xi_H)
h = 0.005;                      % time step [s]
tWin = 1.0;                     % time window after release [s]
dampState = 'static';           % state at which C is built
file = [dataFolder 'B_beam_FD_traj.mat'];
if RUN.trajectory && (~isfile(file) || OVERWRITE)
    Pk = P; Pk.shape.active = active;
    m = numel(active);
    [meshes, nodes, elements, sets] = beam_mesh(Pk);
    zDOF = 3*sets.trackNode;
    U = beam_shape_variations(nodes, Pk);

    % PROM sensitivity (sensitivity equations integrated with the motion)
    PROM = build_ROM_beam(meshes, nodes, elements, Pk, nVM, U);
    RC = ROM_case_beam(PROM, meshes, nodes, sets, P.cases(ic), Pk, dampState);
    RC.dCdxi = damping_shape_derivative_beam(PROM, RC, Pk, zeros(m, 1), dampState);
    TI = solve_EoMs_and_sensitivities_beam(PROM, RC, Pk, h, tWin);
    nT = size(TI.Solution.q, 2);
    traj.t = TI.Solution.time;
    traj.wPROM = PROM.V(zDOF, :)*TI.Solution.q;
    traj.dwPROM = reshape(PROM.V(zDOF, :)*reshape(TI.Solution.s, size(PROM.V, 2), []), [], nT);

    % central differences: FOM and PROMs rebuilt at the perturbed shapes
    traj.dwFOM = zeros(m, nT); traj.dwPROMFD = zeros(m, nT);
    for j = 1:m
        e = zeros(m, 1); e(j) = epsFD;
        traj.dwFOM(j, :) = (fom_traj_w(Pk, e, P.cases(ic), h, tWin, dampState) ...
            - fom_traj_w(Pk, -e, P.cases(ic), h, tWin, dampState))/(2*epsFD);
        traj.dwPROMFD(j, :) = (prom_traj_w(Pk, e, nVM, U, P.cases(ic), h, tWin, dampState) ...
            - prom_traj_w(Pk, -e, nVM, U, P.cases(ic), h, tWin, dampState))/(2*epsFD);
        relErr = @(a, ref) norm(a - ref)/norm(ref);
        fprintf(['Case %d, xi_%s: relative L2 difference | PROM sensitivity vs FOM %.3f, ' ...
            'vs rebuilt PROMs %.3f | rebuilt PROMs vs FOM %.3f\n'], ic, xiNames{active(j)}, ...
            relErr(traj.dwPROM(j, :), traj.dwFOM(j, :)), relErr(traj.dwPROM(j, :), traj.dwPROMFD(j, :)), ...
            relErr(traj.dwPROMFD(j, :), traj.dwFOM(j, :)));
    end
    traj.ic = ic; traj.active = active;
    save(file, 'traj', 'epsFD', 'nVM', 'h', 'tWin', 'dampState');
end

%% FUNCTIONS ______________________________________________________________
function w = fom_static_w(P, xi, caseStruct)
    % FOM static deflection of the tracked point for the shape xi
    [meshes, nodes, ~, sets] = beam_mesh(P, xi);
    A = build_FOM_beam(meshes, nodes, sets, caseStruct, P);
    u = static_FOM_beam(A);
    w = u(3*sets.trackNode);
end

function w = fom_traj_w(P, xi, caseStruct, h, tmax, dampState)
    % FOM tip trajectory of the tracked point for the shape xi
    [meshes, nodes, ~, sets] = beam_mesh(P, xi);
    A = build_FOM_beam(meshes, nodes, sets, caseStruct, P);
    if strcmp(dampState, 'static')
        A = build_FOM_beam(meshes, nodes, sets, caseStruct, P, static_FOM_beam(A));
    end
    TI = solve_EoMs_FOM_beam(A, h, tmax);
    w = TI.Solution.u(3*sets.trackNode, :);
end

function w = prom_traj_w(P, xi, nVM, U, caseStruct, h, tmax, dampState)
    % tip trajectory of the PROM rebuilt at the shape xi
    [meshes, nodes, elements, sets] = beam_mesh(P, xi);
    PROM = build_ROM_beam(meshes, nodes, elements, P, nVM, U);
    RC = ROM_case_beam(PROM, meshes, nodes, sets, caseStruct, P, dampState);
    TI = solve_EoMs_ROM_beam(RC, h, tmax);
    w = PROM.V(3*sets.trackNode, :)*TI.Solution.q;
end
