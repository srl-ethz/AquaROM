% build_ROM_beam
%
% Synthax:
% ROM = build_ROM_beam(meshes, nodes, elements, P, nVM, U, useMD, Vextra)
%
% Description: Offline part of the ROM / PROM of the clamped beam, common
% to all load cases (same pipeline as build_ROM_3D / build_PROM_3D of the
% fish). Reduced basis:
%   ROM:  V = orth([VM, MD])
%   PROM: V = orth([VM, MD, DS])
% (MD omitted if useMD = false; Vextra appended if given, diagnostic only)
% with VM the first nVM symmetric vibration modes (beam_symmetric_modes),
% MD their modal derivatives and DS the shape (defect) sensitivities for
% the shape variations U. The internal forces are given by the reduced
% polynomial stiffness tensors (DpROM.jl), evaluated here at the nominal
% shape (xi = 0). The case-dependent parts (hanging mass, loads, damping)
% are added by ROM_case_beam.m.
%
% INPUTS:
% (1) meshes:   meshes from beam_mesh.m
% (2) nodes:    node coordinates
% (3) elements: connectivity
% (4) P:        beam parameters (beam_parameters.m)
% (5) nVM:      number of vibration modes
% (6) U:        [optional] shape variations (PROM), [] or omitted: ROM
% (7) useMD:    [optional] include the modal derivatives (default true)
% (8) Vextra:   [optional] [nDOFs x k] extra vectors appended to the basis
%               (basis enrichment diagnostic, A_beam_model_variants.m)
%
% OUTPUTS:
% (1) ROM:      struct with fields
%               .V        [nDOFs x n] reduced basis (unconstrained)
%               .tensors  Q2, Q3, Q4, Q3t, Q4t (nominal shape)
%               .f0       natural frequencies of the VMs [Hz]
%               .time     time to build [s] (without the Julia warm-up, done on the
%                         first ROM / PROM build of the MATLAB session)
%               PROM only (shape sensitivities, at the current shape):
%               .T        DpROM tensors used by the first-order shape
%                         sensitivities (DpROM_dfdp.m), at xi = 0 of the
%                         current mesh (reduced_tensors_DpROM_first_order.m)
%               .dMdxi    [n x n x m] derivative of the reduced beam mass
%               .dfgdxi   [n x m] derivative of the reduced self-weight
%
% Last modified: 03/12/2026, Mathieu Dubied, ETH Zurich

function ROM = build_ROM_beam(meshes, nodes, elements, P, nVM, U, useMD, Vextra)

    if nargin < 6, U = []; end
    if nargin < 7, useMD = true; end
    if nargin < 8, Vextra = []; end
    USEJULIA = 1;
    FORMULATION = 'N1';         % as for the fish
    VOLUME = 1;

    A = Assembly(meshes.K);
    u0 = zeros(meshes.K.nDOFs, 1);

    % Julia warm-up, once per MATLAB session (ROM and PROM functions
    % separately): loading the packages and compiling are one-off costs of
    % the session, excluded from the build time. The sparse matrix
    % derivatives need all the elements (one assembly each), the tensors
    % are compiled on one element.
    persistent warm
    if isempty(warm), warm = struct('ROM', false, 'PROM', false); end
    e1 = elements(1, :);
    v2 = zeros(meshes.K.nDOFs, 2); v2(end-1:end, :) = eye(2);   % 2 columns: no singleton tensor dimensions
    if isempty(U) && ~warm.ROM
        stiffness_matrix_derivative(A, elements, v2(:, 1));
        reduced_tensors_ROM(A, e1, v2, USEJULIA);
        warm.ROM = true;
    elseif ~isempty(U) && ~warm.PROM
        stiffness_matrix_derivative(A, elements, v2(:, 1));
        stiffness_matrix_sensitivity(A, elements, U(:, 1), FORMULATION);
        reduced_tensors_DpROM_first_order(A, e1, v2, U, VOLUME, FORMULATION);
        warm.PROM = true;
    end

    tStart = tic;
    [A.DATA.K, ~] = A.tangent_stiffness_and_force(u0);
    A.DATA.M = Assembly(meshes.M).mass_matrix();

    % reduced basis _______________________________________________________
    [VM, ROM.f0] = beam_symmetric_modes(A, nodes, P, nVM);
    MD = [];
    if useMD, MD = modal_derivatives(A, elements, VM, USEJULIA); end
    DS = [];
    if ~isempty(U), DS = defect_sensitivities(A, elements, VM, U, FORMULATION); end
    V = orth([VM, MD, DS, Vextra]);

    % reduced stiffness tensors (nominal shape) ___________________________
    if isempty(U)
        T = reduced_tensors_ROM(A, elements, V, USEJULIA);
        ROM.tensors = struct('Q2', T.Q2, 'Q3', T.Q3, 'Q4', T.Q4, 'Q3t', T.Q3t, 'Q4t', T.Q4t);
    else
        T = reduced_tensors_DpROM_first_order(A, elements, V, U, VOLUME, FORMULATION);
        Q2 = T.Q2n; if iscell(Q2), Q2 = Q2{1}; end
        ROM.tensors = struct('Q2', double(Q2), 'Q3', T.Q3n{1}, 'Q4', T.Q4n{1}, ...
            'Q3t', T.Q3t, 'Q4t', T.Q4t);

        % shape derivatives of the mass and of the self-weight, with full
        % integration (meshes.M, see beam_mesh.m). The self-weight V'*M*g
        % is obtained with the basis [V, g], since g is not in span(V).
        gField = zeros(size(V, 1), 1); gField(3:3:end) = -P.mat.g;
        Mxi = DpromAssembly(meshes.M, U, [V, gField]).ParametricMass;
        n = size(V, 2); m = size(U, 2);
        ROM.dMdxi = zeros(n, n, m); ROM.dfgdxi = zeros(n, m);
        for j = 1:m
            ROM.dMdxi(:, :, j) = Mxi{j+1}(1:n, 1:n);
            ROM.dfgdxi(:, j) = Mxi{j+1}(1:n, n+1);
        end
        T.M = [{Mxi{1}(1:n, 1:n)}, arrayfun(@(j) Mxi{j+1}(1:n, 1:n), 1:m, 'UniformOutput', false)];
        ROM.T = T;
    end
    ROM.V = V;
    ROM.time = toc(tStart);
end
