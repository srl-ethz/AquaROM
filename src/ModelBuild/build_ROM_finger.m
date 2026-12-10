% build_ROM_finger
%
% Synthax:
% ROM = build_ROM_finger(meshes, nodes, elements, sets, P, muscle, nVM, U, parametric)
%
% Description: ROM / PROM of the soft finger (finger_parameters.m): the
% ROM / PROM of the clamped beam (build_ROM_beam.m, VM + MD (+ DS)) with
% the reduced muscle actuation and the reduced tip force:
%       b1 = V'*B1,  B2 = V'*B2*V        (compute_actuation_tensors_FOM.m)
%       ft = V'*ft_full                  (tip force of 1 N, finger_loads.m)
% PROM: shape derivatives of the actuation tensors at the current shape,
% from central differences of the FOM actuation tensors on the meshes
% moved by +-epsFD*U(:, j), projected on the (fixed) basis V. With
% parametric = false, the shape sensitivities (DS) are only added to the
% basis (ROM with the basis of the PROM, without the shape derivatives).
%
% INPUTS:
% (1) meshes:   meshes from beam_mesh.m
% (2) nodes:    node coordinates
% (3) elements: connectivity
% (4) sets:     node sets from beam_mesh.m
% (5) P:        finger parameters (finger_parameters.m)
% (6) muscle:   [nEl x 1] logical, muscle elements (finger_parameters.m)
% (7) nVM:      number of vibration modes
% (8) U:        [optional] shape variations (PROM), [] or omitted: ROM
% (9) parametric: [optional] with U: PROM (true, default) or ROM with the
%               basis of the PROM (false)
%
% OUTPUTS:
% (1) ROM:      ROM / PROM of build_ROM_beam.m with the additional fields
%               .actu     reduced actuation tensors (.B1 [n x 1], .B2 [n x n]),
%                         PROM: and their shape derivatives (.dB1 [n x m],
%                         .dB2 [n x n x m])
%               .ft       [n x 1] reduced tip force of 1 N
%               .time     time to build [s], actuation and tip force included
%
% Last modified: 08/12/2026, Mathieu Dubied, ETH Zurich

function ROM = build_ROM_finger(meshes, nodes, elements, sets, P, muscle, nVM, U, parametric)

    if nargin < 8, U = []; end
    if nargin < 9, parametric = true; end

    tStart = tic;
    A = Assembly(meshes.K);
    actu = compute_actuation_tensors_FOM(A, muscle, P.finger.direction);
    Vextra = [];
    if ~isempty(U) && ~parametric       % DS in the basis, no shape derivatives
        [A.DATA.K, ~] = A.tangent_stiffness_and_force(zeros(meshes.K.nDOFs, 1));
        A.DATA.M = Assembly(meshes.M).mass_matrix();
        VM = beam_symmetric_modes(A, nodes, P, nVM);
        Vextra = defect_sensitivities(A, elements, VM, U, 'N1', 1);
        U = [];
    end
    tActu = toc(tStart);

    ROM = build_ROM_beam(meshes, nodes, elements, P, nVM, U, true, Vextra);

    tStart = tic;
    V = ROM.V;
    ROM.actu.B1 = full(V.'*actu.B1);
    ROM.actu.B2 = full(V.'*actu.B2*V);
    if ~isempty(U)
        epsFD = 1e-4;
        n = size(V, 2); m = size(U, 2);
        ROM.actu.dB1 = zeros(n, m); ROM.actu.dB2 = zeros(n, n, m);
        for j = 1:m
            dU = epsFD*reshape(U(:, j), 3, []).';
            aP = actuation_tensors(nodes + dU, elements, P, muscle);
            aM = actuation_tensors(nodes - dU, elements, P, muscle);
            ROM.actu.dB1(:, j) = full(V.'*(aP.B1 - aM.B1))/(2*epsFD);
            ROM.actu.dB2(:, :, j) = full(V.'*(aP.B2 - aM.B2)*V)/(2*epsFD);
        end
    end
    ROM.ft = V.'*finger_loads(meshes, nodes, sets, P);
    ROM.time = ROM.time + tActu + toc(tStart);
end

function actu = actuation_tensors(nodes, elements, P, muscle)
    % FOM actuation tensors on the mesh with the given node coordinates
    % (elements and quadrature of meshes.K of beam_mesh.m)
    myMaterial = KirchoffMaterial();
    set(myMaterial, 'YOUNGS_MODULUS', P.mat.E, 'DENSITY', P.mat.rho, ...
        'POISSONS_RATIO', P.mat.nu);
    myMesh = Mesh(nodes);
    myMesh.create_elements_table(elements, @() Hex20Element(myMaterial, P.mesh.Ngauss));
    evalc('actu = compute_actuation_tensors_FOM(Assembly(myMesh), muscle, P.finger.direction);');
end
