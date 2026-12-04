% ROM_case_beam
%
% Synthax:
% RC = ROM_case_beam(ROM, meshes, nodes, sets, caseStruct, P, dampState)
%
% Description: Case-dependent part of the ROM / PROM of the clamped beam:
% reduced mass (beam + hanging mass), reduced loads, static equilibrium of
% the ROM and constant reduced Rayleigh damping
%       C_V = V'*(alpha*Mbeam + beta*Kshear(u_d))*V
% with u_d = 0 ('undeformed') or u_d = V*q_static, the static equilibrium
% of the ROM itself ('static'), see build_FOM_beam.m.
%
% INPUTS:
% (1) ROM:          offline ROM from build_ROM_beam.m
% (2) meshes:       meshes from beam_mesh.m
% (3) nodes:        node coordinates
% (4) sets:         node sets from beam_mesh.m
% (5) caseStruct:   one element of P.cases
% (6) P:            beam parameters (beam_parameters.m)
% (7) dampState:    'undeformed' or 'static'
%
% OUTPUTS:
% (1) RC:           struct with fields V, tensors, M, C, f (reduced),
%                   qStatic, time (time to
%                   build [s])
%
% Last modified: 30/11/2026, Mathieu Dubied, ETH Zurich

function RC = ROM_case_beam(ROM, meshes, nodes, sets, caseStruct, P, dampState)

    tStart = tic;
    V = ROM.V;
    Mbeam = Assembly(meshes.M).mass_matrix();
    [fExt, Madd] = beam_loads(Mbeam, nodes, sets, caseStruct.tipMass, P.mat.g);

    RC.V = V;
    RC.tensors = ROM.tensors;
    RC.M = V.'*(Mbeam + Madd)*V;
    RC.f = V.'*fExt;
    RC.qStatic = static_ROM_beam(RC);

    switch dampState
        case 'undeformed', uDamp = zeros(size(V, 1), 1);
        case 'static',     uDamp = V*RC.qStatic;
        otherwise, error('ROM_case_beam: unknown dampState %s', dampState);
    end
    [Ks, ~] = Assembly(meshes.shear).tangent_stiffness_and_force(uDamp);
    RC.C = V.'*(P.mat.alpha*Mbeam + P.mat.beta*Ks)*V;
    RC.time = toc(tStart);
end
