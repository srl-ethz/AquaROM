% ROM_case_beam
%
% Synthax:
% RC = ROM_case_beam(ROM, meshes, nodes, sets, caseStruct, P)
%
% Description: Case-dependent part of the ROM / PROM of the clamped beam:
% reduced mass (beam + hanging mass), reduced loads, static equilibrium of
% the ROM and constant reduced Rayleigh damping
%       C_V = V'*(alpha*Mbeam + beta*Kshear)*V
% with Kshear in the undeformed state, see build_FOM_beam.m.
%
% INPUTS:
% (1) ROM:          offline ROM from build_ROM_beam.m
% (2) meshes:       meshes from beam_mesh.m
% (3) nodes:        node coordinates
% (4) sets:         node sets from beam_mesh.m
% (5) caseStruct:   one element of P.cases
% (6) P:            beam parameters (beam_parameters.m)
%
% OUTPUTS:
% (1) RC:           struct with fields V, tensors, M, C, f (reduced),
%                   qStatic, time (time to build the case part [s],
%                   static solution excluded), timeStatic (time of the
%                   static solution [s])
%
% Last modified: 07/12/2026, Mathieu Dubied, ETH Zurich

function RC = ROM_case_beam(ROM, meshes, nodes, sets, caseStruct, P)

    tStart = tic;
    V = ROM.V;
    Mbeam = Assembly(meshes.M).mass_matrix();
    [fExt, Madd] = beam_loads(Mbeam, nodes, sets, caseStruct.tipMass, P.mat.g);

    RC.V = V;
    RC.tensors = ROM.tensors;
    RC.M = V.'*(Mbeam + Madd)*V;
    RC.f = V.'*fExt;
    [Ks, ~] = Assembly(meshes.shear).tangent_stiffness_and_force(zeros(size(V, 1), 1));
    RC.C = V.'*(P.mat.alpha*Mbeam + P.mat.beta*Ks)*V;
    RC.time = toc(tStart);

    tStart = tic;
    RC.qStatic = static_ROM_beam(RC);
    RC.timeStatic = toc(tStart);
end
