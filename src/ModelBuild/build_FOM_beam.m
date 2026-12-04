% build_FOM_beam
%
% Synthax:
% FOM_Assembly = build_FOM_beam(meshes, nodes, sets, caseStruct, P, uDamp)
%
% Description: Builds the FOM of the clamped beam for one load case.
% Stored in FOM_Assembly.DATA (all unconstrained, nDOFs):
%   .M      beam mass (full integration) + hanging mass
%   .K      tangent stiffness at u = 0
%   .C      constant Rayleigh damping alpha*Mbeam + beta*Kshear(uDamp), with
%           Kshear the tangent stiffness of the shear part only (lambda = 0,
%           see beam_mesh.m) at the state uDamp. The hanging mass is
%           non-dissipative.
%   .fExt   constant external force (self-weight + hanging weight)
%
% INPUTS:
% (1) meshes:       meshes from beam_mesh.m
% (2) nodes:        node coordinates
% (3) sets:         node sets from beam_mesh.m
% (4) caseStruct:   one element of P.cases
% (5) P:            beam parameters (beam_parameters.m)
% (6) uDamp:        [optional] state at which Kshear is assembled (e.g.
%                   the static equilibrium), default: undeformed
%
% OUTPUTS:
% (1) FOM_Assembly: Assembly object with DATA filled
%
% Last modified: 30/11/2026, Mathieu Dubied, ETH Zurich

function FOM_Assembly = build_FOM_beam(meshes, nodes, sets, caseStruct, P, uDamp)

    u0 = zeros(meshes.K.nDOFs, 1);
    if nargin < 6, uDamp = u0; end
    FOM_Assembly = Assembly(meshes.K);
    [Kn, ~] = FOM_Assembly.tangent_stiffness_and_force(u0);
    [Ks, ~] = Assembly(meshes.shear).tangent_stiffness_and_force(uDamp);
    Mbeam = Assembly(meshes.M).mass_matrix();
    [fExt, Madd] = beam_loads(Mbeam, nodes, sets, caseStruct.tipMass, P.mat.g);

    FOM_Assembly.DATA.M = Mbeam + Madd;
    FOM_Assembly.DATA.K = Kn;
    FOM_Assembly.DATA.C = P.mat.alpha*Mbeam + P.mat.beta*Ks;
    FOM_Assembly.DATA.fExt = fExt;
end
