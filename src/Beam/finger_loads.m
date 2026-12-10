% finger_loads
%
% Synthax:
% ft = finger_loads(meshes, nodes, sets, P)
%
% Description: Vertical (downward) tip force of 1 N on the top edge of the
% tip of the soft finger (finger_parameters.m), distributed as the hanging
% weight of beam_loads.m, full DOF vector.
%
% INPUTS:
% (1) meshes:   meshes from beam_mesh.m (uses .M)
% (2) nodes:    node coordinates
% (3) sets:     node sets from beam_mesh.m (uses .tipTopEdge)
% (4) P:        finger parameters (finger_parameters.m)
%
% OUTPUTS:
% (1) ft:       [nDOFs x 1] tip force of 1 N
%
% Last modified: 08/12/2026, Mathieu Dubied, ETH Zurich

function ft = finger_loads(meshes, nodes, sets, P)

    M = Assembly(meshes.M).mass_matrix();
    ft = beam_loads(M, nodes, sets, 1/P.mat.g, P.mat.g) - beam_loads(M, nodes, sets, 0, P.mat.g);
end
