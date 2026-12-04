% beam_mesh
%
% Synthax:
% [meshes, nodes, elements, sets] = beam_mesh(P, xi)
%
% Description: Structured Hex20 mesh of the clamped beam (model frame, see
% beam_parameters.m), with the clamp (x = 0) fully constrained.
%
% Three Mesh objects share the same nodes/elements:
%   meshes.K:     elements with P.mesh.Ngauss = 2 (reduced integration,
%                 avoids volumetric locking for nu -> 0.5). Used for the
%                 stiffness, the internal forces and the (P)ROM tensors.
%   meshes.M:     elements with full integration (3x3x3), used ONLY for the
%                 mass matrix: YetAnotherFEcode integrates the mass with the
%                 element quadrature, and 2x2x2 points give a rank-deficient
%                 Hex20 mass.
%   meshes.shear: same as meshes.K with lambda = 0 (same shear modulus),
%                 used ONLY for the stiffness-proportional damping. With
%                 nu -> 0.5, beta*K would add a bulk viscosity ~500x the
%                 shear one, which brakes large-rotation motions (spurious
%                 linear volumetric strain rate).
%
% With a shape parameter vector xi, the nodes are moved by U*xi, with U
% the shape variations of beam_shape_variations.m (nominal mesh). The node
% sets are found on the nominal mesh, so node numbers do not depend on xi.
%
% INPUTS:
% (1) P:        beam parameters (beam_parameters.m)
% (2) xi:       [optional] shape parameters (default: nominal shape)
%
% OUTPUTS:
% (1) meshes:   struct with Mesh objects .K, .M, .shear
% (2) nodes:    [nNodes x 3] node coordinates (shape xi)
% (3) elements: [nEl x 20] connectivity (Abaqus order)
% (4) sets:     struct with .clamp (x = 0), .tipTopEdge (x = L, z = H,
%               sorted along y) and .trackNode (node at P.track.node)
%
% Last modified: 30/11/2026, Mathieu Dubied, ETH Zurich

function [meshes, nodes, elements, sets] = beam_mesh(P, xi)

    % materials ___________________________________________________________
    myMaterial = KirchoffMaterial();
    set(myMaterial, 'YOUNGS_MODULUS', P.mat.E, 'DENSITY', P.mat.rho, ...
        'POISSONS_RATIO', P.mat.nu);

    nuS = 1e-9;                                 % lambda = 0 (nu = 0 not allowed)
    mu = P.mat.E/(2*(1 + P.mat.nu));
    shearMaterial = KirchoffMaterial();
    set(shearMaterial, 'YOUNGS_MODULUS', 2*mu*(1 + nuS), 'DENSITY', P.mat.rho, ...
        'POISSONS_RATIO', nuS);

    % nodes and elements __________________________________________________
    [nodes, elements, nset] = mesh_3Dparallelepiped('HEX20', ...
        P.geom.L, P.geom.W, P.geom.H, P.mesh.nx, P.mesh.ny, P.mesh.nz);
    nodes0 = nodes;                             % nominal (node sets)
    if nargin > 1 && any(xi)
        nodes = nodes + reshape(beam_shape_variations(nodes0, P)*xi, 3, []).';
    end

    meshes.K = Mesh(nodes);
    meshes.K.create_elements_table(elements, @() Hex20Element(myMaterial, P.mesh.Ngauss));
    meshes.M = Mesh(nodes);
    meshes.M.create_elements_table(elements, @() Hex20Element(myMaterial, 3));
    meshes.shear = Mesh(nodes);
    meshes.shear.create_elements_table(elements, @() Hex20Element(shearMaterial, P.mesh.Ngauss));

    % clamp at x = 0 ______________________________________________________
    sets.clamp = nset{1};
    for f = fieldnames(meshes).'
        meshes.(f{1}).set_essential_boundary_condition(sets.clamp, 1:3, 0);
    end

    % node sets ___________________________________________________________
    tol = 1e-9;
    % top edge of the tip (hanging weight), sorted along y
    edge = find(abs(nodes0(:,1) - P.geom.L) < tol & abs(nodes0(:,3) - P.geom.H) < tol);
    [~, order] = sort(nodes0(edge, 2));
    sets.tipTopEdge = edge(order);

    sets.trackNode = find(all(abs(nodes0 - P.track.node) < tol, 2));
    if isempty(sets.trackNode)
        error('beam_mesh: no node at the tracked point, adapt P.mesh.nz');
    end
end
