% finger_parameters
%
% Synthax:
% [P, muscle] = finger_parameters(P, elements, nodes)
%
% Description: Soft finger of the B_finger_*.m examples: the
% clamped beam of beam_parameters.m (same length, width, material and mesh
% type), made more slender: height 15 mm, with a muscle layer of 5 mm on
% top (2 of the 6 element layers) and a passive layer of 10 mm below. The
% muscle contracts along the finger axis x (active stress a < 0), so that
% the finger bends upwards, against a vertical (downward) force at the tip
% (object pushing on the finger), without gravity. Shape parameters:
% thickness of the passive layer at the clamp and at mid-length
% (variations 5 and 7 of beam_shape_variations.m, bottom face moved), the
% muscle layer is not changed. Call before beam_mesh.m (geometry, mesh and
% tracked point), and with the elements and the nominal nodes for the
% muscle set.
%
% INPUTS:
% (1) P:        beam parameters (beam_parameters.m)
% (2) elements: [optional] connectivity (beam_mesh.m), for the muscle set
% (3) nodes:    [optional] nominal node coordinates
%
% OUTPUTS:
% (1) P:        with the finger geometry and mesh (.geom.H, .mesh.nz),
%               .track.node (top of the tip), .shape.active = [5 7] and
%               .finger with fields
%               .hMuscle    muscle layer thickness [m]
%               .direction  actuation direction (Voigt notation)
%               .a          actuation level (active stress) [Pa]
%               .tipForce   vertical (downward) force at the tip [N]
%               .xiMax      bounds of the shape parameters
%               .nVM        vibration modes of the ROM / PROM (+ MD)
% (2) muscle:   [nEl x 1] logical, elements of the muscle layer
%
% Last modified: 08/12/2026, Mathieu Dubied, ETH Zurich

function [P, muscle] = finger_parameters(P, elements, nodes)

    P.geom.H = 0.015;                          % finger height [m]
    P.mesh.nz = 6;                             % element layers (2.5 mm)
    nzMuscle = 2;                              % element layers of the muscle
    P.finger.hMuscle = nzMuscle*P.geom.H/P.mesh.nz;
    P.finger.direction = [1; 0; 0; 0; 0; 0];   % along x (Voigt notation)
    P.finger.a = -20e3;
    P.finger.tipForce = 0.21;
    P.finger.xiMax = 0.4;
    P.finger.nVM = 4;
    P.track.node = [P.geom.L, 0, P.geom.H];    % top of the tip
    P.shape.active = [5 7];                    % passive thickness: base, mid-length
    muscle = [];
    if nargin > 2
        zCentre = mean(reshape(nodes(elements(:, 1:8).', 3), 8, []), 1).';
        muscle = zCentre > P.geom.H - P.finger.hMuscle;
    end
end
