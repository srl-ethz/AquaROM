% beam_shape_variations
%
% Synthax:
% U = beam_shape_variations(nodes, P)
%
% Description: Shape variations of the clamped beam used by the PROM. All
% keep the symmetry about the plane y = W/2 (clamp at x = 0, tip at x = L):
%   1  height:       dz = z, xi_H is the relative change of height
%   2  width:        dy = y - W/2, xi_W is the relative change of width
%   3  height taper: dz = z*(2x/L - 1), the height changes by +xi_Ht at
%                    the tip and -xi_Ht at the clamp
%   4  width taper:  dy = (y - W/2)*(2x/L - 1), same for the width
% Only the variations listed in P.shape.active are returned (default
% [1 2], uniform height and width).
%
% INPUTS:
% (1) nodes:    [nNodes x 3] node coordinates
% (2) P:        beam parameters (beam_parameters.m)
%
% OUTPUTS:
% (1) U:        [nDOFs x m] shape variation vectors (unconstrained)
%
% Last modified: 02/12/2026, Mathieu Dubied, ETH Zurich

function U = beam_shape_variations(nodes, P)

    nDOFs = numel(nodes);
    taper = 2*nodes(:, 1)/P.geom.L - 1;
    U = zeros(nDOFs, 4);
    U(3:3:end, 1) = nodes(:, 3);
    U(2:3:end, 2) = nodes(:, 2) - P.geom.W/2;
    U(3:3:end, 3) = nodes(:, 3).*taper;
    U(2:3:end, 4) = (nodes(:, 2) - P.geom.W/2).*taper;
    U = U(:, P.shape.active);
end
