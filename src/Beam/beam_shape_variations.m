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
% Soft finger (B_finger_*.m), passive layer z < zI = H - P.finger.hMuscle
% only: its bottom face moves (outwards for xi > 0) and the muscle layer
% z >= zI is unchanged, dz = (min(z, zI) - zI)*f(x), so that xi*f is the
% relative change of the passive layer thickness:
%   5  base:  f = 1.5(1 - x/L)    (thickness change 1.5*xi at the clamp)
%   6  tip:   f = x/L             (thickness change xi at the tip)
%   7  mid:   f = 4(x/L)(1 - x/L) (thickness change xi at mid-length)
% Only the variations listed in P.shape.active are returned (default
% [1 2], uniform height and width).
%
% INPUTS:
% (1) nodes:    [nNodes x 3] node coordinates
% (2) P:        beam parameters (beam_parameters.m), and P.finger.hMuscle
%               for the variations 5 to 7
%
% OUTPUTS:
% (1) U:        [nDOFs x m] shape variation vectors (unconstrained)
%
% Last modified: 08/12/2026, Mathieu Dubied, ETH Zurich

function U = beam_shape_variations(nodes, P)

    nDOFs = numel(nodes);
    taper = 2*nodes(:, 1)/P.geom.L - 1;
    U = zeros(nDOFs, 7);
    U(3:3:end, 1) = nodes(:, 3);
    U(2:3:end, 2) = nodes(:, 2) - P.geom.W/2;
    U(3:3:end, 3) = nodes(:, 3).*taper;
    U(2:3:end, 4) = (nodes(:, 2) - P.geom.W/2).*taper;
    if any(P.shape.active > 4)
        zI = P.geom.H - P.finger.hMuscle;
        dzPassive = min(nodes(:, 3), zI) - zI;
        s = nodes(:, 1)/P.geom.L;
        U(3:3:end, 5) = 1.5*dzPassive.*(1 - s);
        U(3:3:end, 6) = dzPassive.*s;
        U(3:3:end, 7) = dzPassive.*4.*s.*(1 - s);
    end
    U = U(:, P.shape.active);
end
