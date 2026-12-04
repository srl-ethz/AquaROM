% fraction_to_boundary
%
% Synthax:
% tau = fraction_to_boundary(A, b, xi, dxi, frac)
%
% Description: Step length for an iterate xi that must stay strictly
% inside the linear constraints A*xi <= b (bounds, linearised constraints),
% as in interior-point methods: the largest tau <= 1 such that xi + tau*dxi
% stays feasible, scaled by frac < 1 so that the iterate never reaches a
% constraint (where the log barriers are infinite):
%   tau = min(1, frac*tauMax),  tauMax = min_{i: a_i*dxi > 0} (b_i - a_i*xi)/(a_i*dxi)
% Replaces the clipping of the parameters and the halving of the step
% weights when a constraint is hit (optimise_shape_3D.m of the fish).
%
% INPUTS:
% (1) A, b:     linear constraints A*xi <= b (xi strictly feasible)
% (2) xi:       [m x 1] current iterate
% (3) dxi:      [m x 1] step (e.g. -gStepSize*w.*gradient)
% (4) frac:     fraction of the distance to the boundary (e.g. 0.95)
%
% OUTPUTS:
% (1) tau:      step length in (0, 1]
%
% Last modified: 02/12/2026, Mathieu Dubied, ETH Zurich

function tau = fraction_to_boundary(A, b, xi, dxi, frac)

    Ad = A*dxi;
    move = Ad > 0;                  % constraints the step moves towards
    if ~any(move)
        tau = 1;
    else
        tauMax = min((b(move) - A(move, :)*xi)./Ad(move));
        tau = min(1, frac*tauMax);
    end
end
