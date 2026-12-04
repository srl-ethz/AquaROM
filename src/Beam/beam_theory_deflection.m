% beam_theory_deflection
%
% Synthax:
% [wEB, wT] = beam_theory_deflection(P, xi, caseStruct)
%
% Description: Linear static tip deflection of the clamped beam from beam
% theory, for the shape xi (relative height and width changes, see
% beam_shape_variations.m), under the self-weight and
% the hanging weight at the tip:
%   Euler-Bernoulli: w = F*L^3/(3*E*I) + q*L^4/(8*E*I)
%   Timoshenko:      w_EB + F*L/(k*G*A) + q*L^2/(2*k*G*A)
% with q = rho*g*A, F = mTip*g, I = W*H^3/12, A = W*H and the shear
% coefficient of a rectangle k = 10*(1+nu)/(12+11*nu) (Cowper). Used as
% the analytic reference of level 1 (B_beam_light_beam_static.m).
%
% INPUTS:
% (1) P:            beam parameters (beam_parameters.m)
% (2) xi:           [2 x 1] shape parameters [xi_H; xi_W]
% (3) caseStruct:   load case (tipMass)
%
% OUTPUTS:
% (1) wEB:          Euler-Bernoulli tip deflection [m] (negative = down)
% (2) wT:           Timoshenko tip deflection [m]
%
% Last modified: 03/12/2026, Mathieu Dubied, ETH Zurich

function [wEB, wT] = beam_theory_deflection(P, xi, caseStruct)

    H = P.geom.H*(1 + xi(1));
    W = P.geom.W*(1 + xi(2));
    L = P.geom.L;
    E = P.mat.E; nu = P.mat.nu;
    G = E/(2*(1 + nu));
    k = 10*(1 + nu)/(12 + 11*nu);
    A = W*H; I = W*H^3/12;

    q = P.mat.rho*P.mat.g*A;
    F = caseStruct.tipMass*P.mat.g;
    wEB = -(F*L^3/(3*E*I) + q*L^4/(8*E*I));
    wT  = wEB - (F*L/(k*G*A) + q*L^2/(2*k*G*A));
end
