% damping_shape_derivative_beam
%
% Synthax:
% dCdxi = damping_shape_derivative_beam(ROM, RC, P, xi, dampState)
%
% Description: Derivative of the reduced Rayleigh damping matrix of the
% clamped beam PROM with respect to the shape parameters, at the shape xi:
%       C(xi) = V'*(alpha*Mbeam(xi) + beta*Kshear(xi, u_d(xi)))*V
% The mass part is exact (ROM.dMdxi). The shear stiffness part is obtained
% by central differences: Kshear assembled on the meshes at xi +- eps*e_j,
% at the damping state u_d = 0 ('undeformed') or u_d = V*(qStatic +-
% eps*S_j) ('static', with S the static sensitivity, so that no PROM
% rebuild is needed). Unlike the fish (beta = 6.3e-6 s), this term is not
% negligible for the beam (beta = 2e-3 s): without it the sensitivity of
% case 1 to the width, which should be ~0, is off by 100 % (see
% B_beam_finite_difference.m).
%
% INPUTS:
% (1) ROM:          PROM from build_ROM_beam.m, built at the shape xi
% (2) RC:           case PROM from ROM_case_beam.m (same dampState)
% (3) P:            beam parameters (beam_parameters.m)
% (4) xi:           [m x 1] current shape parameters
% (5) dampState:    'undeformed' or 'static'
%
% OUTPUTS:
% (1) dCdxi:        [n x n x m] derivative of the reduced damping matrix
%
% Last modified: 01/12/2026, Mathieu Dubied, ETH Zurich

function dCdxi = damping_shape_derivative_beam(ROM, RC, P, xi, dampState)

    epsFD = 1e-3;
    V = ROM.V;
    m = numel(xi);
    n = size(V, 2);
    if strcmp(dampState, 'static')
        S = static_sensitivity_ROM_beam(ROM, RC);
    end

    dCdxi = zeros(n, n, m);
    for j = 1:m
        Ks = cell(1, 2);
        for k = 1:2
            sgn = 3 - 2*k;                          % +1, -1
            xik = xi; xik(j) = xik(j) + sgn*epsFD;
            meshes = beam_mesh(P, xik);
            if strcmp(dampState, 'static')
                u = V*(RC.qStatic + sgn*epsFD*S(:, j));
            else
                u = zeros(size(V, 1), 1);
            end
            [K, ~] = Assembly(meshes.shear).tangent_stiffness_and_force(u);
            Ks{k} = V.'*K*V;
        end
        dCdxi(:, :, j) = P.mat.alpha*ROM.dMdxi(:, :, j) + P.mat.beta*(Ks{1} - Ks{2})/(2*epsFD);
    end
end
