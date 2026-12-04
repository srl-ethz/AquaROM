% static_FOM_beam
%
% Synthax:
% u = static_FOM_beam(FOM_Assembly, nSteps)
%
% Description: Geometrically nonlinear static equilibrium Fint(u) = fExt of
% the FOM (fExt = FOM_Assembly.DATA.fExt), by load stepping + full Newton-Raphson. Same algorithm as the
% 'newton' option of YetAnotherFEcode/src/static_equilibrium.m, without the
% live plot (static_equilibrium.m uses Name=value syntax and does not run
% on MATLAB < R2021a).
%
% INPUTS:
% (1) FOM_Assembly: assembly from build_FOM_beam.m
% (2) nSteps:       [optional] number of load steps (default 5)
%
% OUTPUTS:
% (1) u:            [nDOFs x 1] static displacement (unconstrained)
%
% Last modified: 27/11/2026, Mathieu Dubied, ETH Zurich

function u = static_FOM_beam(FOM_Assembly, nSteps)

    if nargin < 2, nSteps = 5; end
    tol = 1e-8;
    A = FOM_Assembly;
    fc = A.constrain_vector(A.DATA.fExt);
    q = zeros(size(fc));
    for j = 1:nSteps
        fj = fc*j/nSteps;
        for it = 1:50
            [K, F] = A.tangent_stiffness_and_force(A.unconstrain_vector(q));
            r = fj - A.constrain_vector(F);
            if norm(r) < tol*norm(fj), break; end
            q = q + A.constrain_matrix(K)\r;
        end
        if it == 50
            warning('static_FOM_beam: no convergence at load step %d', j);
        end
    end
    u = A.unconstrain_vector(q);
end
