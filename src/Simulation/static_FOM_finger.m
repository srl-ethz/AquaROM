% static_FOM_finger
%
% Synthax:
% u = static_FOM_finger(A, actu, a, fExt, nSteps, u0, a0, fExt0)
%
% Description: Geometrically nonlinear static equilibrium of the FOM of the
% soft finger (finger_parameters.m) under external loads and the muscle
% actuation:
%       Fint(u) = fExt + a/2*(B1 + B2*u)
% with a the active stress of the muscle [Pa] (compute_actuation_tensors_FOM.m).
% Load stepping from the equilibrium u0 at (a0, fExt0) to (a, fExt), both
% loads changed linearly, with full Newton-Raphson at each step (tangent
% K - a/2*B2).
%
% INPUTS:
% (1) A:        assembly from build_FOM_beam.m
% (2) actu:     FOM actuation tensors (.B1, .B2) from
%               compute_actuation_tensors_FOM.m
% (3) a:        actuation level [Pa]
% (4) fExt:     [nDOFs x 1] external force (unconstrained), e.g.
%               P.finger.tipForce*finger_loads.m
% (5) nSteps:   [optional] number of load steps (default 10)
% (6) u0:       [optional] starting equilibrium (default 0)
% (7) a0:       [optional] actuation level at u0 (default 0)
% (8) fExt0:    [optional] external force at u0 (default 0)
%
% OUTPUTS:
% (1) u:        [nDOFs x 1] static displacement (unconstrained)
%
% Last modified: 05/12/2026, Mathieu Dubied, ETH Zurich

function u = static_FOM_finger(A, actu, a, fExt, nSteps, u0, a0, fExt0)

    if nargin < 5 || isempty(nSteps), nSteps = 10; end
    if nargin < 6 || isempty(u0), u0 = zeros(size(fExt)); end
    if nargin < 7 || isempty(a0), a0 = 0; end
    if nargin < 8 || isempty(fExt0), fExt0 = zeros(size(fExt)); end
    tol = 1e-8;
    maxIt = 50;
    q = A.constrain_vector(u0);
    f0 = A.constrain_vector(fExt0); f1 = A.constrain_vector(fExt);
    B1 = A.constrain_vector(actu.B1); B2 = A.constrain_matrix(actu.B2);
    for j = 1:nSteps
        s = j/nSteps;
        aj = a0 + (a - a0)*s;
        fj = f0 + (f1 - f0)*s;
        for it = 1:maxIt
            [K, F] = A.tangent_stiffness_and_force(A.unconstrain_vector(q));
            r = fj + aj/2*(B1 + B2*q) - A.constrain_vector(F);
            if norm(r) < tol*norm(fj + aj/2*B1), break; end
            q = q + (A.constrain_matrix(K) - aj/2*B2) \ r;
        end
        if it == maxIt
            warning('static_FOM_finger: no convergence at load step %d', j);
        end
    end
    u = A.unconstrain_vector(q);
end
