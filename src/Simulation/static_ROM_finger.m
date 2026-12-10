% static_ROM_finger
%
% Synthax:
% q = static_ROM_finger(ROM, a, f, nSteps, q0, a0, f0)
%
% Description: Static equilibrium of the ROM / PROM of the soft finger
% (reduced tensors), as static_FOM_finger.m:
%       F_V(q) = f_V + a/2*(b1 + B2*q)
% with b1 = V'*B1 and B2 = V'*B2*V the reduced actuation tensors. Load
% stepping from the equilibrium q0 at (a0, f0) to (a, f), Newton-Raphson
% at each step.
%
% INPUTS:
% (1) ROM:      ROM / PROM from build_ROM_finger.m (uses .tensors, .actu)
% (2) a:        actuation level [Pa]
% (3) f:        [n x 1] reduced external force, e.g. P.finger.tipForce*ROM.ft
% (4) nSteps:   [optional] number of load steps (default 10)
% (5) q0:       [optional] starting equilibrium (default 0)
% (6) a0:       [optional] actuation level at q0 (default 0)
% (7) f0:       [optional] reduced external force at q0 (default 0)
%
% OUTPUTS:
% (1) q:        [n x 1] reduced static displacement
%
% Last modified: 05/12/2026, Mathieu Dubied, ETH Zurich

function q = static_ROM_finger(ROM, a, f, nSteps, q0, a0, f0)

    if nargin < 4 || isempty(nSteps), nSteps = 10; end
    if nargin < 5 || isempty(q0), q0 = zeros(size(f)); end
    if nargin < 6 || isempty(a0), a0 = 0; end
    if nargin < 7 || isempty(f0), f0 = zeros(size(f)); end
    tol = 1e-10;
    maxIt = 50;
    T = ROM.tensors;
    b1 = ROM.actu.B1; B2 = ROM.actu.B2;
    q = q0;
    for j = 1:nSteps
        s = j/nSteps;
        aj = a0 + (a - a0)*s;
        fj = f0 + (f - f0)*s;
        for it = 1:maxIt
            [K, F] = tensors_KF(T.Q2, T.Q3, T.Q4, T.Q3t, T.Q4t, q);
            r = fj + aj/2*(b1 + B2*q) - F;
            if norm(r) < tol*norm(fj + aj/2*b1), break; end
            q = q + (K - aj/2*B2) \ r;
        end
        if it == maxIt
            warning('static_ROM_finger: no convergence at load step %d', j);
        end
    end
end
