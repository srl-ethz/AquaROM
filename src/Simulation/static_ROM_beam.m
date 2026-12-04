% static_ROM_beam
%
% Synthax:
% q = static_ROM_beam(RC, nSteps)
%
% Description: Static equilibrium F_V(q) = f_V of the ROM / PROM of the
% clamped beam (reduced tensors), by load stepping + Newton-Raphson, as
% static_FOM_beam.m.
%
% INPUTS:
% (1) RC:       case ROM from ROM_case_beam.m (uses .tensors and .f)
% (2) nSteps:   [optional] number of load steps (default 5)
%
% OUTPUTS:
% (1) q:        reduced static displacement
%
% Last modified: 30/11/2026, Mathieu Dubied, ETH Zurich

function q = static_ROM_beam(RC, nSteps)

    if nargin < 2, nSteps = 5; end
    tol = 1e-10;
    T = RC.tensors;
    q = zeros(size(RC.f));
    for j = 1:nSteps
        fj = RC.f*j/nSteps;
        for it = 1:50
            [K, F] = tensors_KF(T.Q2, T.Q3, T.Q4, T.Q3t, T.Q4t, q);
            r = fj - F;
            if norm(r) < tol*norm(fj), break; end
            q = q + K\r;
        end
        if it == 50
            warning('static_ROM_beam: no convergence at load step %d', j);
        end
    end
end
