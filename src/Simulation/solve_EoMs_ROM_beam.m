% solve_EoMs_ROM_beam
%
% Synthax:
% TI = solve_EoMs_ROM_beam(RC, h, tmax)
%
% Description: Nonlinear time integration of the ROM / PROM of the clamped
% beam released from the horizontal configuration at t = 0, with the same
% integrator, settings and initial conditions as solve_EoMs_FOM_beam.m.
%
% INPUTS:
% (1) RC:       case ROM from ROM_case_beam.m
% (2) h:        time step [s]
% (3) tmax:     final time [s]
%
% OUTPUTS:
% (1) TI:       ImplicitNewmark object; Solution.q holds the reduced
%               coordinates (full displacement: RC.V*Solution.q)
%
% Last modified: 30/11/2026, Mathieu Dubied, ETH Zurich

function TI = solve_EoMs_ROM_beam(RC, h, tmax)

    n = size(RC.M, 1);
    q0 = zeros(n, 1);
    qd0 = zeros(n, 1);
    qdd0 = RC.M \ RC.f;

    TI = ImplicitNewmark('timestep', h, 'alpha', 0.005, 'MaxNRit', 60, 'RelTol', 1e-6);
    Residual = @(q, qd, qdd, t) residual_ROM_beam(q, qd, qdd, t, RC);
    TI.Integrate(q0, qd0, qdd0, tmax, Residual);
end
