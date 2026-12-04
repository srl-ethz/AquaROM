% solve_EoMs_FOM_beam
%
% Synthax:
% TI_NL_FOM = solve_EoMs_FOM_beam(FOM_Assembly, h, tmax)
%
% Description: Nonlinear FOM time integration of the clamped beam released
% from the horizontal configuration at t = 0 (implicit Newmark, same
% settings as the fish FOM). The initial acceleration is consistent with
% the sudden application of the loads: qdd0 = M \ fExt. Residual:
% residual_nonlinear.m (YetAnotherFEcode) with the constant load fExt.
%
% INPUTS:
% (1) FOM_Assembly: assembly from build_FOM_beam.m
% (2) h:            time step [s]
% (3) tmax:         final time [s]
%
% OUTPUTS:
% (1) TI_NL_FOM:    ImplicitNewmark object; Solution.u holds the full
%                   (unconstrained) displacement history
%
% Last modified: 27/11/2026, Mathieu Dubied, ETH Zurich

function TI_NL_FOM = solve_EoMs_FOM_beam(FOM_Assembly, h, tmax)

    A = FOM_Assembly;
    Mc = A.constrain_matrix(A.DATA.M);
    n = size(Mc, 1);
    q0 = zeros(n, 1);
    qd0 = zeros(n, 1);
    qdd0 = Mc \ A.constrain_vector(A.DATA.fExt);

    TI_NL_FOM = ImplicitNewmark('timestep', h, 'alpha', 0.005, ...
        'MaxNRit', 60, 'RelTol', 1e-6);
    fExt = @(t) A.DATA.fExt;                    % constant load
    Residual = @(q, qd, qdd, t) residual_nonlinear(q, qd, qdd, t, A, fExt);
    TI_NL_FOM.Integrate(q0, qd0, qdd0, tmax, Residual);
    TI_NL_FOM.Solution.u = A.unconstrain_vector(TI_NL_FOM.Solution.q);
end
