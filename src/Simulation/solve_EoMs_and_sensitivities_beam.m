% solve_EoMs_and_sensitivities_beam
%
% Synthax:
% TI = solve_EoMs_and_sensitivities_beam(ROM, RC, P, h, tmax)
%
% Description: Nonlinear time integration of the PROM of the clamped beam
% (release at t = 0, as solve_EoMs_ROM_beam.m) together with the trajectory
% sensitivity S = dq/dxi with respect to the shape parameters, at the
% current shape (xi = 0 of the PROM). Same set-up as
% solve_EoMs_and_sensitivities.m (fish): ImplicitNewmark with
% combinedSensitivity, the sensitivity being advanced after each converged
% step with the Jacobian of the equations of motion. Differentiating
%       M(xi)*qdd + C(xi)*qd + F(q, xi) = f(xi)
% gives the sensitivity residual
%       r_S = M*Sdd + C*Sd + Kt(q)*S + dM/dxi*qdd + dC/dxi*qd
%             + dF/dxi(q) - df/dxi
% with dF/dxi from DpROM_dfdp.m (dfdp of DpROM_derivatives_lightweight.m, as the fish), dM/dxi
% the change of the beam mass and df/dxi the change of the self-weight
% (build_ROM_beam.m) and dC/dxi from damping_shape_derivative_beam.m
% (RC.dCdxi; unlike the fish, the damping derivative is not negligible for
% the beam). The hanging mass does not depend on the shape.
% Initial conditions: q = qd = 0, qdd0 = M\f, S = Sd = 0,
% Sdd0 = M\(df/dxi - dM/dxi*qdd0).
%
% INPUTS:
% (1) ROM:      PROM from build_ROM_beam.m (fields T, dMdxi, dfgdxi)
% (2) RC:       case PROM from ROM_case_beam.m, with field dCdxi
% (3) P:        beam parameters (beam_parameters.m)
% (4) h:        time step [s]
% (5) tmax:     final time [s]
%
% OUTPUTS:
% (1) TI:       ImplicitNewmark object; Solution.q [n x nT] and
%               Solution.s [n x m x nT] (sensitivity)
%
% Last modified: 01/12/2026, Mathieu Dubied, ETH Zurich

function TI = solve_EoMs_and_sensitivities_beam(ROM, RC, P, h, tmax)

    n = size(RC.M, 1);
    m = size(ROM.dfgdxi, 2);
    dMdxi = ROM.dMdxi;
    dfdxi = ROM.dfgdxi;
    if isfield(RC, 'dCdxi')
        dCdxi = RC.dCdxi;
    else
        warning('solve_EoMs_and_sensitivities_beam: RC.dCdxi missing, mass part of dC/dxi only');
        dCdxi = P.mat.alpha*dMdxi;
    end

    % initial conditions
    q0 = zeros(n, 1); qd0 = zeros(n, 1);
    qdd0 = RC.M \ RC.f;
    s0 = zeros(n, m); sd0 = zeros(n, m);
    sdd0 = RC.M \ (dfdxi - mass_term(dMdxi, qdd0));

    % time integration
    TI = ImplicitNewmark('timestep', h, 'alpha', 0.005, 'MaxNRit', 60, 'RelTol', 1e-6, ...
        'combinedSensitivity', true);
    Residual = @(q, qd, qdd, t) residual_ROM_beam(q, qd, qdd, t, RC);
    ResidualSens = @(s, sd, sdd, q, qd, qdd, drdqdd, drdqd, drdq, t) ...
        drdqdd*sdd + drdqd*sd + drdq*s + mass_term(dMdxi, qdd) + mass_term(dCdxi, qd) ...
        + fint_shape_derivative(q, ROM.T) - dfdxi;
    TI.Integrate(q0, qd0, qdd0, tmax, Residual, 'ResidualSens', ResidualSens, ...
        's0', s0, 'sd0', sd0, 'sdd0', sdd0);
end

function dFdxi = fint_shape_derivative(q, T)
    % [n x m] derivative of the reduced internal forces w.r.t. xi at q
    dFdxi = DpROM_dfdp(q, T);
end

function F = mass_term(dMdxi, v)
    % [n x m] matrix with columns dM/dxi_j * v (also used for dC/dxi)
    m = size(dMdxi, 3);
    F = zeros(size(dMdxi, 1), m);
    for j = 1:m
        F(:, j) = dMdxi(:, :, j)*v;
    end
end
