% static_sensitivity_ROM_beam
%
% Synthax:
% S = static_sensitivity_ROM_beam(ROM, RC)
%
% Description: Sensitivity of the PROM static equilibrium of the clamped
% beam with respect to the shape parameters, at the current shape (xi = 0
% of the PROM). Differentiating F(q, xi) = f(xi) at the equilibrium q0:
%       Kt(q0)*S = df/dxi - dF/dxi(q0)
% with dF/dxi from the DpROM tensors (DpROM_dfdp.m, volume change
% included) and df/dxi the change of the self-weight (the hanging weight
% does not depend on the shape).
%
% INPUTS:
% (1) ROM:      PROM from build_ROM_beam.m (with fields T and dfgdxi)
% (2) RC:       case PROM from ROM_case_beam.m (uses qStatic)
%
% OUTPUTS:
% (1) S:        [n x m] dq_static/dxi
%
% Last modified: 30/11/2026, Mathieu Dubied, ETH Zurich

function S = static_sensitivity_ROM_beam(ROM, RC)

    q0 = RC.qStatic;
    T = RC.tensors;
    [Kt, ~] = tensors_KF(T.Q2, T.Q3, T.Q4, T.Q3t, T.Q4t, q0);
    dFdxi = DpROM_dfdp(q0, ROM.T);
    S = Kt \ (ROM.dfgdxi - dFdxi);
end
