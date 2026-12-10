% static_sensitivity_ROM_finger
%
% Synthax:
% S = static_sensitivity_ROM_finger(ROM, q, a)
%
% Description: Sensitivity of a static equilibrium of the PROM of the soft
% finger with respect to the shape parameters, at the current shape (xi = 0
% of the PROM). Differentiating F(q, xi) = f + a/2*(b1(xi) + B2(xi)*q) at
% the equilibrium q:
%   (Kt(q) - a/2*B2)*S = a/2*(db1/dxi + dB2/dxi*q) - dF/dxi(q)
% with dF/dxi from the DpROM tensors (DpROM_dfdp.m, volume change
% included) and the shape derivatives of the actuation tensors from
% build_ROM_finger.m. The tip force f does not depend on the shape.
%
% INPUTS:
% (1) ROM:      PROM from build_ROM_finger.m (with fields T, actu.dB1 and
%               actu.dB2)
% (2) q:        [n x 1] static equilibrium (static_ROM_finger.m)
% (3) a:        actuation level of the equilibrium [Pa]
%
% OUTPUTS:
% (1) S:        [n x m] dq/dxi
%
% Last modified: 08/12/2026, Mathieu Dubied, ETH Zurich

function S = static_sensitivity_ROM_finger(ROM, q, a)

    T = ROM.tensors;
    [Kt, ~] = tensors_KF(T.Q2, T.Q3, T.Q4, T.Q3t, T.Q4t, q);
    m = size(ROM.actu.dB1, 2);
    dfa = ROM.actu.dB1;
    for j = 1:m
        dfa(:, j) = dfa(:, j) + ROM.actu.dB2(:, :, j)*q;
    end
    dFdxi = DpROM_dfdp(q, ROM.T);
    S = (Kt - a/2*ROM.actu.B2) \ (a/2*dfa - dFdxi);
end
