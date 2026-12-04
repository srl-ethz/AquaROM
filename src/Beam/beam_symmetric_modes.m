% beam_symmetric_modes
%
% Synthax:
% [VM, f0] = beam_symmetric_modes(Assembly, nodes, P, nVM)
%
% Description: First nVM vibration modes of the clamped beam that are
% symmetric about the plane y = W/2 (vertical bending, axial, ...). The
% square cross section makes the vertical and lateral bending modes
% degenerate, so eigs returns arbitrary combinations of them. The first
% modes are therefore projected on the symmetric subspace with the mirror
% operator S (u_x, u_y, u_z)(y) -> (u_x, -u_y, u_z)(W - y), and the
% eigenproblem is solved again in that subspace. The loads are symmetric,
% so the response stays in it.
%
% INPUTS:
% (1) Assembly: Assembly with DATA.K and DATA.M (unconstrained)
% (2) nodes:    [nNodes x 3] node coordinates
% (3) P:        beam parameters (beam_parameters.m)
% (4) nVM:      number of symmetric modes
%
% OUTPUTS:
% (1) VM:       [nDOFs x nVM] modes (unconstrained), max nodal displacement 1
% (2) f0:       [nVM x 1] natural frequencies [Hz]
%
% Last modified: 30/11/2026, Mathieu Dubied, ETH Zurich

function [VM, f0] = beam_symmetric_modes(Assembly, nodes, P, nVM)

    Kc = Assembly.constrain_matrix(Assembly.DATA.K);
    Mc = Assembly.constrain_matrix(Assembly.DATA.M);
    nAll = 4*nVM + 4;                           % enough to contain nVM symmetric modes
    [Phi, ~] = eigs(Kc, Mc, nAll, 'SM');
    Phi = Assembly.unconstrain_vector(Phi);

    % mirror map and projection on the symmetric subspace _________________
    mirrored = [nodes(:,1), P.geom.W - nodes(:,2), nodes(:,3)];
    [found, mirror] = ismembertol(mirrored, nodes, 1e-9, 'ByRows', true, 'DataScale', 1);
    if ~all(found), error('beam_symmetric_modes: mesh not symmetric about y = W/2'); end
    for k = 1:size(Phi, 2)
        u = reshape(Phi(:, k), 3, []);
        uS = u(:, mirror); uS(2, :) = -uS(2, :);
        Phi(:, k) = (u(:) + uS(:))/2;
    end
    [Q, S, ~] = svd(Phi, 'econ');
    Q = Q(:, diag(S) > 1e-6*S(1));
    if size(Q, 2) < nVM, error('beam_symmetric_modes: increase nAll'); end

    % eigenproblem in the symmetric subspace ______________________________
    [Psi, om2] = eig(full(Q.'*Assembly.DATA.K*Q), full(Q.'*Assembly.DATA.M*Q));
    [om2, order] = sort(real(diag(om2)));
    VM = Q*real(Psi(:, order(1:nVM)));
    f0 = sqrt(om2(1:nVM))/2/pi;
    for k = 1:nVM
        VM(:, k) = VM(:, k)/max(sqrt(sum(reshape(VM(:, k), 3, []).^2, 1)));
    end
end
