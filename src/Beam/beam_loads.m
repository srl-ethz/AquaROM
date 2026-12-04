% beam_loads
%
% Synthax:
% [fExt, Madd] = beam_loads(M, nodes, sets, mTip, g)
%
% Description: External loads of the clamped beam (full DOF vectors).
%   - self-weight: consistent body force M*gField, with gField the uniform
%     acceleration field (0, 0, -g) at every node
%   - hanging weight (string tied to a rim placed around the whole cross
%     section at the tip, pulling on its top): added mass mTip on the
%     vertical DOFs of the top edge of the tip face, with the
%     quadratic-edge weights 1/6, 4/6, 1/6, plus its weight Madd*gField
%
% INPUTS:
% (1) M:        [nDOFs x nDOFs] mass matrix of the beam (unconstrained)
% (2) nodes:    [nNodes x 3] node coordinates
% (3) sets:     node sets from beam_mesh.m (uses .tipTopEdge)
% (4) mTip:     hanging mass [kg]
% (5) g:        gravity [m/s^2]
%
% OUTPUTS:
% (1) fExt:     total external force (self-weight + hanging weight)
% (2) Madd:     [nDOFs x nDOFs] added (diagonal) mass matrix
%
% Last modified: 03/12/2026, Mathieu Dubied, ETH Zurich

function [fExt, Madd] = beam_loads(M, nodes, sets, mTip, g)


    nNodes = size(nodes, 1);
    nDOFs = 3*nNodes;
    gField = zeros(nDOFs, 1);
    gField(3:3:end) = -g;

    % hanging mass on the top edge of the tip (corner, mid, corner, ...) _
    e = sets.tipTopEdge;
    wNode = zeros(nNodes, 1);
    for k = 1:2:numel(e)-2
        len = nodes(e(k+2), 2) - nodes(e(k), 2);
        wNode(e(k:k+2)) = wNode(e(k:k+2)) + len*[1; 4; 1]/6;
    end
    wNode = wNode/sum(wNode);
    Madd = sparse(3*(1:nNodes), 3*(1:nNodes), mTip*wNode, nDOFs, nDOFs);

    fExt = (M + Madd)*gField;
end
