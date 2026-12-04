% optimise_shape_beam_static
%
% Synthax:
% out = optimise_shape_beam_static(model, deltaMax, xi0, opt)
%
% Description: Shape optimisation of the clamped beam with a static
% deflection constraint (lightest beam that is stiff enough), with the
% structure of optimise_shape_3D.m (fish): gradient descent on a cost with
% log barriers, first-order model update between model rebuilds, rebuild
% every nRebuild iterations or when xi moved more than 90 % of
% rebuildThreshold since the last rebuild.
%   minimise   L(xi) = W*H/(W0*H0)   (or opt.area(xi), e.g. volume)
%                      - 1/muBound * sum(log(xiMax -+ xi))   (bounds)
%                      - 1/muDelta * log(1 - delta(xi)/deltaMax)
% Between rebuilds: delta(xi) ~ delta_r + dDelta_r*(xi - xi_r).
% Step:
%   - barrier scaling: dxi = -(I/gStepSize + Hb)\g, with Hb the curvature
%     of the log barriers, Hb = sum_i a_i*a_i'/(mu_i*s_i^2) (a_i:
%     constraint row, s_i: distance to the constraint). Far from the
%     constraints Hb ~ 0 and dxi is the fish step -gStepSize*g; near a
%     constraint the step is damped along its normal only.
%   - fraction to the boundary (fraction_to_boundary.m): the step is
%     shortened so that xi stays strictly inside the bounds, the
%     linearised deflection limit and the trust region
%     |xi - xi_r| <= rebuildThreshold of the first-order model (no step
%     beyond the range where the model is used).
%   - backtracking: the step is halved while the cost (first-order model)
%     does not decrease enough (Armijo).
% Stopping: step shorter than convCrit, or relative cost change over the
% last 6 iterations below convCritRel; accepted only right after a
% rebuild at a feasible shape (final shape checked with the model).
% Rebuild at an infeasible shape (delta_r >= deltaMax): restoration step
% with the first-order model of that rebuild, to the shape closest to
% xi_r with delta = restoreTarget*deltaMax,
%   xi = xi_r - (delta_r - restoreTarget*deltaMax)*dDelta_r'/|dDelta_r|^2,
% then the iterations continue (no additional rebuild). If that shape is
% outside the bounds or the trust region, the shape moves back halfway to
% the last feasible rebuild and the model is rebuilt there. xi0 must be
% feasible (delta(xi0) < deltaMax).
%
% INPUTS:
% (1) model:    function handle [delta, dDelta] = model(xi): deflection
%               (positive) and its gradient [1 x m] at the shape xi (PROM
%               rebuild, or beam theory)
% (2) deltaMax: deflection limit
% (3) xi0:      [m x 1] feasible initial shape
% (4) opt:      struct with fields gStepSize, muBound, muDelta, xiMax
%               (scalar or [m x 1]), nRebuild, rebuildThreshold,
%               maxIteration, convCrit, and optionally convCritRel
%               (default 2e-3), fracBoundary (default 0.95),
%               restoreTarget (default 0.98), area, dArea
%               (function handles of the objective and its gradient,
%               default W*H/(W0*H0) = prod(1 + xi))
%
% OUTPUTS:
% (1) out:      struct with the evolution over the iterations: xi, L (cost),
%               area, delta (model), rebuildIdx, deltaRebuild, tau
%               (fraction to the boundary), nHalve (backtracking halvings),
%               nRestore (restoration steps), and xiStar, nIt, nModel
%               (number of model calls), time
%
% Last modified: 04/12/2026, Mathieu Dubied, ETH Zurich

function out = optimise_shape_beam_static(model, deltaMax, xi0, opt)

    tStart = tic;
    m = numel(xi0);
    if isfield(opt, 'area')
        area = opt.area; dArea = opt.dArea;
    else
        area = @(xi) prod(1 + xi);
        dArea = @(xi) prod(1 + xi)./(1 + xi);
    end
    if ~isfield(opt, 'convCritRel'), opt.convCritRel = 2e-3; end
    if ~isfield(opt, 'fracBoundary'), opt.fracBoundary = 0.95; end
    if ~isfield(opt, 'restoreTarget'), opt.restoreTarget = 0.98; end
    xiMax = opt.xiMax.*ones(m, 1);
    mu = [opt.muBound*ones(2*m, 1); opt.muDelta];
    cost = @(xi, d) area(xi) - sum(log(xiMax - xi) + log(xiMax + xi))/opt.muBound ...
        - log(1 - d/deltaMax)/opt.muDelta;

    xi = xi0;
    [deltaR, dDeltaR] = model(xi); nModel = 1;
    if deltaR >= deltaMax, error('optimise_shape_beam_static: infeasible xi0'); end
    xiR = xi; xiFeas = xi; lastRebuild = 0; feasR = true;
    out.rebuildIdx = 0; out.deltaRebuild = deltaR;
    d = deltaR;
    out.xi = xi; out.L = cost(xi, d); out.area = area(xi); out.delta = d;
    out.tau = []; out.nHalve = []; out.nRestore = 0;

    for k = 1:opt.maxIteration
        % rebuild _________________________________________________________
        if k - lastRebuild >= opt.nRebuild || any(abs(xi - xiR) > 0.9*opt.rebuildThreshold)
            [deltaR, dDeltaR] = model(xi); nModel = nModel + 1;
            xiR = xi; lastRebuild = k; feasR = deltaR < deltaMax;
            out.rebuildIdx(end+1) = k - 1; out.deltaRebuild(end+1) = deltaR;
            if feasR
                xiFeas = xi;
            else
                % infeasible: restoration step with the model of this rebuild
                xiRest = xi - (deltaR - opt.restoreTarget*deltaMax)*dDeltaR.'/(dDeltaR*dDeltaR.');
                if all(abs(xiRest) < xiMax) && all(abs(xiRest - xiR) < opt.rebuildThreshold)
                    xi = xiRest; out.nRestore = out.nRestore + 1;
                else                        % back to the last feasible shape
                    while deltaR >= deltaMax
                        xi = (xi + xiFeas)/2;
                        [deltaR, dDeltaR] = model(xi); nModel = nModel + 1;
                    end
                    xiR = xi; xiFeas = xi; feasR = true;
                    out.rebuildIdx(end+1) = k - 1; out.deltaRebuild(end+1) = deltaR;
                end
            end
        end

        % gradient (first-order model) ____________________________________
        d = deltaR + dDeltaR*(xi - xiR);
        g = dArea(xi) + (1./(xiMax - xi) - 1./(xiMax + xi))/opt.muBound ...
            + dDeltaR.'/(deltaMax - d)/opt.muDelta;

        % step ____________________________________________________________
        % constraints A*xi <= b: bounds and linearised deflection limit
        A = [eye(m); -eye(m); dDeltaR];
        b = [xiMax; xiMax; deltaMax - deltaR + dDeltaR*xiR];
        s = b - A*xi;                       % distances to the constraints
        Hb = A.'*(A./(mu.*s.^2));           % barrier curvature
        dxi = -((eye(m)/opt.gStepSize + Hb) \ g);
        Atr = [A; eye(m); -eye(m)];         % + trust region of the first-order model
        btr = [b; xiR + opt.rebuildThreshold; opt.rebuildThreshold - xiR];
        tau = fraction_to_boundary(Atr, btr, xi, dxi, opt.fracBoundary);
        dxi = tau*dxi;
        Lk = cost(xi, d);
        for j = 1:30                        % backtracking
            xiNew = xi + dxi;
            if cost(xiNew, deltaR + dDeltaR*(xiNew - xiR)) <= Lk + 1e-4*g.'*dxi, break, end
            dxi = dxi/2;
        end
        out.tau(end+1) = tau; out.nHalve(end+1) = j - 1;

        % convergence (accepted only right after a feasible rebuild) ______
        dNew = deltaR + dDeltaR*(xiNew - xiR);
        LNew = cost(xiNew, dNew);
        converged = norm(xiNew - xi) < opt.convCrit || ...
            (numel(out.L) >= 7 && abs(LNew - out.L(end-5)) < opt.convCritRel*abs(LNew));
        if converged && (lastRebuild ~= k || ~feasR)
            converged = false; lastRebuild = -Inf;  % rebuild first, then check again
        end
        xi = xiNew; d = dNew;
        out.xi(:, end+1) = xi; out.L(end+1) = LNew;
        out.area(end+1) = area(xi); out.delta(end+1) = d;
        if converged, break, end
    end
    out.xiStar = xi;
    out.nIt = k;
    out.nModel = nModel;
    out.time = toc(tStart);
end
