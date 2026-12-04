% optimise_shape_beam_dynamic
%
% Synthax:
% out = optimise_shape_beam_dynamic(model, wTarget, xi0, opt)
%
% Description: Shape optimisation of the clamped beam with a trajectory
% cost (shape identification from the tip motion), with the structure of
% optimise_shape_3D.m (fish) and the step of optimise_shape_beam_static.m:
% gradient descent with log barriers on the bounds, first-order trajectory
% update between model rebuilds (w ~ w_r + dW_r*(xi - xi_r), as
% eta ~ eta_0 + S*dxi for the fish), rebuild every nRebuild iterations or
% when xi moved more than 90 % of rebuildThreshold since the last rebuild.
%   minimise   L(xi) = mean((w(t) - wTarget(t)).^2)/mean(wTarget.^2)
%                      - 1/muBound * sum(log(xiMax -+ xi))
% Step: barrier scaling dxi = -(I/gStepSize + Hb)\g (Hb: curvature of the
% bound barriers), fraction to the boundary (fraction_to_boundary.m) of
% the bounds and of the trust region |xi - xi_r| <= rebuildThreshold of
% the first-order model, and backtracking on the first-order cost (Armijo). Stopping: step shorter
% than convCrit, or relative cost change over the last 6 iterations below
% convCritRel; accepted only right after a rebuild.
%
% INPUTS:
% (1) model:    function handle [w, dW] = model(xi): tip trajectory [1 x nT]
%               and its sensitivity [m x nT] at the shape xi (PROM rebuild)
% (2) wTarget:  [1 x nT] target tip trajectory
% (3) xi0:      [m x 1] initial shape
% (4) opt:      struct with fields gStepSize, muBound, xiMax, nRebuild,
%               rebuildThreshold, maxIteration, convCrit, and optionally
%               convCritRel (default 2e-3), fracBoundary (default 0.95)
%
% OUTPUTS:
% (1) out:      struct with the evolution over the iterations: xi, L (cost
%               with barriers), J (trajectory misfit), rebuildIdx, tau,
%               nHalve, and xiStar, nIt, nModel (number of model calls), time
%
% Last modified: 04/12/2026, Mathieu Dubied, ETH Zurich

function out = optimise_shape_beam_dynamic(model, wTarget, xi0, opt)

    tStart = tic;
    m = numel(xi0);
    if ~isfield(opt, 'convCritRel'), opt.convCritRel = 2e-3; end
    if ~isfield(opt, 'fracBoundary'), opt.fracBoundary = 0.95; end
    xiMax = opt.xiMax.*ones(m, 1);
    scale = mean(wTarget.^2);
    misfit = @(w) mean((w - wTarget).^2)/scale;
    barrier = @(xi) -sum(log(xiMax - xi) + log(xiMax + xi))/opt.muBound;
    A = [eye(m); -eye(m)];          % bounds A*xi <= b
    b = [xiMax; xiMax];

    xi = xi0;
    [wR, dWR] = model(xi); nModel = 1;
    xiR = xi; lastRebuild = 0;
    out.rebuildIdx = 0;
    out.xi = xi; out.J = misfit(wR); out.L = out.J + barrier(xi);
    out.tau = []; out.nHalve = [];

    for k = 1:opt.maxIteration
        % rebuild _________________________________________________________
        if k - lastRebuild >= opt.nRebuild || any(abs(xi - xiR) > 0.9*opt.rebuildThreshold)
            [wR, dWR] = model(xi); nModel = nModel + 1;
            xiR = xi; lastRebuild = k;
            out.rebuildIdx(end+1) = k - 1;
        end

        % gradient (first-order trajectory) _______________________________
        cost = @(x) misfit(wR + (x - xiR).'*dWR) + barrier(x);
        wk = wR + (xi - xiR).'*dWR;
        g = 2*dWR*(wk - wTarget).'/numel(wTarget)/scale ...
            + (1./(xiMax - xi) - 1./(xiMax + xi))/opt.muBound;

        % step ____________________________________________________________
        Hb = diag(1./(opt.muBound*(xiMax - xi).^2) + 1./(opt.muBound*(xiMax + xi).^2));
        dxi = -((eye(m)/opt.gStepSize + Hb) \ g);
        Atr = [A; eye(m); -eye(m)];         % + trust region of the first-order model
        btr = [b; xiR + opt.rebuildThreshold; opt.rebuildThreshold - xiR];
        tau = fraction_to_boundary(Atr, btr, xi, dxi, opt.fracBoundary);
        dxi = tau*dxi;
        Lk = cost(xi);
        for j = 1:30                        % backtracking
            xiNew = xi + dxi;
            if cost(xiNew) <= Lk + 1e-4*g.'*dxi, break, end
            dxi = dxi/2;
        end
        out.tau(end+1) = tau; out.nHalve(end+1) = j - 1;

        % convergence (accepted only right after a rebuild) _______________
        LNew = cost(xiNew);
        converged = norm(xiNew - xi) < opt.convCrit || ...
            (numel(out.L) >= 7 && abs(LNew - out.L(end-5)) < opt.convCritRel*abs(LNew));
        if converged && lastRebuild ~= k
            converged = false; lastRebuild = -Inf;  % rebuild first, then check again
        end
        xi = xiNew;
        out.xi(:, end+1) = xi; out.J(end+1) = misfit(wR + (xi - xiR).'*dWR);
        out.L(end+1) = LNew;
        if converged, break, end
    end
    out.xiStar = xi;
    out.nIt = k;
    out.nModel = nModel;
    out.time = toc(tStart);
end
