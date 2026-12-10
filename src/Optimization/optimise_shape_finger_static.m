% optimise_shape_finger_static
%
% Synthax:
% out = optimise_shape_finger_static(model, deltaMax, xi0, opt)
%
% Description: Shape optimisation of the soft finger (B_finger_force.m):
% static cost J with an optional static constraint delta <= deltaMax
% (deltaMax = Inf: bounds only), with the step rule of
% optimise_shape_beam_static.m:
%   minimise   L(xi) = J(xi)
%                      - 1/muBound * sum(log(xiMax -+ xi))   (bounds)
%                      - 1/muDelta * log(1 - delta(xi)/deltaMax)
% The model is rebuilt at xi_r every nRebuild iterations or when xi moved
% more than 90 % of rebuildThreshold since the last rebuild. Between
% rebuilds, J and its gradient come from the first-order model of the
% rebuild (model.approx, e.g. first-order displacements of the PROM) and
% delta(xi) ~ delta_r + dDelta_r*(xi - xi_r).
% Step:
%   - barrier scaling: dxi = -(I/gStepSize + Hb)\g, with Hb the curvature
%     of the log barriers, Hb = sum_i a_i*a_i'/(mu_i*s_i^2) (a_i:
%     constraint row, s_i: distance to the constraint)
%   - fraction to the boundary (fraction_to_boundary.m) of the bounds,
%     the linearised constraint and the trust region
%     |xi - xi_r| <= rebuildThreshold of the first-order model
%   - backtracking: the step is halved while the cost (first-order model)
%     does not decrease enough (Armijo)
% Stopping: step shorter than convCrit, or relative cost change over the
% last 6 iterations below convCritRel; accepted only right after a
% rebuild at a feasible shape, or when the step back after an infeasible
% rebuild returns within 5*convCrit of the last feasible rebuild (converged
% on the constraint). Without convergence after maxIteration,
% the result is the feasible rebuild shape with the lowest cost.
% Rebuild at an infeasible shape (delta_r >= deltaMax): restoration step
% with the first-order model of that rebuild, to the shape closest to
% xi_r with delta = restoreTarget*deltaMax,
%   xi = xi_r - (delta_r - restoreTarget*deltaMax)*dDelta_r'/|dDelta_r|^2,
% then the iterations continue (no additional rebuild). If that shape is
% outside the bounds or the trust region (or restoreModel = false), the
% shape moves back halfway to the last feasible rebuild and the model is
% rebuilt there. xi0 must be
% feasible (delta(xi0) < deltaMax).
%
% INPUTS:
% (1) model:    function handle mdl = model(xi), model rebuilt at the
%               shape xi, struct with fields
%               .approx   function handle [J, dJ] = approx(xiNew), cost
%                         and gradient [m x 1] from the first-order model
%                         of the rebuild (approx(xi) = cost at xi)
%               .delta    constraint value at xi (not needed if
%                         deltaMax = Inf)
%               .dDelta   [1 x m] its gradient (not needed if
%                         deltaMax = Inf)
% (2) deltaMax: constraint limit (Inf: no constraint)
% (3) xi0:      [m x 1] feasible initial shape
% (4) opt:      struct with fields gStepSize, muBound, muDelta, xiMax
%               (scalar or [m x 1]), nRebuild, rebuildThreshold,
%               maxIteration, convCrit, and optionally convCritRel
%               (default 2e-3), fracBoundary (default 0.95),
%               restoreTarget (default 0.98), restoreModel (default
%               true), verbose (default true: one line per model rebuild)
%
% OUTPUTS:
% (1) out:      struct with the evolution over the iterations: xi, L (cost
%               with barriers), J, delta (model), rebuildIdx, xiRebuild,
%               JRebuild,
%               deltaRebuild, tau (fraction to the boundary), nHalve
%               (backtracking halvings), nRestore (restoration steps), and
%               xiStar, converged, nIt, nModel (number of model builds),
%               time
%
% Last modified: 08/12/2026, Mathieu Dubied, ETH Zurich

function out = optimise_shape_finger_static(model, deltaMax, xi0, opt)

    tStart = tic;
    m = numel(xi0);
    if isinf(deltaMax)                      % no constraint: delta = 0 < deltaMax
        model = @(xi) setfield(setfield(model(xi), 'delta', 0), 'dDelta', zeros(1, m)); %#ok<SFLD>
    end
    if ~isfield(opt, 'convCritRel'), opt.convCritRel = 2e-3; end
    if ~isfield(opt, 'fracBoundary'), opt.fracBoundary = 0.95; end
    if ~isfield(opt, 'restoreTarget'), opt.restoreTarget = 0.98; end
    if ~isfield(opt, 'verbose'), opt.verbose = true; end
    if ~isfield(opt, 'restoreModel'), opt.restoreModel = true; end
    report = @(k, xi, J, d, note) opt.verbose && fprintf( ...
        'it %3d | rebuild xi = %s | J %8.3f | delta %6.2f | %s\n', k, mat2str(round(xi.', 3)), J, d, note);
    xiMax = opt.xiMax.*ones(m, 1);
    mu = [opt.muBound*ones(2*m, 1); opt.muDelta];
    barrier = @(xi, d) - sum(log(xiMax - xi) + log(xiMax + xi))/opt.muBound ...
        - log(1 - d/deltaMax)/opt.muDelta;

    xi = xi0;
    mdl = model(xi); nModel = 1;
    if mdl.delta >= deltaMax, error('optimise_shape_finger_static: infeasible xi0'); end
    xiR = xi; xiFeas = xi; lastRebuild = 0; feasR = true;
    J = mdl.approx(xi);
    report(0, xi, J, mdl.delta, 'initial');
    out.rebuildIdx = 0; out.xiRebuild = xi; out.JRebuild = J; out.deltaRebuild = mdl.delta;
    d = mdl.delta;
    out.xi = xi; out.L = J + barrier(xi, d); out.J = J; out.delta = d;
    out.tau = []; out.nHalve = []; out.nRestore = 0;

    converged = false;
    for k = 1:opt.maxIteration
        % rebuild _________________________________________________________
        if k - lastRebuild >= opt.nRebuild || any(abs(xi - xiR) > 0.9*opt.rebuildThreshold)
            mdl = model(xi); nModel = nModel + 1;
            xiR = xi; lastRebuild = k; feasR = mdl.delta < deltaMax;
            out.rebuildIdx(end+1) = k - 1;
            out.xiRebuild(:, end+1) = xi; out.JRebuild(end+1) = mdl.approx(xi); out.deltaRebuild(end+1) = mdl.delta;
            notes = {'infeasible', 'feasible'};
            report(k - 1, xi, out.JRebuild(end), mdl.delta, notes{feasR + 1});
            if feasR
                xiFeas = xi;
            else
                % infeasible: restoration step with the model of this rebuild
                xiRest = xi - (mdl.delta - opt.restoreTarget*deltaMax)*mdl.dDelta.'/(mdl.dDelta*mdl.dDelta.');
                if opt.restoreModel && all(abs(xiRest) < xiMax) && all(abs(xiRest - xiR) < opt.rebuildThreshold)
                    xi = xiRest; out.nRestore = out.nRestore + 1;
                    report(k - 1, xi, NaN, opt.restoreTarget*deltaMax, 'infeasible: restoration step (model)');
                else                        % back to the last feasible shape
                    xiFeasOld = xiFeas;
                    while mdl.delta >= deltaMax
                        xi = (xi + xiFeas)/2;
                        mdl = model(xi); nModel = nModel + 1;
                    end
                    xiR = xi; xiFeas = xi; feasR = true;
                    out.rebuildIdx(end+1) = k - 1;
                    out.xiRebuild(:, end+1) = xi; out.JRebuild(end+1) = mdl.approx(xi); out.deltaRebuild(end+1) = mdl.delta;
                    report(k - 1, xi, out.JRebuild(end), mdl.delta, 'infeasible: back towards the last feasible shape');
                    % back at the last feasible shape: converged on the constraint
                    if norm(xi - xiFeasOld) < 5*opt.convCrit
                        converged = true;
                        break
                    end
                end
            end
        end

        % gradient (first-order model) ____________________________________
        d = mdl.delta + mdl.dDelta*(xi - xiR);
        [J, dJ] = mdl.approx(xi);
        g = dJ + (1./(xiMax - xi) - 1./(xiMax + xi))/opt.muBound ...
            + mdl.dDelta.'/(deltaMax - d)/opt.muDelta;

        % step ____________________________________________________________
        % constraints A*xi <= b: bounds and linearised constraint
        A = [eye(m); -eye(m); mdl.dDelta];
        b = [xiMax; xiMax; deltaMax - mdl.delta + mdl.dDelta*xiR];
        s = b - A*xi;                       % distances to the constraints
        Hb = A.'*(A./(mu.*s.^2));           % barrier curvature
        dxi = -((eye(m)/opt.gStepSize + Hb) \ g);
        Atr = [A; eye(m); -eye(m)];         % + trust region of the first-order model
        btr = [b; xiR + opt.rebuildThreshold; opt.rebuildThreshold - xiR];
        tau = fraction_to_boundary(Atr, btr, xi, dxi, opt.fracBoundary);
        dxi = tau*dxi;
        Lk = J + barrier(xi, d);
        for j = 1:30                        % backtracking
            xiNew = xi + dxi;
            dNew = mdl.delta + mdl.dDelta*(xiNew - xiR);
            JNew = mdl.approx(xiNew);
            LNew = JNew + barrier(xiNew, dNew);
            if LNew <= Lk + 1e-4*g.'*dxi, break, end
            dxi = dxi/2;
        end
        out.tau(end+1) = tau; out.nHalve(end+1) = j - 1;

        % convergence (accepted only right after a feasible rebuild) ______
        converged = norm(xiNew - xi) < opt.convCrit || ...
            (numel(out.L) >= 7 && abs(LNew - out.L(end-5)) < opt.convCritRel*abs(LNew));
        if converged && (lastRebuild ~= k || ~feasR)
            converged = false; lastRebuild = -Inf;  % rebuild first, then check again
        end
        xi = xiNew; d = dNew;
        out.xi(:, end+1) = xi; out.L(end+1) = LNew;
        out.J(end+1) = JNew; out.delta(end+1) = d;
        if converged, break, end
    end
    out.xiStar = xi;
    out.converged = converged;
    if ~converged                           % best feasible rebuild
        Jfeas = out.JRebuild; Jfeas(out.deltaRebuild >= deltaMax) = Inf;
        [~, iBest] = min(Jfeas);
        out.xiStar = out.xiRebuild(:, iBest);
    end
    if opt.verbose && converged
        fprintf('converged after %d iterations, %d model builds\n', k, nModel);
    elseif opt.verbose
        fprintf('maxIteration reached, %d model builds, best feasible rebuild [%+.3f %+.3f]\n', ...
            nModel, out.xiStar(1), out.xiStar(min(2, end)));
    end
    out.nIt = k;
    out.nModel = nModel;
    out.time = toc(tStart);
end
