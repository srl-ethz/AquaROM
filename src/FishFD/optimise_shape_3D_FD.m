% optimise_shape_3D_FD
%
% Synthax:
% out = optimise_shape_3D_FD(myElementConstructor,nset,nodes,elements, ...
%           muscleBoundaries,kActu,U,h,tmax,A,b,epsFD,opt)
%
% Description: Finite-difference counterpart of optimise_shape_3D.m (fish
% shape optimisation), for the comparison asked by the reviewer
% (examples/B_fish_FD_ROM_comparison.m). Same algorithm (gradient descent,
% log barriers, barrier-scaled step, fraction to the boundary of the
% constraints and of the trust region, backtracking, same rebuild and
% convergence criteria), but each PROM rebuild is
% replaced by geometry-specific ROMs (build_ROM_3D_FD.m) built and
% simulated at xi_r and xi_r +- epsFD*e_j (2m+1 ROMs, central differences):
%   c(xi) = -sum_{t=N-wSize}^{N} xDir'*V*eta(t)     (cost without barriers)
%   dc/dxi_j ~ (c(xi_r + epsFD e_j) - c(xi_r - epsFD e_j))/(2 epsFD)
% Between rebuilds the PROM pipeline extrapolates eta ~ eta_0 + S*dxi, so
% that its cost is linear in dxi with the constant gradient -xDir'*V*S;
% here the same first-order model is used: c ~ c_r + dc_r*dxi.
% optimise_shape_3D.m itself is not modified.
%
% INPUTS: (1)-(11) as optimise_shape_3D.m
% (12) epsFD:   finite difference step
% (13) opt:     struct with maxIteration, convCrit, convCritRel (default 2e-3),
%               barrierParam, gStepSize, nRebuild, rebuildThreshold, wSize,
%               USEJULIA, and optionally evaluate ([m x nShapes]: no
%               optimisation, out.cost = ROM cost at these shapes)
%
% OUTPUTS:
% (1) out:      as optimise_shape_3D.m (xiStar, xiEvo, LEvo, LwoBEvo,
%               nablaEvo, nIt = number of states where the model was
%               rebuilt, rebuildIdx), and nROM (ROM builds and
%               simulations), tROM (time per ROM build + simulation [s])
%
% Last modified: 04/12/2026, Mathieu Dubied, ETH Zurich

function out = optimise_shape_3D_FD(myElementConstructor,nset,nodes,elements, ...
                             muscleBoundaries,kActu,U,h,tmax,A,b,epsFD,opt)

    barrierParam = opt.barrierParam;
    m = size(U, 2);
    xi_k = zeros(m, 1);
    xiRebuild_k = zeros(m, 1);
    xiEvo = xi_k;
    xiRebuildEvo = xiRebuild_k;
    rebuildIdx = [];
    if ~isfield(opt, 'convCritRel'), opt.convCritRel = 2e-3; end
    tROM = [];

    % nominal mesh: element volumes and dorsal nodes (as optimise_shape_3D.m)
    MeshNominal = Mesh(nodes);
    MeshNominal.create_elements_table(elements, myElementConstructor);
    volVector = compute_nominal_vol_per_element(MeshNominal, size(elements, 1));
    [~, spineElements, ~, nodeIdxPosInElements] = find_spine_TET4(elements, nodes);
    [~, dorsal.matchedDorsalNodesIdx, dorsal.dorsalNodesElementsVec] = ...
        find_dorsal_nodes(elements, nodes, spineElements, nodeIdxPosInElements);

    % evaluation only: ROM cost at the shapes opt.evaluate [m x nShapes]
    if isfield(opt, 'evaluate')
        out.cost = arrayfun(@(i) rom_cost(opt.evaluate(:, i)), 1:size(opt.evaluate, 2));
        out.tROM = tROM;
        return
    end

    % nominal state
    [c_r, g_r] = cost_and_fd_gradient(xi_k);
    nIt = 1;
    L = c_r + barrier(xi_k);
    LEvo = L; LwoBEvo = c_r;
    nablaEvo = zeros(m, 1);
    nablaWEvo = zeros(m, 1);
    lastRebuild = 0;

    for k = 1:opt.maxIteration
        fprintf('FD optimisation, iteration k = %d\n', k)

        % possible rebuild (same criterion as optimise_shape_3D.m)
        if check_cond_rebuild(k, lastRebuild, opt.nRebuild, xiRebuild_k, 0.9*opt.rebuildThreshold, opt.maxIteration)
            lastRebuild = k;
            rebuildIdx = [rebuildIdx, lastRebuild]; %#ok<AGROW>
            [c_r, g_r] = cost_and_fd_gradient(xi_k);
            xiRebuild_k = zeros(m, 1);
            nIt = nIt + 1;
        end

        % cost and gradient (first-order model around the last rebuild)
        LwoB = c_r + g_r.'*xiRebuild_k;
        L = LwoB + barrier(xi_k);
        nablaLr = g_r + barrier_gradient(xi_k);
        LEvo = [LEvo, L]; LwoBEvo = [LwoBEvo, LwoB]; %#ok<AGROW>
        nablaEvo = [nablaEvo, nablaLr]; %#ok<AGROW>

        % step (as optimise_shape_3D.m): barrier scaling, fraction to the
        % boundary of the constraints and of the trust region, backtracking
        sDist = b - A*xi_k;
        Hb = A.'*(A./(barrierParam(:).*sDist.^2));
        dxi = -((eye(m)/opt.gStepSize + Hb) \ nablaLr);
        xiR = xi_k - xiRebuild_k;
        Atr = [A; eye(m); -eye(m)];
        btr = [b; xiR + opt.rebuildThreshold; opt.rebuildThreshold - xiR];
        dxi = fraction_to_boundary(Atr, btr, xi_k, dxi, 0.95)*dxi;
        for jj = 1:30
            LNew = c_r + g_r.'*(xiRebuild_k + dxi) + barrier(xi_k + dxi);
            if LNew <= L + 1e-4*nablaLr.'*dxi, break, end
            dxi = dxi/2;
        end
        xi_k = xi_k + dxi;
        xiRebuild_k = xiRebuild_k + dxi;
        nablaWEvo = [nablaWEvo, -dxi/opt.gStepSize]; %#ok<AGROW>
        xiEvo = [xiEvo, xi_k]; %#ok<AGROW>
        xiRebuildEvo = [xiRebuildEvo, xiRebuild_k]; %#ok<AGROW>

        % exit conditions (as optimise_shape_3D.m)
        if norm(xiEvo(:, end) - xiEvo(:, end-1)) < opt.convCrit
            exitMsg = sprintf('Convergence criterion of %.3f (parameters) fulfilled', opt.convCrit);
            break
        elseif length(LEvo) > 7 && abs(LEvo(end) - LEvo(end-6)) < opt.convCritRel*abs(LEvo(end))
            exitMsg = sprintf('Convergence criterion of %.0e (relative cost) fulfilled', opt.convCritRel);
            break
        end
        exitMsg = sprintf('Maximum number of %d iterations reached', opt.maxIteration);
    end
    fprintf('%s\n', exitMsg);

    out.exitMsg = exitMsg;
    out.xiStar = xi_k;
    out.xiEvo = xiEvo;
    out.LEvo = LEvo;
    out.LwoBEvo = LwoBEvo;
    out.nablaEvo = nablaEvo;
    out.nablaWEvo = nablaWEvo;
    out.nIt = nIt;
    out.rebuildIdx = rebuildIdx;
    out.xiRebuildEvo = xiRebuildEvo;
    out.nROM = numel(tROM);
    out.tROM = tROM;

    % NESTED FUNCTIONS ____________________________________________________
    function [c, g] = cost_and_fd_gradient(xi)
        % ROM cost at xi and central finite-difference gradient (2m+1 ROMs)
        c = rom_cost(xi);
        g = zeros(m, 1);
        for j = 1:m
            e = zeros(m, 1); e(j) = epsFD;
            g(j) = (rom_cost(xi + e) - rom_cost(xi - e))/(2*epsFD);
        end
        fprintf('FD state xi = %s: cost %.4f, gradient %s\n', mat2str(xi.', 4), c, mat2str(g.', 4));
    end

    function c = rom_cost(xi)
        % ROM built on the shape-varied mesh, simulated, cost without barriers
        tR = tic;
        df = U*xi;
        nodes_defected = nodes + [df(1:3:end) df(2:3:end) df(3:3:end)];
        svMesh = Mesh(nodes_defected);
        svMesh.create_elements_table(elements, myElementConstructor);
        for l = 1:length(nset)
            svMesh.set_essential_boundary_condition([nset{l}], 1:3, 0)
        end
        [V, ROM_Assembly, tensors_ROM, tailProperties, spineProperties, dragProperties, actuTop, actuBottom] = ...
            build_ROM_3D_FD(svMesh, nodes_defected, elements, muscleBoundaries, opt.USEJULIA, dorsal, volVector);
        TI = solve_EoMs(V, ROM_Assembly, tensors_ROM, tailProperties, spineProperties, dragProperties, ...
            actuTop, actuBottom, kActu, h, tmax);
        xDir = zeros(size(V, 1), 1); xDir(1:3:end) = 1;
        eta = TI.Solution.q;
        N = size(eta, 2);
        c = -sum(xDir.'*V*eta(:, N-opt.wSize:N));
        tROM(end+1) = toc(tR);
        fprintf('  ROM at xi = %s: cost %.4f (%.1f s)\n', mat2str(xi.', 4), c, tROM(end));
    end

    function B = barrier(xi)
        B = -sum(1./barrierParam(:).*log(-A*xi + b));
    end

    function dB = barrier_gradient(xi)
        dB = -A.'*(1./barrierParam(:)./(A*xi - b));
    end
end

% Functions of optimise_shape_3D.m (local there, copied) __________________
function cond = check_cond_rebuild(k, lastRebuild, nRebuild, xiRebuild_k, rebuildThreshold, maxIteration)
    cond = 0;
    if mod(k-lastRebuild, nRebuild) == 0
        cond = 1;
    elseif any(abs(xiRebuild_k) > rebuildThreshold)
        cond = 1;
    end
end
