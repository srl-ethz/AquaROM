% optimise_shape_3D
%
% Description: Implementation of the (shape) optimisation pipeline
% presented in the paper: gradient descent on the cost with log barriers
% for the constraints A*xi <= b, first-order solution between PROM
% rebuilds (eta ~ eta_0 + S*(xi - xi_r)), rebuild every nRebuild
% iterations or when xi moved more than 90 % of rebuildThreshold since the
% last rebuild. Step:
%   - barrier scaling: dxi = -(I/gStepSize + Hb)\(nabla L), with Hb the
%     curvature of the log barriers (Hb ~ 0 far from the constraints: fixed
%     gradient step; near a constraint the step is damped along its normal)
%   - fraction to the boundary (fraction_to_boundary.m): the step is
%     shortened so that xi stays strictly inside the constraints and the
%     trust region |xi - xi_r| <= rebuildThreshold of the first-order
%     solution
%   - backtracking: the step is halved while the cost (first-order
%     solution) does not decrease enough (Armijo)
% Stopping: parameter change below convCrit, or relative change of the
% cost over the last 6 iterations below convCritRel.
%
% INPUTS: 
% (1) myElementConstructor: defines the type of element and material
%                           properties
% (2) nset:                 set of element to apply boundary conditions             
% (3) nodes:                nodes and their coordinates
% (4) elements:             elements described by their nodes
% (5) muscleBoudnaries:     boundaries of the muscles, along the x axis
% (6) kActu:                multiplicative factor for the actuation forces
% (7) U:                    shape variation basis
% (8) h:                    time step for time integration
% (9) tmax:                 simulation for [0,tmax]
% (10)-(11) A,b             constraints on xi of the form Axi<b
%
% possible additional name-value pair arguments
% (12) maxIteration:maximum number of iterations
% (13) convCrit:    convergence criterium. Norm between two successive
%                   optimal paramter vectors
%      convCritRel: convergence criterium on the relative change of the
%                   cost over the last 6 iterations (default 2e-3)
% (14) FORMULATION: order of the Neumann approximation (N0/N1/N1t)
% (15) VOLUME:      integration over defected (1) or nominal volume (0)
% (16) USEJULIA:    use of JULIA (1) for the computation of internal forces
%                   tensors
% (17) barrierParam:parameter to scale the barrier function for the 
%                   constraints (1/barrierParam)
% (18) gStepSize:   step size used in the gradient descent algorithm
% (19) nRebuild:    number of step between each re-build of a PROM
% (20) rebuildThreshold: rebuild when xi moved more than 90 % of it since
%                   the last rebuild; trust region of the first-order
%                   solution
%
% OUTPUTS: out, a struct with the following fields:
% (1) exitMsg       exit message with reasons for convergence
% (2) xiStar:       optimal shape parameter(s) (scalar or vector)
% (3) xiEvo:        evolution of the optimal shape parameter(s)
% (4) LEvo:         evolution of the cost function values
% (5) LwoBEvo:      evolution of the cost function values without barrier
%                   function part
% (6) xEvo:         evolution of the swimming distance
% (7) nablaEvo      evolution of the gradient (no weighting)
% (8) nablaWEvo     evolution of the scaled gradient, -dxi/gStepSize
% (8) nIt:          number of iterations
% (9) rebuildIdx:   indexes of the iterations at which a model re-build was
%                   performed (PROM build)
%
% Last modified: 04/12/2026, Mathieu Dubied, ETH Zurich

function out = optimise_shape_3D(myElementConstructor,nset,nodes,elements, ...
                             muscleBoundaries,kActu,U,h,tmax,A,b,varargin)

    % parse input
    [maxIteration,convCrit,convCritRel,barrierParam,gStepSize,nRebuild,...
        rebuildThreshold,wSize,FORMULATION,VOLUME,USEJULIA, ...
        paramInit] = parse_inputs(varargin{:});

    fprintf('**************************************\n')
    fprintf('Solving for the nominal structure...\n')
    fprintf('**************************************\n')

    xi_k = zeros(size(U,2),1);
    xiRebuild_k = zeros(size(U,2),1);
    xiEvo = xi_k;
    xiRebuildEvo = xiRebuild_k;
    rebuildIdx = [];

    nParam = length(xi_k);

    % Mesh
            
    MeshNominal = Mesh(nodes);
    MeshNominal.create_elements_table(elements,myElementConstructor);
    volVector = compute_nominal_vol_per_element(MeshNominal,size(elements,1));
 
    for l=1:length(nset)
        MeshNominal.set_essential_boundary_condition([nset{l}],1:3,0)   
    end

    % build PROM
    fprintf('____________________\n')
    fprintf('Building nominal PROM ... \n')

    [V,PROM_Assembly,tensors_PROM,tailProperties,spineProperties,dragProperties,actuTop,actuBottom] = ...
    build_PROM_3D(MeshNominal,nodes,elements,muscleBoundaries,U,USEJULIA,VOLUME,FORMULATION, 'nomVolVector', volVector); 
    
    % store dorsal nodes for future use
    dorsalNodesStructFromUser.matchedDorsalNodesIdx = spineProperties.dorsalNodeIdx;
    dorsalNodesStructFromUser.dorsalNodesElementsVec = spineProperties.dorsalNodesElementVec;
    dorsalNodesStructFromUser.matchedDorsalNodesZPos = spineProperties.zPos;
    
    if ~isempty(paramInit)   % re-build a PROM for non-nominal initial shape
        xi_k = paramInit;
        xiEvo = xi_k;
        xiRebuildEvo = xi_k;
        
        % update nominal mesh nodes according to non-zero initialization
        df = U*xi_k;                       % displacement fields introduced by defects
        ddf = [df(1:3:end) df(2:3:end) df(3:3:end)]; 
        nodes_defected = nodes + ddf;    % nominal + d ---> defected 
        svMesh = Mesh(nodes_defected);
        svMesh.create_elements_table(elements,myElementConstructor);
        for l=1:length(nset)
            svMesh.set_essential_boundary_condition([nset{l}],1:3,0)   
        end
        fprintf('____________________\n')
        fprintf('Non-zero parameters initialization - building PROM ... \n')
        [V,PROM_Assembly,tensors_PROM,tailProperties,spineProperties,dragProperties,actuTop,actuBottom] = ...
            build_PROM_3D(svMesh,nodes,elements,muscleBoundaries,U,...
            USEJULIA,VOLUME,FORMULATION, 'nomVolVector', volVector, 'dorsalNodes',dorsalNodesStructFromUser); 
    end
       
    % Solve EoMs
    tic 
    fprintf('____________________\n')
    fprintf('Solving EoMs...\n') 
    TI_NL_PROM = solve_EoMs_and_sensitivities(V,PROM_Assembly,tensors_PROM,tailProperties,spineProperties,dragProperties,actuTop,actuBottom,kActu,h,tmax);          
    toc
    nIt = 1;
    
    uTail = zeros(3,tmax/h);
    timePlot = linspace(0,tmax-h,tmax/h);
    x0Tail = min(nodes(:,1));
    for a=1:tmax/h
        uTail(:,a) = V(tailProperties.tailNode*3-2:tailProperties.tailNode*3,:)*TI_NL_PROM.Solution.q(:,a);
    end

    figure
    subplot(2,1,1);
    plot(timePlot,(x0Tail+uTail(1,:))*100,'DisplayName','k=0')
    hold on
    xlabel('Time [s]')
    ylabel('Tail x-position [cm]')
    legend('Location','northwest')
    subplot(2,1,2);
    plot(timePlot,uTail(2,:)*100,'DisplayName','k=0')
    hold on
    xlabel('Time [s]')
    ylabel('Tail y-position [cm]')
    legend('Location','southwest')
    drawnow
    
    % Retrieving solutions    
    eta = TI_NL_PROM.Solution.q;
    S = TI_NL_PROM.Solution.s;
    eta_0k = TI_NL_PROM.Solution.q;
    eta_k = eta;
    
    % computing initial cost function value
    fprintf('____________________\n')
    fprintf('Computing cost function...\n') 
    N = size(eta,2);
    [L,LwoB] = reduced_cost_function_w_constraints_TET4(xi_k,eta_k,V,A,b,barrierParam,wSize);  
   
    LEvo = L;
    LwoBEvo = LwoB;
    nablaEvo = zeros(size(A,2),1);
    nablaWEvo = zeros(size(A,2),1);
    xEvo = uTail(1,end);

    lastRebuild = 0;

    for k = 1:maxIteration
        fprintf('**************************************\n')
        fprintf('Optimization loop iteration: k= %d\n',k)
        fprintf('**************************************\n')

        % possible rebuilding of a PROM
        if check_cond_rebuild(k,lastRebuild,nRebuild,xiRebuild_k,0.9*rebuildThreshold,maxIteration)
            lastRebuild = k;
            rebuildIdx = [rebuildIdx, lastRebuild]; 
         
            % update defected mesh nodes
            df = U*xi_k;                       % displacement fields introduced by defects
            ddf = [df(1:3:end) df(2:3:end) df(3:3:end)]; 
            nodes_defected = nodes + ddf;    % nominal + d ---> defected 
            svMesh = Mesh(nodes_defected);
            svMesh.create_elements_table(elements,myElementConstructor);
            for l=1:length(nset)
                svMesh.set_essential_boundary_condition([nset{l}],1:3,0)   
            end

            % build PROM
            [V,PROM_Assembly,tensors_PROM,tailProperties,spineProperties,dragProperties,actuTop,actuBottom] = ...
                 build_PROM_3D(svMesh,nodes_defected,elements,muscleBoundaries,U,USEJULIA,VOLUME,FORMULATION,...
                                'dorsalNodes',dorsalNodesStructFromUser, 'nomVolVector', volVector);
                                                         
            xiRebuild_k = zeros(size(U,2),1);   % reset local xi to 0 as we rebuild the ROM
                        
            % solve EoMs to get updated nominal solutions eta and dot{eta} (on the deformed mesh
            tic 
            fprintf('____________________\n')
            fprintf('Solving EoMs and sensitivity...\n') 
            TI_NL_PROM = solve_EoMs_and_sensitivities(V,PROM_Assembly,tensors_PROM,tailProperties,spineProperties,dragProperties,actuTop,actuBottom,kActu,h,tmax);                        
            toc
            nIt = nIt+1;
                
            eta_0k = TI_NL_PROM.Solution.q;
            eta_k = TI_NL_PROM.Solution.q;
            S = TI_NL_PROM.Solution.s;
    
            N = size(eta_k,2);

            uTail = zeros(3,tmax/h);
            for a=1:tmax/h
                uTail(:,a) = V(tailProperties.tailNode*3-2:tailProperties.tailNode*3,:)*TI_NL_PROM.Solution.q(:,a);
            end 
            subplot(2,1,1);
            plot(timePlot,(x0Tail+uTail(1,:))*100,'DisplayName',strcat('k=',num2str(k)))
            legend
            drawnow
     
            subplot(2,1,2);
            plot(timePlot,uTail(2,:)*100,'DisplayName',strcat('k=',num2str(k)))
            legend
            drawnow
            
        else
            % approximate new solution under new xi, using sensitivity
            fprintf('____________________\n')
            fprintf('Approximating solutions...\n')
            eta_k = approximate_solution(eta_0k, S, xiRebuild_k);

            for a=1:tmax/h
                uTail(:,a) = V(tailProperties.tailNode*3-2:tailProperties.tailNode*3,:)*eta_k(:,a);
            end  
        end 

        % compute cost function and its gradient
        fprintf('____________________\n')
        fprintf('Computing cost function and its gradient...\n')   
        nablaLr = gradient_cost_function_w_constraints_TET4(xi_k,eta_k,S,V,A,b,barrierParam,wSize);
        [L,LwoB] = reduced_cost_function_w_constraints_TET4(xi_k,eta_k,V,A,b,barrierParam,wSize);

        LEvo = [LEvo, L];
        LwoBEvo = [LwoBEvo, LwoB];
        nablaEvo = [nablaEvo,nablaLr];
        xEvo = [xEvo,uTail(1,end)];
        
        % update optimal parameter
        fprintf('____________________\n')
        fprintf('Updating optimal parameter...\n')
        % step: barrier scaling dxi = -(I/gStepSize + Hb)\nabla L, with Hb
        % the curvature of the log barriers of the constraints A*xi <= b
        s = b - A*xi_k;
        Hb = A.'*(A./(barrierParam(:).*s.^2));
        dxi = -((eye(nParam)/gStepSize + Hb) \ nablaLr);
        % fraction to the boundary: xi stays strictly inside the constraints
        % and the trust region |xi - xi_r| <= rebuildThreshold of the
        % first-order model (xi_r: shape of the last rebuild)
        xiR = xi_k - xiRebuild_k;
        Atr = [A; eye(nParam); -eye(nParam)];
        btr = [b; xiR + rebuildThreshold; rebuildThreshold - xiR];
        dxi = fraction_to_boundary(Atr, btr, xi_k, dxi, 0.95)*dxi;
        % backtracking: step halved while the cost (first-order solution)
        % does not decrease enough (Armijo)
        for j = 1:30
            etaNew = approximate_solution(eta_0k, S, xiRebuild_k + dxi);
            LNew = reduced_cost_function_w_constraints_TET4(xi_k + dxi,etaNew,V,A,b,barrierParam,wSize);
            if LNew <= L + 1e-4*nablaLr.'*dxi, break, end
            dxi = dxi/2;
        end

        xi_k = xi_k + dxi
        xiRebuild_k = xiRebuild_k + dxi;
        nablaWEvo = [nablaWEvo, -dxi/gStepSize];

        xiEvo = [xiEvo,xi_k];
        xiRebuildEvo = [xiRebuildEvo,xiRebuild_k];

        % possible exit conditions: parameter change, or relative change of
        % the cost over the last 6 iterations
        if norm(xiEvo(:,end)-xiEvo(:,end-1)) < convCrit
            exitMsg = sprintf('Convergence criterion of %.3f (parameters) fulfilled\n',convCrit);
            break
        elseif length(LEvo) > 7 && abs(LEvo(end)-LEvo(end-6)) < convCritRel*abs(LEvo(end))
            exitMsg = sprintf('Convergence criterion of %.0e (relative cost) fulfilled\n',convCritRel);
            break
        end

        if k == maxIteration
            exitMsg = sprintf('Maximum number of %d iterations reached\n',maxIteration);
            
        end
    end
    
    xiStar = xi_k;
    
    out = wrap_output(exitMsg,xiStar,xiEvo,LEvo,LwoBEvo,xEvo,nablaEvo, ...
        nablaWEvo, nIt,rebuildIdx,xiRebuildEvo);

end

% Parse input _____________________________________________________________
function [maxIteration,convCrit,convCritRel,barrierParam,gStepSize, ...
    nRebuild,rebuildThreshold,wSize,FORMULATION,VOLUME,USEJULIA,...
    paramInit] = parse_inputs(varargin)
    defaultMaxIteration = 50;
    defaultConvCrit = 0.001;
    defaultConvCritRel = 2e-3;
    defaultBarrierParam = 500;
    defaultGStepSize = 0.1;
    defaultNRebuild = 10;
    defaultRebuildThreshold = 0.2;
    defaultWSize = 5;
    defaultFORMULATION = 'N1';
    defaultVOLUME = 1;
    defaultUSEJULIA = 0;
    defaultParamInit = [];
    p = inputParser;
    addParameter(p,'maxIteration',defaultMaxIteration, @(x)validateattributes(x, ...
                    {'numeric'},{'nonempty','integer','positive'}) );
    addParameter(p,'convCrit',defaultConvCrit,@(x)validateattributes(x, ...
                    {'numeric'},{'nonempty','positive'}) );
    addParameter(p,'convCritRel',defaultConvCritRel,@(x)validateattributes(x, ...
                    {'numeric'},{'nonempty','positive'}) );
    addParameter(p,'barrierParam',defaultBarrierParam,@(x)validateattributes(x, ...
                    {'numeric'},{'nonempty','positive'}) );
    addParameter(p,'gStepSize',defaultGStepSize,@(x)validateattributes(x, ...
                    {'numeric'},{'nonempty','positive'}) );
    addParameter(p,'nRebuild',defaultNRebuild,@(x)validateattributes(x, ...
                    {'numeric'},{'nonempty','positive'}) );
    addParameter(p,'rebuildThreshold',defaultRebuildThreshold,@(x)validateattributes(x, ...
                    {'numeric'},{'nonempty','positive'}) );
    addParameter(p,'wSize',defaultWSize,@(x)validateattributes(x, ...
                    {'numeric'},{'nonempty'}) );
    addParameter(p,'FORMULATION',defaultFORMULATION,@(x)validateattributes(x, ...
                    {'char'},{'nonempty'}))
    addParameter(p,'VOLUME',defaultVOLUME,@(x)validateattributes(x, ...
                    {'numeric'},{'nonempty'}) );
    addParameter(p,'USEJULIA',defaultUSEJULIA,@(x)validateattributes(x, ...
                    {'numeric'},{'nonempty'}) );
    addParameter(p, 'paramInit', defaultParamInit, ...
                    @(x) isempty(x) || (isnumeric(x) && isvector(x)));
    
    parse(p,varargin{:});
    
    maxIteration = p.Results.maxIteration;
    convCrit = p.Results.convCrit;
    convCritRel = p.Results.convCritRel;
    barrierParam = p.Results.barrierParam;
    gStepSize = p.Results.gStepSize;
    nRebuild = p.Results.nRebuild;
    rebuildThreshold = p.Results.rebuildThreshold;
    wSize = p.Results.wSize;
    FORMULATION = p.Results.FORMULATION;
    VOLUME = p.Results.VOLUME;
    USEJULIA = p.Results.USEJULIA;
    paramInit = p.Results.paramInit;
end

% First-order solution ____________________________________________________
function eta = approximate_solution(eta0, S, dxi)
    % eta ~ eta_0 + S*dxi (S: [n x m x N] trajectory sensitivity)
    if numel(dxi) > 1
        eta = eta0 + double(ttv(tensor(S),dxi,2));
    else
        eta = eta0 + S*dxi;
    end
end

% Check condition for rebuild _____________________________________________
function cond = check_cond_rebuild(k,lastRebuild,nRebuild, xiRebuild_k, ...
                                    rebuildThreshold,maxIteration)
    cond = 0;

    if mod(k-lastRebuild,nRebuild) == 0 
        cond = 1;
        fprintf('____________________\n')
        fprintf('Rebuilding PROM (max lin. iterations) ...\n')
    elseif any(abs(xiRebuild_k) > rebuildThreshold)
        cond = 1;
        criticalParams = find(abs(xiRebuild_k) > rebuildThreshold);
        fprintf('____________________\n')
        fprintf('Rebuilding PROM (delta xi>threshold) for \n') 
        fprintf(' xi%.0f \n', criticalParams) 
    end
    
end

% Wrap output _____________________________________________________________
function out = wrap_output(exitMsg,xiStar,xiEvo,LEvo,LwoBEvo,xEvo, ...
    nablaEvo,nablaWEvo,nIt,rebuildIdx,xiRebuildEvo)

    out = struct();
    
    out.exitMsg     = exitMsg;
    out.xiStar      = xiStar;
    out.xiEvo       = xiEvo;
    out.LEvo        = LEvo;
    out.LwoBEvo     = LwoBEvo;
    out.xEvo        = xEvo;
    out.nablaEvo    = nablaEvo;
    out.nablaWEvo   = nablaWEvo;
    out.nIt         = nIt;
    out.rebuildIdx  = rebuildIdx;
    out.xiRebuildEvo = xiRebuildEvo;
    
    fprintf('%s\n', exitMsg);
end

