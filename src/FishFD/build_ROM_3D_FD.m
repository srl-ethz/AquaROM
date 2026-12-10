% build_ROM_3D_FD
%
% Synthax:
% [V,ROM_Assembly,tensors_ROM,tailProperties,spineProperties,dragProperties,actuLeft,actuRight] = ...
%     build_ROM_3D_FD(Mesh,nodes,elements,muscleBoundaries,USEJULIA,dorsalNodes,nomVolVector)
%
% Description: Copy of build_ROM_3D.m (fish ROM, basis [rigid x, VM, MD])
% for the finite-difference comparison (examples/B_fish_FD_ROM_comparison.m),
% with the conventions of a PROM rebuild in optimise_shape_3D.m, so that the
% ROM built on a shape-varied mesh models the same physics as the PROM
% rebuilt there (at xi = 0):
%   - dorsal nodes of the nominal mesh (dorsalNodes, as 'dorsalNodes' of
%     build_PROM_3D.m), z positions taken on the current mesh
%   - actuation with the nominal element volumes (nomVolVector, as
%     'nomVolVector' of build_PROM_3D.m)
% Only the basis differs from the PROM (no shape sensitivities).
% build_ROM_3D.m itself is not modified.
%
% INPUTS (1)-(5) as build_ROM_3D.m, n_VMs = 1 and MDs_flag = 1 (as the
% fish PROM), and
% (6) dorsalNodes:  struct with matchedDorsalNodesIdx, dorsalNodesElementsVec
%                   (from the nominal PROM, optimise_shape_3D.m)
% (7) nomVolVector: nominal volume of the elements
%
% Original description (build_ROM_3D.m): Builds a ROM based on the nominal mesh
%
% INPUTS:
% (1) MeshNominal:  nominal mesh converted from Abaqus              
% (2) nodes:        nodes and their coordinates
% (3) elements:     elements and corresponding nodes
% (4) muscleBoudnaries: boundaries of the muscles, along the x axis
% (5) USEJULIA:     use of JULIA (1) for the computation of internal forces
%                   tensors 
% (6) n_VMs:        [Optional] number of vibration modes (VMs) to include
% (7) MDs_flag:     [Optional] include (1) or not (0) the modal derivatives
%
% OUTPUTS:
% (1) V:                    ROB    
% (2) ROM_Assembly:         ROM assembly
% (3) tensors_ROM:          (reduced) tensors for the internal forces 
% (4) tailProperties:       properties of the tail pressure force
%                           (matrices, tail elements etc.)
% (5) spineProperties:      properties of the spine change in momentum
%                           (tensor, spine elements etc.)
% (6) draProperties         properties of the form drag forces
% (7) actuLeft:             vectors and matrices related to the actuation
%                           muscle on the left (y>0)
% (8) actuRight:            vectors and matrices related to the actuation
%                           muscle on the right (y<0)
%
% Last modified: 02/12/2026, Mathieu Dubied, ETH Zürich

function [V,ROM_Assembly,tensors_ROM,tailProperties,spineProperties,dragProperties,actuLeft,actuRight] = ...
    build_ROM_3D_FD(MeshNominal,nodes,elements,muscleBoundaries,USEJULIA,dorsalNodes,nomVolVector)

    startROMBuilding = tic;
    n_VMs = 1;
    MDs_flag = 1;

    % 2D or 3D? ___________________________________________________________
    fishDim = size(nodes,2);

    % ASSEMBLY ____________________________________________________________
    NominalAssembly = Assembly(MeshNominal);
    Mn = NominalAssembly.mass_matrix();
    nNodes = size(nodes,1);
    u0 = zeros( MeshNominal.nDOFs, 1);
    [Kn,~] = NominalAssembly.tangent_stiffness_and_force(u0);
    % store matrices
    NominalAssembly.DATA.K = Kn;
    NominalAssembly.DATA.M = Mn;

    % DAMPING _____________________________________________________________ 
    alfa = 3.1;
    beta = 6.3*1e-6;
    Dn = alfa*Mn + beta*Kn; % Rayleigh damping 
    NominalAssembly.DATA.D = Dn;
    Dc = NominalAssembly.constrain_matrix(Dn);

    % ROB _________________________________________________________________
    
    % vibration modes
    Kc = NominalAssembly.constrain_matrix(Kn);
    Mc = NominalAssembly.constrain_matrix(Mn);
    [VMn,om] = eigs(Kc, Mc, n_VMs, 'SM');
    [f0n,ind] = sort(sqrt(diag(om))/2/pi);
    VMn = VMn(:,ind);
    for ii = 1:n_VMs
        VMn(:,ii) = VMn(:,ii)/max(sqrt(sum(VMn(:,ii).^2,2)));
    end
    VMn = NominalAssembly.unconstrain_vector(VMn);
    
    if ~isreal(VMn)
        fprintf('Modes contain non-real parts \n')
    end

    % modal derivatives
    if MDs_flag == 1
        [MDn, MDname] = modal_derivatives(NominalAssembly, elements, VMn);
    end
    
    % ROB formulation
    mSingle = [1 0 0];    % horizontal displacement, rigid body mode
    m1 = repmat(mSingle,1,nNodes)';
%     mSingle = [0 1 0];    % vertical displacement, rigid body mode
%     m2 = repmat(mSingle,1,nNodes)';
    
    if MDs_flag == 1
        V  = [m1,VMn MDn];
    else
        V = [m1, VMn];
    end
    V  = orth(V);
    

    % plot
%     mod = 1;
%     if fishDim == 2
%         elementPlot = elements(:,1:3);  % plot only corners (otherwise it's a mess)
%         v1 = reshape(VMn(:,mod), 2, []).';
%     else
%         elementPlot = elements(:,1:4); 
%         v1 = reshape(VMn(:,mod), 3, []).';
%     end
%     figure('units','normalized','position',[.2 .1 .6 .8])
%     PlotMesh(nodes, elementPlot, 0);
%     PlotFieldonDeformedMesh(nodes, elementPlot, v1, 'factor', max(nodes(:,2)));
%     title(['\Phi_' num2str(mod)])

    % reduced assembly
    ROM_Assembly = ReducedAssembly(MeshNominal, V);
    ROM_Assembly.DATA.M = ROM_Assembly.mass_matrix();  % reduced mass matrix 
    ROM_Assembly.DATA.C = V.'*Dn*V;    % reduced damping matrix, using C as needed by the residual function of Newmark integration
    ROM_Assembly.DATA.K = V.'*Kn*V;    % reduced stiffness matrix 

    % INTERNAL FORCES TENSORS _____________________________________________
    tensors_ROM = reduced_tensors_ROM(NominalAssembly, elements, V, USEJULIA);  
    
    % HYDRODYNAMIC FORCES _________________________________________________
    
    % find spine and tail elements
    if fishDim == 2
        [spineNodes, spineElements, spineElementWeights, nodeIdxPosInElements] = find_spine_TRI3(elements,nodes);
        [tailNode, tailElement, ~] = find_tail(elements,nodes,spineElements,nodeIdxPosInElements);
    else
        [spineNodes, spineElements, spineElementWeights, nodeIdxPosInElements] = find_spine_TET4(elements,nodes);
        [tailNode, tailElement, ~] = find_tail(elements,nodes,spineElements,nodeIdxPosInElements);
    end
    
    % get spine normalisation factors
    normalisationFactors = compute_normalisation_factors(nodes, elements, spineElements, nodeIdxPosInElements);
    wTail = normalisationFactors(tailElement);

    % get dorsal nodes: nominal ones, z on the current mesh (as build_PROM_3D.m)
    matchedDorsalNodesIdx = dorsalNodes.matchedDorsalNodesIdx;
    matchedDorsalNodesZPos = zeros(size(elements, 1), 1);
    for spElIdx = 1:length(spineElements)
        matchedDorsalNodesZPos(spineElements(spElIdx)) = nodes(matchedDorsalNodesIdx(spElIdx), 3);
    end

    % tail pressure force: get matrices
    [A,B] = compute_AB_tail_pressure_TET4(nodeIdxPosInElements(tailElement,:));
    nodesTailEl = elements(tailElement,:);
    iDOFs = [nodesTailEl(1)*3-2,nodesTailEl(1)*3-1,nodesTailEl(1)*3,...
             nodesTailEl(2)*3-2,nodesTailEl(2)*3-1,nodesTailEl(2)*3,...
             nodesTailEl(3)*3-2,nodesTailEl(3)*3-1,nodesTailEl(3)*3,...
             nodesTailEl(4)*3-2,nodesTailEl(4)*3-1,nodesTailEl(4)*3];
    VTail = V(iDOFs,:);
    R = [0 -1 0 0 0 0 0 0 0 0 0 0;
         1 0 0 0 0 0 0 0 0 0 0 0;
         0 0 0 0 0 0 0 0 0 0 0 0;
         0 0 0 0 -1 0 0 0 0 0 0 0;
         0 0 0 1 0 0 0 0 0 0 0 0;
         0 0 0 0 0 0 0 0 0 0 0 0;
         0 0 0 0 0 0 0 -1 0 0 0 0;
         0 0 0 0 0 0 1 0 0 0 0 0;
         0 0 0 0 0 0 0 0 0 0 0 0;
         0 0 0 0 0 0 0 0 0 0 -1 0;
         0 0 0 0 0 0 0 0 0 1 0 0;
         0 0 0 0 0 0 0 0 0 0 0 0];     % 90 degrees rotation counterclock-wise

    % tail pressure force: group tail quantities in a struct
    tailProperties.A = A;
    tailProperties.B = B;
    tailProperties.w = wTail;
    tailProperties.V = VTail;
    tailProperties.R = R;
    tailProperties.tailNode = tailNode;
    tailProperties.tailElement = tailElement;
    tailProperties.iDOFs = iDOFs;
    tailProperties.zDOFIdx = matchedDorsalNodesIdx(spineElements==tailElement)*3;
    tailProperties.z = matchedDorsalNodesZPos(tailElement);
    
    % spine momentum change tensor (reduced order)
    spineTensors = compute_spine_momentum_tensor_TET4(ROM_Assembly, spineElementWeights,nodeIdxPosInElements,normalisationFactors,matchedDorsalNodesZPos);
    spineProperties.tensors = spineTensors;
    spineProperties.spineNodes = spineNodes;
    spineProperties.spineElements = spineElements;
    spineProperties.nodeIdxPosInElements = nodeIdxPosInElements;
    spineProperties.dorsalNodeIdx = matchedDorsalNodesIdx;
    spineProperties.zPos = matchedDorsalNodesZPos;
     
    % drag force (reduced order)
    [~,~,skinElements, skinElementFaces] = getSkin3D_ext(elements);
    headNode = find_node(0,0,0,nodes);
    headxDOF = 3*headNode-2;
    VHead = V(headxDOF,:);
    rho = 1000;
    kFactor = 1.0;
    tensors_drag = compute_drag_tensors_ROM(ROM_Assembly, skinElements, skinElementFaces, kFactor*rho,VHead) ;
    dragProperties.tensors = tensors_drag;
    dragProperties.skinElements = skinElements;
    dragProperties.skinElementFaces = skinElementFaces;

    % ACTUATION FORCES ____________________________________________________
    
    [Lx,~,~] = mesh_dimensions_3D(nodes);
    nel = size(elements,1);
    actuationDirection = [1;0;0;0;0;0]; %[1;0;0]-->[1;0;0;0;0;0] (Voigt notation)

    % left muscle (y>0)
    leftMuscle = zeros(nel,1);
    for el=1:nel
        elementCenterY = (nodes(elements(el,1),2)+nodes(elements(el,2),2)+nodes(elements(el,3),2)+nodes(elements(el,4),2))/4;
        elementCenterX = (nodes(elements(el,1),1)+nodes(elements(el,2),1)+nodes(elements(el,3),1)+nodes(elements(el,4),1))/4;
        if elementCenterY>0.00 &&  elementCenterX<-Lx*muscleBoundaries(2) && elementCenterX>-Lx*muscleBoundaries(1)
            leftMuscle(el) = 1;
        end    
    end
    
    actuLeft = actuation_nominal_volume(NominalAssembly, V, leftMuscle, actuationDirection, nomVolVector);

    % right muscle (y<0)
    rightMuscle = zeros(nel,1);
    for el=1:nel
        elementCenterY = (nodes(elements(el,1),2)+nodes(elements(el,2),2)+nodes(elements(el,3),2)+nodes(elements(el,4),2))/4;
        elementCenterX = (nodes(elements(el,1),1)+nodes(elements(el,2),1)+nodes(elements(el,3),1)+nodes(elements(el,4),1))/4;
        if elementCenterY<0.00 &&  elementCenterX<-Lx*muscleBoundaries(2) && elementCenterX>-Lx*muscleBoundaries(1)
            rightMuscle(el) = 1;
        end    
    end

    actuRight = actuation_nominal_volume(NominalAssembly, V, rightMuscle, actuationDirection, nomVolVector);
    
    fprintf('Time to build ROM: %.2fsec\n',toc(startROMBuilding))

end 
% Actuation tensors with the nominal element volumes ______________________
% (reduced_tensors_actuation_PROM.m with nomVolVector, without B3)
function tensors = actuation_nominal_volume(myAssembly, V, actuationElements, actuationDirection, nomVolVector)
    RomAssembly = ReducedAssembly(myAssembly.Mesh, V);
    tensors.B1 = RomAssembly.vector_actuation('B1', 'weights', actuationElements, actuationDirection, nomVolVector);
    tensors.B2 = RomAssembly.matrix_actuation('B2', 'weights', actuationElements, actuationDirection, nomVolVector);
end
