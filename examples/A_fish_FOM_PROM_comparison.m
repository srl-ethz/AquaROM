% ------------------------------------------------------------------------ 
% A_fish_FOM_PROM_comparison.m
%
% Description: Accuracy and computational speed comparison between the FOM
% and the (P)ROM formulations.
%
% Last modified: 04/12/2026, Mathieu Dubied, ETH Zurich
% ------------------------------------------------------------------------
clear; 
close all; 
clc
if ~isdeployed && usejava('desktop')
  cd(fileparts(matlab.desktop.editor.getActiveFilename));
end
set(groot,'defaultAxesTickLabelInterpreter','latex');  
set(groot,'defaulttextinterpreter','latex');
load('parameters.mat') 

%% FIGURES FOR SETUP ______________________________________________________                                                   
% specify and create FE mesh (4270, 8086, 16009, 24822)
num_elements_fig = 8086;
filename = strcat('InputFiles/3d_rectangle_', num2str(num_elements_fig), 'el');
[Mesh_ROM, nodes, elements, nsetBC, esetBC] = create_mesh(filename, myElementConstructor, propRigid);

% set boundary conditions
for l=1:length(nsetBC)
    Mesh_ROM.set_essential_boundary_condition([nsetBC{l}],1:3,0)  % all DOFs constrained to get VMs. Rigid body modes are added in build_ROM
end  

% figure highlighting the spine elements
f_spine = fig_spine(elements, nodes, 'cyan', 'r', [1 2 16 8]);

% FIGURE 6 of the paper: muscle placement and 1st VM
f_A1 = fig_muscle_placement_VM(Mesh_ROM, nodes, elements,muscleBoundaries, esetBC);
fig_filename = sprintf('Setup/Figures/06_A_muscles_placement_VM_%del.pdf', Mesh_ROM.nElements);
exportgraphics(f_A1, fig_filename, 'Resolution', 1400);


%% ITERATIVE TESTING OF MULTIPLE CASES ____________________________________

SINGLE_FIGURE = 0;  % when re-running to get a figure with the rectangle as in the paper

% models to (re)compute. If a model is not run, its columns are taken from
% the saved results (Results/Data/A_fish/A_results_<n>el.csv, all saved
% cases of each mesh) and only the computed columns are replaced; the
% trajectory figures are only made when all models are run
RUN = struct('FOM', true, 'ROM', true, 'PROM', true);
RUN_ALL = RUN.FOM && RUN.ROM && RUN.PROM;

% APPEND: only the cases below are run (all models) and added as new rows
% to the saved results of each mesh
APPEND = 0;

% Vector of element counts
if APPEND == 1
    elements_vec = [16009, 24822];
    kActu_values = {
                [4.25]*1e4, ...
                [3.25, 4.1]*1e4
                };
elseif SINGLE_FIGURE == 1
    elements_vec = [8086]; 

    kActu_values = {          
                    [4.25]*1e4, ...  
                    };           
else
    elements_vec = [1272, 4270, 8086,16009, 24822]; % Number of elements for each input file 1272, 4270, 8086,16009,24822
                
    kActu_values = {
                [7.25, 6, 5, 4, 3, 1.5]*1e4, ...
                [5, 4.25, 3.5, 2.75, 2, 1.25]*1e4, ... 
                [4.25, 3.5, 2.75, 2.1, 1.45, 0.95]*1e4, ...  
                [3.7, 3.3, 2.75, 2.25, 1.75, 1.25]*1e4, ... %, 0.75
                [3.1, 2.5, 2.15, 1.8, 1.5, 1.1]*1e4  % , 0.8
                };
end
    
% Set simulation parameters
h = 0.02;
tmax = 2.0;

% Loop over each element count and each actuation value
for elem_idx = 1:length(elements_vec)
    num_elements = elements_vec(elem_idx); % Get current number of elements
    kValues_for_n_el = kActu_values{elem_idx};
    % Pre-allocate matrix to store results. 27 columns
    % Columns:  [num_elements, kActu, ...
    %           max_uHead_FOM, max_uTail_FOM, ...
    %           max_uHead_ROM, max_uTail_ROM, ...
    %           max_uHead_PROM_3, max_uTail_PROM_3, ...
    %           max_uHead_PROM_5, max_uTail_PROM_5, ...
    %           max_uHead_PROM_8, max_uTail_PROM_8, ...
    %           timeFOMBuild, timeFOMSolve, timeFOM, ... 
    %           timeROMBuild, timeROMSolve, timeROM, ...
    %           timePROMBuild_3, timePROMSolve_3, timePROM_3, ...
    %           timePROMBuild_5, timePROMSolve_5, timePROM_5, ...
    %           timePROMBuild_8, timePROMSolve_8, timePROM_8];
    results_matrix = NaN(length(kValues_for_n_el), 27);    % NaN: not (yet) computed
    nSaved = 0;                                             % saved rows kept above the new cases
    if APPEND == 1
        savedResults = readmatrix(sprintf('Results/Data/A_fish/A_results_%del.csv', num_elements));
        nSaved = size(savedResults, 1);
        results_matrix = [savedResults; results_matrix];
    elseif ~RUN_ALL
        results_matrix = readmatrix(sprintf('Results/Data/A_fish/A_results_%del.csv', num_elements));
        kValues_for_n_el = results_matrix(:, 2).';
    end

    % Load the FE mesh for FOM and ROM
    filename = strcat('InputFiles/3d_rectangle_', num2str(num_elements), 'el');  % Construct filena
    [Mesh_ROM, ~, ~, ~, ~] = create_mesh(filename, myElementConstructor, propRigid);
    [Mesh_FOM, nodes, elements, nsetBC, esetBC] = create_mesh(filename, myElementConstructor, propRigid);
    [Lx, Ly, Lz] = mesh_dimensions_3D(nodes);
    
    % shape variations for PROM
    [y_thinFish,z_smallFish,z_tail,z_head,z_linLongTail, z_notch,...
        y_tail,y_head,y_linLongTail,y_ellipseFish, xz_concaveTail] = ...
            shape_variations_3D(nodes,Lx,Ly,Lz);
    
    U_3 = [z_tail,z_head,y_thinFish];
    U_5 = [z_tail,z_head,y_linLongTail,y_head,y_ellipseFish];
    U_8 = [z_tail,z_head,y_linLongTail,y_head,y_ellipseFish,...
            z_smallFish, z_notch, xz_concaveTail];

    % Set boundary conditions for FOM and ROM
    for l = 1:length(nsetBC)
        Mesh_ROM.set_essential_boundary_condition([nsetBC{l}], 1:3, 0);
        Mesh_FOM.set_essential_boundary_condition([nsetBC{l}], 2:3, 0);
    end
    
    for k_idx = 1:length(kValues_for_n_el)
        kActu = kValues_for_n_el(k_idx);  % Get current actuation value
    
        % FOM Simulation __________________________________
        if RUN.FOM
        tStartFOM = tic;
        fprintf('\nBuilding and solving FOM for %d elements, kActu: %.3f...\n', num_elements, kActu);
        [Assembly, tailProperties, spineProperties, dragProperties, actuLeft, actuRight] = ...
            build_FOM_3D(Mesh_FOM, nodes, elements, muscleBoundaries);
        timeFOMBuild = toc(tStartFOM);
        tStartFOMSolve = tic;
        TI_NL_FOM = solve_EoMs_FOM(Assembly, elements, tailProperties, spineProperties, dragProperties, actuLeft, actuRight, kActu, h, tmax);
        timeFOMSolve = toc(tStartFOMSolve);
        timeFOM = toc(tStartFOM);
        fprintf('Time for FOM: %.2f min\n', timeFOM/60)
        end
        % FOM convergence: the time integration stops if the Newton-Raphson
        % iterations do not converge (ImplicitNewmark, MaxNRitHard); the
        % FOM columns of the case are then NaN and the case is logged
        fomOK = ~RUN.FOM || (isfield(TI_NL_FOM.Solution, 'converged') && TI_NL_FOM.Solution.converged ...
            && size(TI_NL_FOM.Solution.q, 2) > round(tmax/h));
        if ~fomOK
            fprintf('\n##### FOM NOT CONVERGED: %d elements, kActu %.3f (FOM columns NaN, case to rerun)\n', num_elements, kActu);
            fid = fopen('Results/Data/A_fish/A_FOM_not_converged.txt', 'a');
            fprintf(fid, '%s: %d elements, kActu %.3f\n', datestr(now), num_elements, kActu);
            fclose(fid);
        end

        % ROM Simulation __________________________________
        if RUN.ROM
        tStartROM = tic;
        fprintf('\nBuilding and solving ROM for %d elements, kActu: %.3f...\n', num_elements, kActu);
        [V, ROM_Assembly, tensors_ROM, tailProperties, spineProperties, dragProperties, actuLeft, actuRight] = ...
            build_ROM_3D(Mesh_ROM, nodes, elements, muscleBoundaries, USEJULIA);
        timeROMBuild = toc(tStartROM);
        tStartROMSolve = tic;
        TI_NL_ROM = solve_EoMs(V, ROM_Assembly, tensors_ROM, tailProperties, spineProperties, dragProperties, actuLeft, actuRight, kActu, h, tmax);
        timeROMSolve = toc(tStartROMSolve);
        timeROM = toc(tStartROM);
        fprintf('Time for ROM: %.2f min\n', timeROM/60)
        end

        if RUN.PROM
        % PROM Simulation, 3 parameters ___________________
        tStartPROM_3 = tic;
        volVector = compute_nominal_vol_per_element(Mesh_ROM,size(elements,1));
        fprintf('\nBuilding and solving PROM (3 param., w/ sens.) for %d elements, kActu: %.3f...\n', num_elements, kActu)      
        [V_3,PROM_Assembly,tensors_PROM,tailProperties,spineProperties,dragProperties,actuLeft,actuRight] = ...
            build_PROM_3D(Mesh_ROM, nodes, elements, muscleBoundaries, U_3, USEJULIA, VOLUME, FORMULATION, 'nomVolVector', volVector); 
        
        timePROMBuild_3 = toc(tStartPROM_3);
        tStartPROMSolve_3 = tic;
        TI_NL_PROM_3 = solve_EoMs_and_sensitivities(V_3, PROM_Assembly, tensors_PROM, tailProperties, spineProperties, dragProperties, actuLeft, actuRight, kActu, h, tmax); 
        timePROMSolve_3 = toc(tStartPROMSolve_3);
        timePROM_3 = toc(tStartPROM_3);
        fprintf('Time for PROM 3p: %.2f min\n', timePROM_3/60)
        
        
        % PROM Simulation, 5 parameters ___________________
        tStartPROM_5 = tic;
        fprintf('\nBuilding and solving PROM (5 param., w/ sens.) for %d elements, kActu: %.3f...\n', num_elements, kActu)      
        [V_5,PROM_Assembly,tensors_PROM,tailProperties,spineProperties,dragProperties,actuLeft,actuRight] = ...
            build_PROM_3D(Mesh_ROM, nodes, elements, muscleBoundaries, U_5, USEJULIA, VOLUME, FORMULATION); 
        
        timePROMBuild_5 = toc(tStartPROM_5);
        tStartPROMSolve_5 = tic;
        TI_NL_PROM_5 = solve_EoMs_and_sensitivities(V_5, PROM_Assembly, tensors_PROM, tailProperties, spineProperties, dragProperties, actuLeft, actuRight, kActu, h, tmax); 
        timePROMSolve_5 = toc(tStartPROMSolve_5);
        timePROM_5 = toc(tStartPROM_5);
        fprintf('Time for PROM 5p: %.2f min\n', timePROM_5/60)
        
        % PROM Simulation, 8 parameters ___________________
        tStartPROM_8 = tic;
        fprintf('\nBuilding and solving PROM (8 param., w/ sens.) for %d elements, kActu: %.3f...\n', num_elements, kActu)      
        [V_8,PROM_Assembly,tensors_PROM,tailProperties,spineProperties,dragProperties,actuLeft,actuRight] = ...
            build_PROM_3D(Mesh_ROM, nodes, elements, muscleBoundaries, U_8, USEJULIA, VOLUME, FORMULATION); 
        
        timePROMBuild_8 = toc(tStartPROM_8);
        tStartPROMSolve_8 = tic;
        TI_NL_PROM_8 = solve_EoMs_and_sensitivities(V_8, PROM_Assembly, tensors_PROM, tailProperties, spineProperties, dragProperties, actuLeft, actuRight, kActu, h, tmax); 
        timePROMSolve_8 = toc(tStartPROMSolve_8);
        timePROM_8 = toc(tStartPROM_8);
        fprintf('Time for PROM 8p: %.2f min\n', timePROM_8/60)
        end

        
        % Data Analysis ___________________________________
        results_matrix(nSaved+k_idx, 1:2) = [num_elements, kActu];
        if ~RUN_ALL || ~fomOK
            % maxima of the head x and tail y displacements [cm] of the
            % models that were run (FOM only if converged), other columns
            % kept from the saved results (NaN if not computed)
            headNode = find_node(0, 0, 0, nodes);
            nT = round(tmax/h);
            maxHeadTail = @(u) [max(u(headNode*3-2, 1:nT)), max(u(tailProperties.tailNode*3-1, 1:nT))]*100;
            if RUN.FOM && fomOK
                results_matrix(nSaved+k_idx, [3 4 13 14 15]) = [maxHeadTail(Assembly.unconstrain_vector(TI_NL_FOM.Solution.q)), ...
                    timeFOMBuild, timeFOMSolve, timeFOM];
            end
            if RUN.ROM
                results_matrix(nSaved+k_idx, [5 6 16 17 18]) = [maxHeadTail(V*TI_NL_ROM.Solution.q), ...
                    timeROMBuild, timeROMSolve, timeROM];
            end
            if RUN.PROM
                results_matrix(nSaved+k_idx, [7:12 19:27]) = [maxHeadTail(V_3*TI_NL_PROM_3.Solution.q), ...
                    maxHeadTail(V_5*TI_NL_PROM_5.Solution.q), maxHeadTail(V_8*TI_NL_PROM_8.Solution.q), ...
                    timePROMBuild_3, timePROMSolve_3, timePROM_3, ...
                    timePROMBuild_5, timePROMSolve_5, timePROM_5, ...
                    timePROMBuild_8, timePROMSolve_8, timePROM_8];
            end
            if SINGLE_FIGURE == 0       % results saved after each case
                writematrix(results_matrix, sprintf('Results/Data/A_fish/A_results_%del.csv', num_elements));
            end
            continue
        end
fprintf('\nPost-processing results for %d elements, kActu: %.3f...\n\n\n', num_elements, kActu)
        sol_FOM = Assembly.unconstrain_vector(TI_NL_FOM.Solution.q);
        timePlot = linspace(0, tmax-h, tmax/h);
        x0Tail = min(nodes(:, 1));
        
        headNode = find_node(0, 0, 0, nodes);
        
        uHead_FOM = zeros(3, int8(tmax/h));
        uHead_ROM = zeros(3, int8(tmax/h));
        uHead_PROM_3 = zeros(3, int8(tmax/h));
        uHead_PROM_5 = zeros(3, int8(tmax/h));
        uHead_PROM_8 = zeros(3, int8(tmax/h));
        
        uTail_FOM = zeros(3, int8(tmax/h));
        uTail_ROM = zeros(3, int8(tmax/h));
        uTail_PROM_3 = zeros(3, int8(tmax/h));
        uTail_PROM_5 = zeros(3, int8(tmax/h));
        uTail_PROM_8 = zeros(3, int8(tmax/h));
        
        for t = 1:tmax/h
            % FOM displacement, convert to cm
            uHead_FOM(:, t) = sol_FOM(headNode*3-2:headNode*3, t)*100;
            uTail_FOM(:, t) = sol_FOM(tailProperties.tailNode*3-2:tailProperties.tailNode*3, t)*100;
                       
            % ROM displacement, convert to cm
            uHead_ROM(:, t) = V(headNode*3-2:headNode*3, :) * TI_NL_ROM.Solution.q(:, t)*100;
            uTail_ROM(:, t) = V(tailProperties.tailNode*3-2:tailProperties.tailNode*3, :) * TI_NL_ROM.Solution.q(:, t)*100;
                        
            % PROM (3 params) displacement, convert to cm
            uHead_PROM_3(:, t) = V_3(headNode*3-2:headNode*3, :) * TI_NL_PROM_3.Solution.q(:, t)*100;
            uTail_PROM_3(:, t) = V_3(tailProperties.tailNode*3-2:tailProperties.tailNode*3, :) * TI_NL_PROM_3.Solution.q(:, t)*100;
            
            % PROM (5 params) displacement, convert to cm
            uHead_PROM_5(:, t) = V_5(headNode*3-2:headNode*3, :) * TI_NL_PROM_5.Solution.q(:, t)*100;
            uTail_PROM_5(:, t) = V_5(tailProperties.tailNode*3-2:tailProperties.tailNode*3, :) * TI_NL_PROM_5.Solution.q(:, t)*100;
            
            % PROM (8 params) displacement, convert to cm
            uHead_PROM_8(:, t) = V_8(headNode*3-2:headNode*3, :) * TI_NL_PROM_8.Solution.q(:, t)*100;
            uTail_PROM_8(:, t) = V_8(tailProperties.tailNode*3-2:tailProperties.tailNode*3, :) * TI_NL_PROM_8.Solution.q(:, t)*100;
            
        end
        
        % Calculate maximum displacements (lateral, 2, and horizontal, 1)
           
        max_uHead_FOM = max(uHead_FOM(1, :))
        max_uTail_FOM = max(uTail_FOM(2, :))
        max_uHead_ROM = max(uHead_ROM(1, :));
        max_uTail_ROM = max(uTail_ROM(2, :));

        max_uHead_PROM_3 = max(uHead_PROM_3(1, :));
        max_uTail_PROM_3 = max(uTail_PROM_3(2, :));        
        max_uHead_PROM_5 = max(uHead_PROM_5(1, :));
        max_uTail_PROM_5 = max(uTail_PROM_5(2, :));    
        max_uHead_PROM_8 = max(uHead_PROM_8(1, :));
        max_uTail_PROM_8 = max(uTail_PROM_8(2, :));
     
        results_matrix(nSaved+k_idx, :) = [num_elements, kActu, ...
              max_uHead_FOM, max_uTail_FOM, ...
              max_uHead_ROM, max_uTail_ROM, ...
              max_uHead_PROM_3, max_uTail_PROM_3, ...
              max_uHead_PROM_5, max_uTail_PROM_5, ...
              max_uHead_PROM_8, max_uTail_PROM_8, ...
              timeFOMBuild, timeFOMSolve, timeFOM, ... 
              timeROMBuild, timeROMSolve, timeROM, ...
              timePROMBuild_3, timePROMSolve_3, timePROM_3, ...
              timePROMBuild_5, timePROMSolve_5, timePROM_5, ...
              timePROMBuild_8, timePROMSolve_8, timePROM_8];
        
        % Create and save figure comparing FOM and ROM displacements
        [uHead_sol, uTail_sol] = wrap_head_tail_results(uHead_FOM, uHead_ROM, ...
            uHead_PROM_3, uHead_PROM_5, uHead_PROM_8, uTail_FOM, uTail_ROM, ...
            uTail_PROM_3, uTail_PROM_5, uTail_PROM_8);
        f = fig_head_tail_motion(uHead_sol, uTail_sol, timePlot, Lx, Ly, []);
        
        % Save figure
        fig_filename = sprintf('Results/Figures/A_fish/Trajectories/A_Displacement_Comparison_%del_kActu_%.3f.pdf', num_elements, kActu);
        exportgraphics(f, fig_filename, 'Resolution', 600);

        % Close the figure to avoid memory issues during iterations
        close(f);

        % results saved after each case
        if SINGLE_FIGURE == 0
            writematrix(results_matrix, sprintf('Results/Data/A_fish/A_results_%del.csv', num_elements));
        end

    end
    
    % Save summary table for each mesh
    if SINGLE_FIGURE == 0
        results_table_filename = sprintf('Results/Data/A_fish/A_results_%del.csv', num_elements);
        csvwrite(results_table_filename,results_matrix);
    end
end


%% FIGURE TRAJECTORY WITH RECTANGLE (SINGLE FIGURE) _______________________
if RUN_ALL && fomOK
[uHead_sol, uTail_sol]= wrap_head_tail_results(uHead_FOM, uHead_ROM, ...
    uHead_PROM_3, uHead_PROM_5, uHead_PROM_8, uTail_FOM, uTail_ROM, ...
    uTail_PROM_3, uTail_PROM_5, uTail_PROM_8);
fig = fig_head_tail_motion(uHead_sol, uTail_sol, timePlot, Lx, Ly, ...
    true);
fig_filename = sprintf('Results/Figures/A_fish/Trajectories/A_Displacement_Comparison_%del_kActu_%.3f_rectangle.pdf', num_elements, kActu);
exportgraphics(fig, fig_filename, 'Resolution', 600);
end


%% RESULTS ANALYSIS AND PLOTS _____________________________________________
% computational time and accuracy figures from the saved results: A_fish_figures.m
