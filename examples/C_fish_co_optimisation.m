% ------------------------------------------------------------------------ 
% C_fish_co_optimisation.m
%
% Description:  optimization of both shape and actuation signal. Use of a
%               multiobjective costs to trade energy vs. swimming distance.
% 
% Last modified: 09/12/2026, Mathieu Dubied, ETH Zurich
% ------------------------------------------------------------------------
clear; 
close all; 
clc
if ~isdeployed && usejava('desktop')
  cd(fileparts(matlab.desktop.editor.getActiveFilename));
end
set(groot,'defaulttextinterpreter','latex');
set(groot,'defaultLegendInterpreter','latex');
set(groot,'defaultAxesTickLabelInterpreter','latex'); 

%% PREPARE MODELS _________________________________________________________                                                   

% load material parameters
load('parameters.mat') 

% specify and create FE mesh
n_elements = 8086;
filename = strcat('InputFiles/3d_rectangle_', num2str(n_elements), 'el');

[MeshNominal, nodes, elements, nsetBC, esetBC] = create_mesh(filename, myElementConstructor, propRigid);
[Lx, Ly, Lz] = mesh_dimensions_3D(nodes);
n_elements = size(elements,1);


%% SHAPE VARIATIONS _______________________________________________________

[y_thinFish,z_smallFish,z_tail,z_head,z_linLongTail, z_notch,...
    y_tail,y_head,y_linLongTail,y_ellipseFish, xz_concaveTail, y_fin, ...
    y_bumpBack, y_bumpFront] = ...
    shape_variations_3D(nodes,Lx,Ly,Lz);

% plot an example, with SO1 parameters
U = [z_tail,z_head,y_thinFish];
xiPlot = [-0.5;0.5,;-0.5];
f1 = figure('units','centimeters','position',[3 3 10 7],'name','Shape-varied mesh');
elementPlot = elements(:,1:4); hold on 
v1 = reshape(U*xiPlot, 3, []).';
S = 1.0;
hf = PlotFieldonDeformedMesh_ext(nodes, elementPlot, v1, 'factor', 1.0,'lineWidth',0.2);
L = [Lx,Ly,Lz];
O = [-Lx,-Ly/2,-Lz/2];
plotcube(L,O,.05,[0 0 0]);
axis equal; grid on; box on; 
set(f1,'PaperUnits','centimeters');
set(f1,'Units','centimeters');

%% OPTIMIZATION PARAMETERS
h = 0.02;
tmax = 2.0;
kActuList = [3.0]*1e4;                      % actuation factors (one set of runs each)
w1List = [0.2 0.3 0.4 0.5 0.7];             % weights on the distance objective
alphaActu = 800;                            % scaling of the energy objective, alpha*a^2
RUN = true;         % false: only the results analysis
OVERWRITE = false;  % true: recompute the runs that are already saved
fileCo = @(w1, kActu) sprintf('Results/Data/C_fish/C_w1_%.2f_w2_%.2f_kActu_%.0f_alpha_%.0f.mat', ...
                              w1, 1-w1, kActu, alphaActu);

%% CO-OPTIMISATION  _______________________________________________________

% Preparation (shape variation and opt. constraints). Need to provide U as
% we solve a PROM. We only use the gradient from the actuation however.
% Preparation (shape variation and opt. constraints)
U_2 = [z_tail,z_head,y_linLongTail,y_head,y_ellipseFish];
nParam = 6;
A = zeros(2 * nParam, nParam);
for i = 1:nParam
    A(2*i-1:2*i,i) =[1;-1];
end
b = [0.5;0.5;
    0.5;0.5;
    0.4;0.4;
    0.5;0.5;
    0.5;0.5;
    0.30;-0.10];
barrierParam = 2*ones(1,length(b));

for kActu = kActuList
for w1 = w1List
w2 = 1-w1;  % weight on energy objective
filename = fileCo(w1, kActu);
if ~RUN || (isfile(filename) && ~OVERWRITE), continue, end

% Optimisation
tStart = tic;
out = optimise_shape_actuation(myElementConstructor,nsetBC, ...
    nodes,elements,muscleBoundaries,kActu,U_2,h,tmax,A,b, ...
    'FORMULATION',FORMULATION, ...
    'VOLUME',VOLUME, ...
    'maxIteration',70, ...
    'convCrit',0.002, ... 
    'convCritRel',2e-3, ...
    'barrierParam',barrierParam, ...
    'gStepSize',0.0006, ...  % 0.0005 ok
    'nRebuild',10, ...
    'rebuildThreshold',0.15,...
    'wSize', 5, ...
    'USEJULIA',1, ...
    'paramInit', [0.2], ... % for actuation signal (amplitude)
    'w1', w1, ...
    'w2', w2,...
    'alphaActu', alphaActu, ...
    'rebuildThresholdActu', 0.05, ...
    'learningRateActu', 0.006);%0.001    
out.tOpti = toc(tStart)/60;   % unit is minute
out.tPerIt = out.tOpti/out.nIt;

% Print stats
fprintf('kActu %.0f, w1 %.2f: computation time %.2fmin, %d built models, %.2f min per model, %s\n', ...
    kActu, w1, out.tOpti, out.nIt, out.tPerIt, out.exitMsg)

% Save results
save(filename,'out')
end
end

%% RESULTS ANALYSIS _______________________________________________________
% cost trajectories figure and numerical values from the saved results: C_fish_figures.m
