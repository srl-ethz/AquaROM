% ------------------------------------------------------------------------
% spine_elements.m
%
% Description: Schematic of the spine nodes, spine elements, tail element
% and matched dorsal nodes of the SO1-optimal fish mesh. Left: 3D view with
% the transparent outer skin. Right: symmetry plane (y = 0) with the depth
% d(a) of one cross-section.
%
% Last modified: 08/12/2026, Mathieu Dubied, ETH Zurich
% ------------------------------------------------------------------------
clear;
close all;
clc
if ~isdeployed && usejava('desktop')
  cd(fileparts(matlab.desktop.editor.getActiveFilename));
end
set(groot,'defaultAxesTickLabelInterpreter','latex');
set(groot,'defaulttextinterpreter','latex');
set(groot,'defaultLegendInterpreter','latex');

%% NOMINAL MESH AND SO1-OPTIMAL SHAPE _____________________________________

load(fullfile('..', 'parameters.mat'));
filename = 'InputFiles/3d_rectangle_8086el';
[~, nodes, elements, ~, ~] = create_mesh(filename, myElementConstructor, propRigid);
[Lx, Ly, Lz] = mesh_dimensions_3D(nodes);

[y_thinFish,~,z_tail,z_head] = shape_variations_3D(nodes,Lx,Ly,Lz);
U = [z_tail, z_head, y_thinFish];

load(fullfile('..', 'Results', 'Data', 'B_shape_optimization', ...
    'SO1_8086_el_kActu_30000.000.mat'), 'out1');
xiStar = out1.xiStar;
nodesSV = nodes + reshape(U*xiStar, 3, []).';

%% SPINE, TAIL AND DORSAL NODES (topology from the nominal mesh) __________

[spineNodes, spineElements, ~, nodeIdxPos] = find_spine_TET4(elements, nodes);
[~, tailElement, ~] = find_tail(elements, nodes, spineElements, nodeIdxPos);
[~, dorsalIdx] = find_dorsal_nodes(elements, nodes, spineElements, nodeIdxPos);

% spine elements sorted from tail to head
tailSpineNode = arrayfun(@(e) elements(e, nodeIdxPos(e,1)), spineElements);
[~, order] = sort(nodes(tailSpineNode,1));
spineElements = spineElements(order);
tailSpineNode = tailSpineNode(order);
dorsalIdx = dorsalIdx(order);

% element used to illustrate the depth d(a)
kD = round(0.4*numel(spineElements));

%% FIGURE _________________________________________________________________

co = [0 0.4470 0.7410; 0.8500 0.3250 0.0980; 0.9290 0.6940 0.1250];
cMesh = [0.65 0.65 0.65];
msSpine = 3;
msDorsal = 3.5;

W = 8.85; H = 4.3; yAx = 0.85; hAx = H - yAx - 0.05; overlap3D = 0.4;
f = figure('units','centimeters','position',[3 3 W H], 'Color','w');

% faces of the mesh lying in the symmetry plane y = 0
facesSym = symmetry_faces(elements(:,1:4), nodes);

% --- 3D view: transparent outer skin, traces of the symmetry planes
% y = 0 and z = 0 on the tail face, spine and tail elements ---
ax3 = axes(f, 'Units','centimeters', 'Position',[0.0 yAx 4.4 hAx]);
hold(ax3,'on');
skin = getSkin3D(elements(:,1:4)).';
patch(ax3, 'Vertices', nodesSV, 'Faces', skin, 'FaceColor', 'w', ...
    'FaceAlpha', 0.1, 'EdgeColor', cMesh, 'EdgeAlpha', 0.35, 'LineWidth', 0.1);
tailFace = abs(nodes(:,1) - min(nodes(:,1))) < 1e-12;
xT = min(nodesSV(:,1));
plot3(ax3, [xT xT], [min(nodesSV(tailFace,2)) max(nodesSV(tailFace,2))], [0 0], ...
    '-', 'Color', [0.2 0.2 0.2], 'LineWidth', 0.8);
plot3(ax3, [xT xT], [0 0], [min(nodesSV(tailFace,3)) max(nodesSV(tailFace,3))], ...
    '-', 'Color', [0.2 0.2 0.2], 'LineWidth', 0.8);
draw_tets(ax3, nodesSV, elements(setdiff(spineElements, tailElement),1:4), co(1,:));
draw_tets(ax3, nodesSV, elements(tailElement,1:4), co(2,:));
plot3(ax3, nodesSV(spineNodes,1), nodesSV(spineNodes,2), nodesSV(spineNodes,3), ...
    'ko', 'MarkerFaceColor','k', 'MarkerSize', msSpine-1);
plot3(ax3, nodesSV(dorsalIdx,1), nodesSV(dorsalIdx,2), nodesSV(dorsalIdx,3), ...
    's', 'Color', 'k', 'MarkerFaceColor', co(3,:), 'MarkerSize', msDorsal-1, 'LineWidth', 0.3);
axis(ax3, 'equal', 'off', 'tight');
view(ax3, [-40 22]);

% --- side view: symmetry plane y = 0 ---
ax = axes(f, 'Units','centimeters', 'Position',[4.45 yAx 4.4 hAx]);
hold(ax,'on');

patch(ax, 'Vertices', nodesSV(:,[1 3]), 'Faces', facesSym, 'FaceColor', 'w', ...
    'EdgeColor', cMesh, 'LineWidth', 0.1);

% face of each spine element lying in the symmetry plane
for e = spineElements.'
    fe = symmetry_faces(elements(e,1:4), nodes);
    c = co(1,:); if e == tailElement, c = co(2,:); end
    patch(ax, 'Vertices', nodesSV(:,[1 3]), 'Faces', fe, 'FaceColor', c, ...
        'FaceAlpha', 1, 'EdgeColor', 'k', 'LineWidth', 0.3);
end

% depth d(a) at the selected spine element
head = 0.008; wHead = 0.0035;
xD = nodesSV(tailSpineNode(kD),1);
zD = nodesSV(dorsalIdx(kD),3);
plot(ax, [xD xD], [-zD+head zD-head], 'k-', 'LineWidth', 0.6);
patch(ax, xD + [-wHead wHead 0], zD - [head head 0], 'k', 'EdgeColor','none');
patch(ax, xD + [-wHead wHead 0], -zD + [head head 0], 'k', 'EdgeColor','none');
text(ax, xD + 0.004, -0.5*zD, '$d(a)$', 'FontSize', 8, ...
    'HorizontalAlignment','left', 'BackgroundColor','w', 'Margin', 0.5);

% spine coordinate a, starting at the tail
zA = min(nodesSV(:,3)) - 0.012;
xA = [min(nodesSV(:,1)), xD];
plot(ax, [xA(1) xA(2)-head], [zA zA], 'k-', 'LineWidth', 0.5);
patch(ax, xA(2) - [head head 0], zA + [-wHead wHead 0], 'k', 'EdgeColor','none');
plot(ax, [xA(1) xA(1)], zA + [-1 1]*0.004, 'k-', 'LineWidth', 0.5);
plot(ax, [xD xD], [zA -zD], 'k:', 'LineWidth', 0.4);
text(ax, xA(1), zA - 0.006, '$0$', 'FontSize', 7, ...
    'HorizontalAlignment','center', 'VerticalAlignment','top');
text(ax, xA(2) + 0.004, zA, '$a$', 'FontSize', 8, ...
    'HorizontalAlignment','left', 'VerticalAlignment','middle');

% spine and matched dorsal nodes
hS = plot(ax, nodesSV(spineNodes,1), nodesSV(spineNodes,3), 'ko', ...
    'MarkerFaceColor','k', 'MarkerSize', msSpine);
hD = plot(ax, nodesSV(dorsalIdx,1), nodesSV(dorsalIdx,3), 's', 'Color', 'k', ...
    'MarkerFaceColor', co(3,:), 'MarkerSize', msDorsal, 'LineWidth', 0.4);
axis(ax, 'equal', 'off');
axis(ax, [min(nodesSV(:,1))-0.004, max(nodesSV(:,1))+0.004, ...
    zA-0.02, max(nodesSV(:,3))+0.004]);

% side view right-aligned with its data aspect ratio, 3D view filling the
% remaining width (overlapping the empty part of the side-view box)
lim = axis(ax);
wAx = hAx*(lim(2)-lim(1))/(lim(4)-lim(3));
ax.Position = [W-wAx-0.02, yAx, wAx, hAx];
ax3.Position = [0, yAx-0.15, ax.Position(1)+overlap3D, hAx+0.15];

% legend to the right of the mesh
hE = patch(ax, NaN, NaN, co(1,:), 'FaceAlpha', 1, 'EdgeColor', 'k');
hT = patch(ax, NaN, NaN, co(2,:), 'FaceAlpha', 1, 'EdgeColor', 'k');
lg = legend(ax, [hS hE hD hT], {'spine node', 'spine element', ...
    'matched dorsal node', 'tail element'}, 'FontSize', 7, 'Box', 'off', ...
    'NumColumns', 2);
lg.ItemTokenSize = [12 8];
lg.Units = 'centimeters';
lg.Position(1:2) = [0.5*(W - lg.Position(3)), 0.02];

exportgraphics(f, 'Figures/spine_elements.pdf', 'ContentType', 'vector');

%% LOCAL FUNCTIONS ________________________________________________________

function draw_tets(ax, nodes, tets, color)
    faces = [1 2 3; 1 2 4; 1 3 4; 2 3 4];
    F = zeros(4*size(tets,1), 3);
    for i = 1:size(tets,1)
        tet = tets(i,:);
        F(4*i-3:4*i,:) = tet(faces);
    end
    patch(ax, 'Vertices', nodes, 'Faces', F, 'FaceColor', color, ...
        'EdgeColor', 'k', 'LineWidth', 0.2, 'FaceAlpha', 1);
end

function F = symmetry_faces(tets, nodes)
    % triangular faces of the tetrahedra lying in the plane y = 0
    faces = [1 2 3; 1 2 4; 1 3 4; 2 3 4];
    F = zeros(0,3);
    for i = 1:size(tets,1)
        for j = 1:4
            fn = tets(i, faces(j,:));
            if all(abs(nodes(fn,2)) < 1e-12)
                F(end+1,:) = fn; %#ok<AGROW>
            end
        end
    end
    F = unique(sort(F,2), 'rows');
end
