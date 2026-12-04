% beam_parameters
%
% Synthax:
% P = beam_parameters()
%
% Description: Single source of truth for the clamped soft beam benchmark
% (Dragon Skin, 30x30x100 mm free length). Geometry, material, mesh,
% tracked point and the three measured load cases are defined here.
% Data and model checks are documented in examples/BeamData/beam_data_and_model_checks.md.
%
% Model frame (right-handed): x along the beam axis (clamp at x = 0, tip at
% x = L), y across the width (0..W), z vertical (0..H), gravity along -z.
% It is the frame of the sim-to-real study of Dubied et al. (RA-L 2022)
% shifted by L in x.
%
% Cases (named A, B, D in Dubied et al. 2022):
%   1: release from horizontal under self-weight
%   2: release under self-weight + 52 g hanging from the tip ring (0.51012 N)
%   3: release under self-weight + 102 g hanging from the tip ring (1.00062 N)
%
% OUTPUTS:
% (1) P:    struct with fields geom, shape, mat, mesh, load, track,
%           lab2model, cases, tEnd
%
% Last modified: 27/11/2026, Mathieu Dubied, ETH Zurich

function P = beam_parameters()

    % GEOMETRY ____________________________________________________________
    P.geom.L = 0.100;           % free length [m]
    P.geom.W = 0.030;           % width (y) [m]
    P.geom.H = 0.030;           % height (z) [m]
    P.shape.active = [1 2];     % shape parameters used: 1 H, 2 W, 3 H taper, 4 W taper (beam_shape_variations.m)

    % MATERIAL (identified in Dubied et al. 2022, COMSOL statics) _____________
    P.mat.E   = 263824;         % Young's modulus [Pa]
    P.mat.nu  = 0.499;          % Poisson's ratio [-]
    P.mat.rho = 1070;           % density [kg/m^3]
    P.mat.g   = 9.80709;        % gravity [m/s^2]
    % Rayleigh damping C = alpha*M + beta*Kshear (see build_FOM_beam.m),
    % from the COMSOL calibration on the free decay of case 1 (Dubied et al. 2022)
    P.mat.alpha = 0.912225;     % [1/s]
    P.mat.beta  = 0.002;        % [s]

    % MESH (structured, quadratic hexahedra with reduced integration) _____
    % nz = 5 puts a node at z = 24 mm (tracked point, see below)
    P.mesh.elementType = 'HEX20';
    P.mesh.Ngauss = 2;          % 2x2x2 Gauss points = reduced integration
    P.mesh.nx = 20;
    P.mesh.ny = 4;
    P.mesh.nz = 5;

    % HANGING WEIGHT ______________________________________________________
    % The string is tied to a rim placed around the whole cross section at
    % the tip, so the weight is distributed over the top of the tip. It is
    % applied (force + added mass on the vertical DOFs) on the top edge of
    % the tip face (beam_loads.m), as in the COMSOL model of Dubied et al. 2022.

    % TRACKED POINT _______________________________________________________
    % Marker Tip-2 sits on the tip ring at (L, -6 mm, 24 mm), i.e. 6 mm
    % outside the y = 0 face. As in Dubied et al. 2022, the model output is the
    % vertical displacement of the beam node closest to it, (L, 0, 24 mm);
    % both points have the same vertical motion up to twist (~0 here).
    P.track.marker = 'Tip - 2';
    P.track.node   = [P.geom.L, 0, 0.024];

    % LAB -> MODEL rotation (for displacements). Lab: beam axis +z_lab,
    % gravity along -x_lab.
    P.lab2model = [0  0 1;
                   0 -1 0;
                   1  0 0];

    % CASES _______________________________________________________________
    % tRelease: release instant in the c3d file [s] (frames 65/44/52 at
    % 100 Hz; first tip motion minus the free-fall time to 0.5 mm).
    % wCOMSOL: COMSOL static vertical displacement of the tracked point
    % (Dubied et al. 2022, E = 263824 Pa, hanging weight on the top edge of the tip)
    g = P.mat.g;
    dataFolder = fullfile(fileparts(mfilename('fullpath')), '..', '..', ...
        'examples', 'BeamData');

    P.cases(1).name     = '1';
    P.cases(1).label    = 'Self-weight';
    P.cases(1).file     = fullfile(dataFolder, 'beam_gravity.c3d');
    P.cases(1).tipMass  = 0;                % hanging mass [kg]
    P.cases(1).tRelease = 0.65;
    P.cases(1).wCOMSOL  = -6.752e-3;

    P.cases(2).name     = '2';
    P.cases(2).label    = '52 g at tip';
    P.cases(2).file     = fullfile(dataFolder, 'beam_load52g.c3d');
    P.cases(2).tipMass  = 0.51012/g;
    P.cases(2).tRelease = 0.44;
    P.cases(2).wCOMSOL  = -16.8409e-3;

    P.cases(3).name     = '3';
    P.cases(3).label    = '102 g at tip';
    P.cases(3).file     = fullfile(dataFolder, 'beam_load102g.c3d');
    P.cases(3).tipMass  = 1.00062/g;
    P.cases(3).tRelease = 0.52;
    P.cases(3).wCOMSOL  = -26.3518e-3;

    % comparison window after release [s]
    P.tEnd = 2.0;
end
