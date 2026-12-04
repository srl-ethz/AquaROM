% beam_measurement
%
% Synthax:
% meas = beam_measurement(caseStruct, P)
%
% Description: Loads the motion-capture data of one beam case and returns
% the vertical displacement of the tracked tip marker, with t = 0 at the
% (hard-coded) release instant. The displacement is taken relative to the
% marker position before release (horizontal beam), so only the axis
% permutation P.lab2model is needed to go from the lab to the model frame.
%
% INPUTS:
% (1) caseStruct:   one element of P.cases
% (2) P:            beam parameters (beam_parameters.m)
%
% OUTPUTS:
% (1) meas:         struct with fields
%                   .t        [1 x nT] time after release [s]
%                   .w        [1 x nT] vertical displacement (negative =
%                             downwards) [m]
%                   .wStatic  static displacement (mean of the last 0.5 s
%                             of the file) [m]
%
% Last modified: 27/11/2026, Mathieu Dubied, ETH Zurich

function meas = beam_measurement(caseStruct, P)

    data = read_c3d_markers(caseStruct.file);
    iMarker = find(strcmp(data.labels, P.track.marker));
    if isempty(iMarker)
        error('beam_measurement: marker %s not found', P.track.marker);
    end

    % vertical position in the model frame ________________________________
    xyzModel = (P.lab2model * squeeze(data.xyz(:, iMarker, :)).').';
    z = xyzModel(:, 3).';
    tFile = (0:numel(z)-1)/data.rate;

    % reference: horizontal beam, up to 0.1 s before release ______________
    iRef = tFile < caseStruct.tRelease - 0.1;
    wAll = z - mean(z(iRef));

    keep = tFile >= caseStruct.tRelease - 1e-9 & ...
           tFile <= caseStruct.tRelease + P.tEnd + 1e-9;
    meas.t = tFile(keep) - caseStruct.tRelease;
    meas.w = wAll(keep);
    meas.wStatic = mean(wAll(tFile >= tFile(end) - 0.5));
end
