% beam_damping_ratio
%
% Synthax:
% [zeta, f] = beam_damping_ratio(t, w, nCycles)
%
% Description: Damping ratio and damped frequency of a decaying tip
% response, used identically for measurements and simulations.
% The extrema after release are located (parabolic refinement around the
% sampled extrema), the peak-to-peak heights H_j between consecutive
% extrema are computed (insensitive to the static offset and to creep),
% and ln(H_j) is fitted linearly over the first nCycles cycles:
%       ln(H_j) = c - (delta/2)*j,   zeta = delta/sqrt(4*pi^2 + delta^2)
%
% INPUTS:
% (1) t:        [1 x nT] time after release [s]
% (2) w:        [1 x nT] vertical tip displacement [m]
% (3) nCycles:  [optional] number of cycles used (default 5); a warning is
%               issued if the signal contains fewer
%
% OUTPUTS:
% (1) zeta:     damping ratio [-]
% (2) f:        damped frequency [Hz]
%
% Last modified: 03/12/2026, Mathieu Dubied, ETH Zurich

function [zeta, f] = beam_damping_ratio(t, w, nCycles)

    if nargin < 3, nCycles = 5; end
    t = t(:).'; w = w(:).';

    % interior extrema (sign change of the slope) _________________________
    dw = diff(w);
    idx = find(dw(1:end-1).*dw(2:end) < 0) + 1;
    idx = idx(t(idx) > 0);                      % skip the release instant

    % parabolic refinement ________________________________________________
    te = zeros(size(idx)); we = te;
    for k = 1:numel(idx)
        i = idx(k);
        y = w(i-1:i+1); hdt = t(i+1) - t(i);
        den = y(1) - 2*y(2) + y(3);
        s = 0.5*(y(1) - y(3))/den;              % offset in samples
        te(k) = t(i) + s*hdt;
        we(k) = y(2) - 0.25*(y(1) - y(3))*s;
    end

    % peak-to-peak heights over nCycles cycles (2 extrema per cycle) ______
    nH = min(2*nCycles, numel(we) - 1);
    if nH < 2*nCycles
        warning('beam_damping_ratio: only %.1f cycles available (%d requested)', nH/2, nCycles);
    end
    H = abs(diff(we(1:nH+1)));
    j = 0:nH-1;
    p = polyfit(j, log(H), 1);
    delta = -2*p(1);

    zeta = delta/sqrt(4*pi^2 + delta^2);
    f = 1/(2*mean(diff(te(1:nH+1))));
end
