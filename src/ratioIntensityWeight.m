function [w, calibrated] = ratioIntensityWeight(r)
%RATIOINTENSITYWEIGHT  Numerator weight for a brightness that ignores the probe's state.
%
%   [w, calibrated] = ratioIntensityWeight(r)
%
% For the brightness of a ratio RGB image, I = (w*N + D)/(1 + w), with N
% and D the numerator and denominator channels. w is chosen so that I is
% the same for the probe in its Rmin state and in its Rmax state, so I
% follows the amount of probe and not its redox state, pH or binding (the
% hue already shows that).
%
% With the denominator intensity of the Rmin state set to 1 and k the
% denominator intensity of the Rmax state relative to it, the two states
% give N = Rmin, D = 1 and N = k*Rmax, D = k. Equal w*N + D in both:
%
%   w = (1 - k) / (k*Rmax - Rmin)
%
% k comes from the instrument factor (r.iFactor):
%   'redox', 'fraction'  delta = D(oxidised) / D(reduced), Rmax state over
%                        Rmin state, so k = delta.
%   'pH', 'binding'      beta = D(unbound) / D(bound) (Grynkiewicz et al.
%                        1985), Rmin state over Rmax state, so k = 1/beta.
% k = 1 (the denominator does not change) gives w = 0: the denominator
% alone is the brightness.
%
% If the constants are missing or give no non-negative w (both channels
% change the same way, so no positive mix is independent of the state),
% the two channels are averaged: w = 1, calibrated = false.
%
% INPUT
%   r - struct with rMin, rMax, iFactor and type ('redox' default, 'pH',
%       'binding', 'fraction'), as for reporterCalibrate.
% OUTPUTS
%   w          - scalar >= 0, weight of the numerator (denominator weight 1).
%   calibrated - true if w came from the constants, false for the fallback.

w = 1;
calibrated = false;
rMin = field(r, 'rMin');
rMax = field(r, 'rMax');
f = field(r, 'iFactor');
type = 'redox';
if isfield(r, 'type') && ~isempty(r.type), type = lower(char(r.type)); end
if ~all(isfinite([rMin rMax f])) || f <= 0 || rMin < 0 || rMax <= rMin
    return
end
switch type
    case {'ph', 'binding'}
        k = 1 / f;
    otherwise
        k = f;
end
den = k * rMax - rMin;
if den <= 0
    return
end
wk = (1 - k) / den;
if isfinite(wk) && wk >= 0
    w = wk;
    calibrated = true;
end
end

function v = field(s, name)
if isfield(s, name) && ~isempty(s.(name))
    v = double(s.(name));
else
    v = NaN;
end
end
