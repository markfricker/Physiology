function [normalisedSeries, calibratedSeries] = reporterCalibrate(ratioIn, r)
%REPORTERCALIBRATE  Calibrate a ratio image with a reporter's model.
%
%   [normalisedSeries, calibratedSeries] = reporterCalibrate(ratioIn, r)
%
% One entry point for every ratiometric reporter type:
%
%   r.type      normalised              calibrated
%   'redox'     OxD (oxidised fraction) Eh in mV (Nernst)   redoxCalibrate
%   'pH'        fraction deprotonated   pH                  bindingCalibrate, log
%   'binding'   fraction bound          [X] in r.unit       bindingCalibrate, linear
%   'fraction'  degree of response      (same as normalised)
%
% 'fraction' is for reporters reported as a degree of oxidation / response
% without a calibrated unit (e.g. HyPer7, roGFP2-Orp1):
%   f = (R - Rmin) / (iFactor*(Rmax - R) + (R - Rmin)),
% which is (R - Rmin)/(Rmax - Rmin) when iFactor = 1. Ratios outside
% [rMin, rMax] are clipped, so f is in [0, 1].
%
% INPUTS
%   ratioIn - ratio image (any size), raw numerator/denominator units.
%   r       - reporter struct (fields as funcReporterDefaults in AnalyzER):
%               type, rMin, rMax, iFactor, hillCoeff,
%               midpoint, electrons, pH0   (redox)
%               pKa                        (pH)
%               kd                         (binding)
%             plus the experiment conditions temp (K) and pH (redox only).
%
% OUTPUTS
%   normalisedSeries, calibratedSeries - single, same size as ratioIn; NaN
%   where the ratio is NaN.

type = 'redox';
if isfield(r, 'type') && ~isempty(r.type), type = char(r.type); end

switch lower(type)
    case 'redox'
        p = struct('rMin', r.rMin, 'rMax', r.rMax, 'iFactor', r.iFactor, ...
            'midpoint', r.midpoint, 'temp', field(r, 'temp', 293), ...
            'pH', field(r, 'pH', 7), 'pH0', field(r, 'pH0', 7), ...
            'n', field(r, 'electrons', 2));
        [normalisedSeries, calibratedSeries] = redoxCalibrate(ratioIn, p);
    case 'ph'
        p = struct('rMin', r.rMin, 'rMax', r.rMax, 'iFactor', r.iFactor, ...
            'hillCoeff', field(r, 'hillCoeff', 1), 'scale', 'log', 'pKa', r.pKa);
        [normalisedSeries, calibratedSeries] = bindingCalibrate(ratioIn, p);
    case 'binding'
        p = struct('rMin', r.rMin, 'rMax', r.rMax, 'iFactor', r.iFactor, ...
            'hillCoeff', field(r, 'hillCoeff', 1), 'scale', 'linear', 'kd', r.kd);
        [normalisedSeries, calibratedSeries] = bindingCalibrate(ratioIn, p);
    case 'fraction'
        delta = r.iFactor;
        if ~isfinite(delta) || delta <= 0, delta = 1; end
        R = single(ratioIn);
        nanMask = isnan(R);
        R(R < r.rMin) = r.rMin;
        R(R > r.rMax) = r.rMax;
        den = delta .* (r.rMax - R) + (R - r.rMin);
        den(den <= 0) = eps('single');
        normalisedSeries = (R - r.rMin) ./ den;
        normalisedSeries(nanMask) = NaN;
        calibratedSeries = normalisedSeries;
    otherwise
        error('reporterCalibrate:type', 'Unknown reporter type ''%s''.', type);
end
normalisedSeries = single(normalisedSeries);
calibratedSeries = single(calibratedSeries);
end

% =========================================================================
function v = field(s, name, default)
if isfield(s, name) && ~isempty(s.(name)) && all(isfinite(s.(name)))
    v = s.(name);
else
    v = default;
end
end
