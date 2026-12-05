function [fractionSeries, valueSeries] = bindingCalibrate(ratioIn, p)
%BINDINGCALIBRATE  Convert a ratiometric binding probe to fraction bound and concentration or pH.
%
%   [fractionSeries, valueSeries] = bindingCalibrate(ratioIn, p)
%
% For ratiometric probes whose ratio follows ligand binding: Ca2+ (Fura-2,
% Yellow Cameleons), other ions, and pH probes (ratiometric pHluorin),
% where the "ligand" is OH-/the deprotonated form.
%
% Grynkiewicz et al. (1985), with a Hill coefficient n:
%   Q = beta * (R - Rmin) / (Rmax - R)          (= ([X]/Kd)^n)
%   fraction bound = Q / (1 + Q)
%   [X] = Kd * Q^(1/n)                          (scale 'linear')
%   pH  = pKa + (1/n) * log10(Q)                (scale 'log')
%
% Rmin is the ratio of the unbound (or most acidic) probe, Rmax of the
% saturated (or most basic) probe, so the ratio must rise with binding (or
% with pH). beta (iFactor) = denominator-channel intensity of the unbound
% probe / of the bound probe; 1 if the denominator does not change.
%
% INPUTS
%   ratioIn - numeric array of ratios (any size), e.g. [nY nX nC nZ nT].
%   p       - struct:
%               p.rMin      - ratio of the unbound / acid form.
%               p.rMax      - ratio of the bound / basic form.
%               p.iFactor   - beta (default 1).
%               p.hillCoeff - Hill coefficient n (default 1).
%               p.scale     - 'linear' (concentration, uses p.kd) or 'log'
%                             (pH, uses p.pKa). Default 'linear'.
%               p.kd        - dissociation constant, in the unit wanted for
%                             the output (e.g. nM).
%               p.pKa       - pKa of the probe (scale 'log').
%
% OUTPUTS
%   fractionSeries - single, fraction bound (or deprotonated) in
%                    [0.001, 0.999]; ratios outside [rMin, rMax] are clipped
%                    first, so the clipped values are the limits of what the
%                    probe can report.
%   valueSeries    - single, concentration (unit of kd) or pH.
%   NaN ratios stay NaN in both.

rMin  = sf(p, 'rMin', 0);
rMax  = sf(p, 'rMax', 1);
beta  = sf(p, 'iFactor', 1);
n     = sf(p, 'hillCoeff', 1);
scale = sf(p, 'scale', 'linear');
if ~isfinite(beta) || beta <= 0, beta = 1; end
if ~isfinite(n) || n <= 0, n = 1; end

R = single(ratioIn);
nanMask = isnan(R);
R(R < rMin) = rMin;       % (comparisons with NaN are false: NaN is left alone)
R(R > rMax) = rMax;

% fraction = Q/(1+Q) = beta*(R-Rmin) / (beta*(R-Rmin) + (Rmax-R))
num = beta .* (R - rMin);
den = num + (rMax - R);
den(den <= 0) = eps('single');
fractionSeries = num ./ den;
fractionSeries = max(0.001, min(0.999, fractionSeries));
fractionSeries(nanMask) = NaN;

Q = fractionSeries ./ (1 - fractionSeries);
switch lower(scale)
    case 'log'
        valueSeries = sf(p, 'pKa', 7) + log10(Q) ./ n;
    otherwise
        valueSeries = sf(p, 'kd', 1) .* Q .^ (1 ./ n);
end
valueSeries = single(valueSeries);
valueSeries(nanMask) = NaN;
end

% =========================================================================
function v = sf(s, field, default)
%SF  Safe field access with default (also for an empty field).
if isstruct(s) && isfield(s, field) && ~isempty(s.(field))
    v = s.(field);
else
    v = default;
end
end
