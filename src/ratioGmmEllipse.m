function E = ratioGmmEllipse(model, nSigma, nPoints)
%RATIOGMMELLIPSE  Outline of each ratio population at n standard deviations.
%
%   E = ratioGmmEllipse(model)
%   E = ratioGmmEllipse(model, nSigma, nPoints)
%
% The ellipse {x : (x-mu)' inv(Sigma) (x-mu) = nSigma^2} of each component
% in log space, returned as intensities (exp of the log coordinates), so it
% can be drawn on linear or log axes of a num-vs-den scatter and is exact
% on both (closed form; no contouring).
%
% INPUTS
%   model   - output of ratioGmmFit.
%   nSigma  - Mahalanobis radius (default 1); a vector gives one ellipse
%             per value.
%   nPoints - points per outline (default 100; the last equals the first).
% OUTPUT
%   E - k x numel(nSigma) cell; each cell is nPoints x 2, [num den].

if nargin < 2 || isempty(nSigma), nSigma = 1; end
if nargin < 3 || isempty(nPoints), nPoints = 100; end
t = linspace(0, 2 * pi, nPoints)';
circle = [cos(t) sin(t)];
E = cell(model.k, numel(nSigma));
for c = 1:model.k
    S = (model.Sigma(:, :, c) + model.Sigma(:, :, c)') / 2;
    [V, D] = eig(S);
    A = V * sqrt(max(D, 0));
    for j = 1:numel(nSigma)
        P = model.mu(c, :) + nSigma(j) * circle * A';
        E{c, j} = exp(P);
    end
end
end
