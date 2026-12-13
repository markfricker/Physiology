function merged = ratioGmmMerge(model, tolerance)
%RATIOGMMMERGE  Merge ratio populations whose ratios are within a tolerance.
%
%   merged = ratioGmmMerge(model, tolerance)
%
% With many pixels BIC often splits one ratio population into two or
% more components that differ only in brightness (they lie on the same
% diagonal of the log num-vs-den plot). This joins components whose
% ratios, taken in ascending order, differ from the previous one by at
% most tolerance (relative: r(j+1)/r(j) - 1 <= tolerance), chaining, so a
% run of close components becomes one population.
%
% Each population is the moment-matched Gaussian of its components in
% [log num, log den] (weight = sum, mean = weighted mean, covariance =
% weighted within- plus between-component spread), so ratio, means, SD
% axes, angle and ellipses (ratioGmmEllipse) describe the whole group.
% ratioGmmClassify uses the original components and sums their
% posteriors over each group, so pixels are assigned to the group with
% the largest total posterior probability.
%
% INPUTS
%   model     - output of ratioGmmFit (not already merged).
%   tolerance - relative ratio difference, >= 0 (e.g. 0.05 = 5%); 0
%               merges only identical ratios.
% OUTPUT
%   merged - a model with the group fields (k, mu, Sigma, weight, ratio,
%            meanNum, meanDen, sdAxes, angle) and, unchanged, the fit's
%            logL, AIC, BIC, nParams, nPixels, bicByK, ... Extra fields:
%            components (the original model), groupOf (original k x 1:
%            the group of each component), kFit (components fitted) and
%            mergeTolerance.

if nargin < 2 || isempty(tolerance), tolerance = 0; end
if ~(isscalar(tolerance) && isfinite(tolerance) && tolerance >= 0)
    error('ratioGmmMerge:tolerance', 'tolerance must be a finite scalar >= 0.')
end
if isfield(model, 'components')
    error('ratioGmmMerge:merged', 'The model is already merged; merge the original (model.components).')
end

[r, order] = sort(model.ratio(:));          % ratioGmmFit already sorts; be safe
group = ones(model.k, 1);
for j = 2:model.k
    group(j) = group(j - 1) + (r(j) / r(j - 1) - 1 > tolerance);
end
groupOf = zeros(model.k, 1);
groupOf(order) = group;
kk = max(group);

merged = model;
merged.mu = zeros(kk, 2);
merged.Sigma = zeros(2, 2, kk);
merged.weight = zeros(kk, 1);
for g = 1:kk
    in = find(groupOf == g);
    w = model.weight(in);
    W = sum(w);
    mu = sum(w .* model.mu(in, :), 1) / W;
    S = zeros(2);
    for j = 1:numel(in)
        d = model.mu(in(j), :) - mu;
        S = S + w(j) * (model.Sigma(:, :, in(j)) + d' * d);
    end
    merged.mu(g, :) = mu;
    merged.Sigma(:, :, g) = S / W;
    merged.weight(g) = W;
end
merged.k = kk;
merged.ratio = exp(merged.mu(:, 1) - merged.mu(:, 2));
merged.meanNum = exp(merged.mu(:, 1));
merged.meanDen = exp(merged.mu(:, 2));
merged.sdAxes = zeros(kk, 2);
merged.angle = zeros(kk, 1);
for g = 1:kk
    [V, D] = eig(merged.Sigma(:, :, g));
    [ev, iv] = sort(diag(D), 'descend');
    merged.sdAxes(g, :) = sqrt(max(ev, 0))';
    v = V(:, iv(1));
    merged.angle(g) = mod(atan2d(v(1), v(2)), 180);
end
merged.components = model;
merged.groupOf = groupOf;
merged.kFit = model.k;
merged.mergeTolerance = tolerance;
end
