function [label, postMax] = ratioGmmClassify(model, num, den, mask, posteriorMin)
%RATIOGMMCLASSIFY  Assign pixels to the ratio populations of a ratioGmmFit model.
%
%   label = ratioGmmClassify(model, num, den)
%   [label, postMax] = ratioGmmClassify(model, num, den, mask, posteriorMin)
%
% Each valid pixel gets the component with the largest posterior
% probability under the model, evaluated at [log(num) log(den)]. One
% model fitted over a range of frames classifies every frame, so the
% fraction of pixels in each population can be followed over time.
%
% A merged model (ratioGmmMerge) is classified with its original
% components; their posteriors are summed over each group and the pixel
% gets the group with the largest total.
%
% INPUTS
%   model        - output of ratioGmmFit or ratioGmmMerge.
%   num, den     - background-corrected intensities, equal size (any
%                  dimensions, e.g. [Y X 1 Z T]).
%   mask         - optional logical of the same size (or [] = all): pixels
%                  to classify, e.g. objects AND noise floor.
%   posteriorMin - optional, 0 (default) to 0.99: pixels whose largest
%                  posterior is below it get label 0 (ambiguous).
% OUTPUTS
%   label   - uint8, size of num: 0 = not valid / outside mask / ambiguous,
%             else the component (1 = lowest ratio).
%   postMax - single, size of num: the largest posterior (NaN where not
%             evaluated).

if nargin < 4, mask = []; end
if nargin < 5 || isempty(posteriorMin), posteriorMin = 0; end
if ~isequal(size(num), size(den))
    error('ratioGmmClassify:size', 'num and den must be the same size.')
end
if ~isempty(mask) && ~isequal(size(mask), size(num))
    error('ratioGmmClassify:maskSize', 'mask must be the size of num.')
end
if model.k > intmax('uint8')
    error('ratioGmmClassify:tooMany', 'At most 255 components.')
end

label = zeros(size(num), 'uint8');
postMax = NaN(size(num), 'single');
valid = isfinite(num) & isfinite(den) & num > 0 & den > 0;
if ~isempty(mask)
    valid = valid & logical(mask);
end
idx = find(valid);

groupOf = [];
if isfield(model, 'components')      % merged: classify by groups of components
    groupOf = model.groupOf(:);
    model = model.components;
end

% precompute the components' Cholesky factors
k = model.k;
Rc = cell(k, 1);
logNorm = zeros(1, k);
for c = 1:k
    S = model.Sigma(:, :, c);
    [R, p] = chol(S);
    if p > 0
        R = chol(S + 1e-6 * trace(S) * eye(2));
    end
    Rc{c} = R;
    logNorm(c) = log(model.weight(c)) - sum(log(diag(R))) - log(2 * pi);
end

chunk = 2e6;
for s = 1:chunk:numel(idx)
    ii = idx(s:min(s + chunk - 1, numel(idx)));
    X = [log(double(num(ii))) log(double(den(ii)))];
    L = zeros(numel(ii), k);
    for c = 1:k
        z = (X - model.mu(c, :)) / Rc{c};
        L(:, c) = logNorm(c) - 0.5 * sum(z .^ 2, 2);
    end
    if isempty(groupOf)
        [mx, best] = max(L, [], 2);
        pm = 1 ./ sum(exp(L - mx), 2);      % posterior of the best component
    else
        P = exp(L - max(L, [], 2));
        P = P ./ sum(P, 2);                 % component posteriors
        G = zeros(numel(ii), max(groupOf));
        for c = 1:k
            G(:, groupOf(c)) = G(:, groupOf(c)) + P(:, c);
        end
        [pm, best] = max(G, [], 2);         % group posterior
    end
    best(pm < posteriorMin) = 0;
    label(ii) = uint8(best);
    postMax(ii) = single(pm);
end
end
