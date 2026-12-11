function model = ratioGmmFit(num, den, opts)
%RATIOGMMFIT  Gaussian mixture populations of a ratio scatter (log num vs log den).
%
%   model = ratioGmmFit(num, den)
%   model = ratioGmmFit(num, den, opts)
%
% Fits a k-component Gaussian mixture to the pixels of a two-channel ratio
% image in the space x = [log(num) log(den)]. In that space a population
% with one ratio is a diagonal line whatever its brightness, and shot-noise
% spread is close to Gaussian, so each component is one ratio population.
%
% The pixels are first binned into a 2-D histogram (opts.bins^2 bins over
% the 0.05-99.95 % range of each log channel; pixels outside it are left
% out) and a weighted EM is run on the occupied bin centres. Its cost does
% not depend on the number of pixels or on the weighting. Bin weights are
% pixel counts ('pixels') or the summed pixel intensity mean(num, den)
% ('intensity': bright pixels count more, as RRA's weighted mode, without
% replicating pixels). The bin width enters each covariance as h^2/12
% (Sheppard's correction), so narrow populations are not under-estimated.
%
% Log-likelihood, AIC and BIC are evaluated exactly on every valid pixel
% (histogram tails included): the weighted mean log density times the
% number of valid pixels n, so they are on the pixel scale in both
% weightings, and BIC uses log(n). With
% opts.kAuto, k = argmin BIC over 1..opts.kMax. With millions of pixels and
% populations that are not exactly Gaussian, BIC tends to favour more
% components: keep kMax small.
%
% Components are sorted by ratio, ascending: component 1 is always the
% lowest-ratio population (e.g. the most reduced for roGFP 405/488).
%
% INPUTS
%   num, den - numerator and denominator intensities, background
%              corrected, any equal size (pixels with num <= 0, den <= 0 or
%              non-finite values are left out).
%   opts     - struct, all optional:
%     k           components (default 2), used when kAuto is false
%     kAuto       true: choose k by BIC over 1..kMax (default false)
%     kMax        largest k tried with kAuto (default 4)
%     weighting   'pixels' (default) | 'intensity'
%     bins        histogram bins per axis (default 256)
%     replicates  EM restarts per k, best log-likelihood kept (default 5)
%     covariance  'full' (default) | 'diagonal'
%     maxIter     EM iterations (default 500)
%     tol         relative log-likelihood change to stop (default 1e-7)
%     seed        random seed of the k-means++ starts (default 0; the
%                 global random stream is not touched)
%
% OUTPUT model, struct:
%   k, mu (k x 2, [log num, log den]), Sigma (2 x 2 x k), weight (k x 1,
%   mixing proportions in the chosen weighting), ratio (k x 1, =
%   exp(mu1 - mu2): the ratio of the component's geometric-mean num and
%   den), meanNum, meanDen (k x 1 geometric means), sdAxes (k x 2, SDs
%   along the principal axes, log units, major first), angle (k x 1,
%   degrees, of the major axis from the log den axis), logL, AIC, BIC,
%   nParams, nPixels, bicByK (kMax x 1 with kAuto, else NaN except at k),
%   converged, iterations, weighting, covariance, range (2 x 2, rows
%   [log num; log den], [min max]).

if nargin < 3 || isempty(opts), opts = struct(); end
k        = getOpt(opts, 'k', 2);
kAuto    = logical(getOpt(opts, 'kAuto', false));
kMax     = getOpt(opts, 'kMax', 4);
weighting = lower(char(getOpt(opts, 'weighting', 'pixels')));
nBins    = getOpt(opts, 'bins', 256);
nRep     = max(1, round(getOpt(opts, 'replicates', 5)));
covType  = lower(char(getOpt(opts, 'covariance', 'full')));
maxIter  = getOpt(opts, 'maxIter', 500);
tol      = getOpt(opts, 'tol', 1e-7);
seed     = getOpt(opts, 'seed', 0);
if ~any(strcmp(weighting, {'pixels', 'intensity'}))
    error('ratioGmmFit:weighting', 'weighting must be ''pixels'' or ''intensity''.')
end
if ~any(strcmp(covType, {'full', 'diagonal'}))
    error('ratioGmmFit:covariance', 'covariance must be ''full'' or ''diagonal''.')
end

% --- valid pixels -> log space ------------------------------------------
num = double(num(:));
den = double(den(:));
ok = isfinite(num) & isfinite(den) & num > 0 & den > 0;
num = num(ok);
den = den(ok);
if numel(num) < 10
    error('ratioGmmFit:tooFewPixels', 'Fewer than 10 valid pixels to fit.')
end
X = [log(num) log(den)];
if strcmp(weighting, 'intensity')
    wPix = (num + den) / 2;
else
    wPix = ones(size(num));
end

% --- 2-D histogram --------------------------------------------------------
range = zeros(2, 2);
sub = zeros(size(X));
keep = true(size(X, 1), 1);
h = zeros(1, 2);
for d = 1:2
    lim = prctile(X(:, d), [0.05 99.95]);
    if lim(2) <= lim(1)
        lim = lim(1) + [-0.5 0.5];      % one value: give the axis a width
    end
    range(d, :) = lim;
    h(d) = diff(lim) / nBins;
    s = floor((X(:, d) - lim(1)) / h(d)) + 1;
    s(X(:, d) == lim(2)) = nBins;
    keep = keep & s >= 1 & s <= nBins;
    sub(:, d) = s;
end
sub = sub(keep, :);
nAll = size(X, 1);
binW = accumarray(sub, wPix(keep), [nBins nBins]);
occupied = find(binW > 0);
[i1, i2] = ind2sub([nBins nBins], occupied);
C = [range(1, 1) + (i1 - 0.5) * h(1), range(2, 1) + (i2 - 0.5) * h(2)];
w = binW(occupied);
w = w / sum(w);
floorCov = diag(h .^ 2 / 12) + 1e-9 * eye(2);

% --- fit one or several k -------------------------------------------------
stream = RandStream('mt19937ar', 'Seed', seed);
if kAuto
    ks = 1:max(1, round(kMax));
else
    ks = max(1, round(k));
end
nParamsOf = @(kk) (kk - 1) + 2 * kk + kk * (3 * strcmp(covType, 'full') + 2 * strcmp(covType, 'diagonal'));
bicByK = NaN(max(ks), 1);
best = [];
for kk = ks
    if kk > numel(w)
        break        % fewer occupied bins than components
    end
    fitK = [];
    for r = 1:nRep
        f = emFit(C, w, kk, covType, floorCov, maxIter, tol, stream);
        if isempty(fitK) || f.meanLogL > fitK.meanLogL
            fitK = f;
        end
    end
    % exact log-likelihood over every valid pixel (tails included)
    fitK.logL = nAll * pixelMeanLogL(X, wPix, fitK);
    fitK.nParams = nParamsOf(kk);
    fitK.BIC = -2 * fitK.logL + fitK.nParams * log(nAll);
    fitK.AIC = -2 * fitK.logL + 2 * fitK.nParams;
    bicByK(kk) = fitK.BIC;
    if isempty(best) || fitK.BIC < best.BIC || ~kAuto
        best = fitK;
    end
end

% --- sort by ratio and describe ------------------------------------------
ratio = exp(best.mu(:, 1) - best.mu(:, 2));
[ratio, order] = sort(ratio);
kk = numel(ratio);
model = struct();
model.k = kk;
model.mu = best.mu(order, :);
model.Sigma = best.Sigma(:, :, order);
model.weight = best.pi(order);
model.ratio = ratio;
model.meanNum = exp(model.mu(:, 1));
model.meanDen = exp(model.mu(:, 2));
model.sdAxes = zeros(kk, 2);
model.angle = zeros(kk, 1);
for c = 1:kk
    [V, D] = eig(model.Sigma(:, :, c));
    [ev, iv] = sort(diag(D), 'descend');
    model.sdAxes(c, :) = sqrt(max(ev, 0))';
    v = V(:, iv(1));                           % [num; den] direction
    model.angle(c) = mod(atan2d(v(1), v(2)), 180);
end
model.logL = best.logL;
model.AIC = best.AIC;
model.BIC = best.BIC;
model.nParams = best.nParams;
model.nPixels = nAll;
model.bicByK = bicByK;
model.kAuto = kAuto;
model.converged = best.converged;
model.iterations = best.iterations;
model.weighting = weighting;
model.covariance = covType;
model.range = range;
end

% =========================================================================
function f = emFit(C, w, k, covType, floorCov, maxIter, tol, stream)
% Weighted EM on points C (m x 2) with weights w (sum 1).
m = size(C, 1);
mu0 = w' * C;
d0 = C - mu0;
cov0 = (w .* d0)' * d0 + floorCov;

% k-means++ starts, weighted by w
mu = zeros(k, 2);
mu(1, :) = C(randsampleW(w, stream), :);
D2 = sum((C - mu(1, :)) .^ 2, 2);
for c = 2:k
    p = w .* D2;
    if sum(p) <= 0, p = w; end
    mu(c, :) = C(randsampleW(p / sum(p), stream), :);
    D2 = min(D2, sum((C - mu(c, :)) .^ 2, 2));
end
Sigma = repmat(cov0, [1 1 k]);
if strcmp(covType, 'diagonal')
    Sigma = repmat(diag(diag(cov0)), [1 1 k]);
end
pik = ones(k, 1) / k;

prev = -Inf;
converged = false;
it = 0;
for it = 1:maxIter
    % E-step
    logP = componentLogPdf(C, mu, Sigma) + log(pik)';
    mx = max(logP, [], 2);
    lse = mx + log(sum(exp(logP - mx), 2));
    R = exp(logP - lse);
    meanLogL = w' * lse;
    if abs(meanLogL - prev) <= tol * max(1, abs(meanLogL))
        converged = true;
        break
    end
    prev = meanLogL;
    % M-step
    wR = w .* R;
    Nk = sum(wR, 1)';
    for c = 1:k
        if Nk(c) < 1e-10
            % empty component: restart it on a random bin
            mu(c, :) = C(randsampleW(w, stream), :);
            Sigma(:, :, c) = cov0;
            Nk(c) = 1 / m;
            continue
        end
        mu(c, :) = wR(:, c)' * C / Nk(c);
        d = C - mu(c, :);
        S = (wR(:, c) .* d)' * d / Nk(c);
        if strcmp(covType, 'diagonal')
            S = diag(diag(S));
        end
        Sigma(:, :, c) = (S + S') / 2 + floorCov;
    end
    pik = Nk / sum(Nk);
end
f = struct('mu', mu, 'Sigma', Sigma, 'pi', pik, 'meanLogL', meanLogL, ...
    'converged', converged, 'iterations', it);
end

function m = pixelMeanLogL(X, wPix, f)
% weighted mean log mixture density of the pixels, in chunks
chunk = 2e6;
s = 0;
for i0 = 1:chunk:size(X, 1)
    ii = i0:min(i0 + chunk - 1, size(X, 1));
    logP = componentLogPdf(X(ii, :), f.mu, f.Sigma) + log(f.pi)';
    mx = max(logP, [], 2);
    s = s + wPix(ii)' * (mx + log(sum(exp(logP - mx), 2)));
end
m = s / sum(wPix);
end

function L = componentLogPdf(X, mu, Sigma)
% log N(X | mu_c, Sigma_c) for every component, m x k
k = size(mu, 1);
L = zeros(size(X, 1), k);
for c = 1:k
    [R, p] = chol(Sigma(:, :, c));
    if p > 0
        R = chol(Sigma(:, :, c) + 1e-6 * trace(Sigma(:, :, c)) * eye(2));
    end
    z = (X - mu(c, :)) / R;
    L(:, c) = -0.5 * sum(z .^ 2, 2) - sum(log(diag(R))) - log(2 * pi);
end
end

function i = randsampleW(p, stream)
cp = cumsum(p(:));
i = find(cp >= rand(stream) * cp(end), 1);
if isempty(i), i = numel(cp); end
end

function v = getOpt(s, name, default)
if isfield(s, name) && ~isempty(s.(name))
    v = s.(name);
else
    v = default;
end
end
