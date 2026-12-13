classdef testRatioGmm < matlab.unittest.TestCase
%TESTRATIOGMM Ratio populations: ratioGmmFit, ratioGmmClassify, ratioGmmEllipse.
%
% Synthetic populations are exact Gaussians in [log num, log den]: log den
% spreads widely (brightness), log ratio narrowly around the population's
% ratio, so each population lies along a diagonal of the log scatter.

    methods (Static)
        function [num, den, cls] = populations(n, ratios, fractions, brightness, sdRatio, seed)
            % n pixels; ratios/fractions/brightness per population
            if nargin < 4 || isempty(brightness), brightness = 500 * ones(size(ratios)); end
            if nargin < 5 || isempty(sdRatio), sdRatio = 0.06; end
            if nargin < 6, seed = 1; end
            s = RandStream('mt19937ar', 'Seed', seed);
            counts = round(n * fractions / sum(fractions));
            num = []; den = []; cls = [];
            for c = 1:numel(ratios)
                logDen = log(brightness(c)) + 0.35 * randn(s, counts(c), 1);
                logR = log(ratios(c)) + sdRatio * randn(s, counts(c), 1);
                num = [num; exp(logDen + logR)]; %#ok<AGROW>
                den = [den; exp(logDen)]; %#ok<AGROW>
                cls = [cls; c * ones(counts(c), 1)]; %#ok<AGROW>
            end
        end
    end

    methods (Test)

        function recoversTwoPopulationsSorted(tc)
            % given in descending ratio order: the output must be ascending
            [num, den] = testRatioGmm.populations(2e5, [2 0.5], [0.7 0.3]);
            m = ratioGmmFit(num, den, struct('k', 2));
            tc.verifyEqual(m.k, 2);
            tc.verifyEqual(m.ratio, [0.5; 2], 'RelTol', 0.01);
            tc.verifyEqual(m.weight, [0.3; 0.7], 'AbsTol', 0.01);
            tc.verifyEqual(m.meanDen, [500; 500], 'RelTol', 0.02);
            tc.verifyEqual(m.meanNum, m.ratio .* m.meanDen, 'RelTol', 1e-10);
            tc.verifyTrue(m.converged);
            tc.verifyEqual(m.nPixels, 2e5, 'RelTol', 1e-12);   % every valid pixel
            % major axis along the diagonal (45 deg), minor = ratio spread
            tc.verifyEqual(m.angle, [45; 45], 'AbsTol', 2);
            tc.verifyEqual(m.sdAxes(:, 2), 0.06 / sqrt(2) * [1; 1], 'RelTol', 0.1);
        end

        function matchesFitgmdistUnweighted(tc)
            tc.assumeNotEmpty(which('fitgmdist'), 'Statistics and Machine Learning Toolbox needed');
            [num, den] = testRatioGmm.populations(5e4, [0.6 1.5], [0.5 0.5], [300 600], 0.1, 2);
            m = ratioGmmFit(num, den, struct('k', 2));
            g = fitgmdist([log(num) log(den)], 2, 'Replicates', 5, ...
                'Options', statset('MaxIter', 1000));
            [~, o] = sort(exp(g.mu(:, 1) - g.mu(:, 2)));
            tc.verifyEqual(m.mu, g.mu(o, :), 'AbsTol', 0.01);
            tc.verifyEqual(m.Sigma, g.Sigma(:, :, o), 'AbsTol', 0.005);
            tc.verifyEqual(m.weight, g.ComponentProportion(o)', 'AbsTol', 0.01);
            % exact pixel log-likelihood: at most fitgmdist's maximum, and
            % within 1e-4 per pixel of it (the binned fit is a hair off the
            % raw-pixel optimum)
            tc.verifyLessThan(m.logL, -g.NegativeLogLikelihood + 1e-6 * numel(num));
            tc.verifyEqual(m.logL, -g.NegativeLogLikelihood, 'AbsTol', 1e-4 * numel(num));
        end

        function intensityWeightingMatchesReplication(tc)
            % weighted fit = an unweighted fit with every pixel repeated
            % in proportion to mean(num, den) (RRA's weighted mode)
            tc.assumeNotEmpty(which('fitgmdist'), 'Statistics and Machine Learning Toolbox needed');
            % equal pixel counts, the high-ratio population 4x brighter
            [num, den] = testRatioGmm.populations(2e4, [0.5 2], [0.5 0.5], [20 80], 0.1, 3);
            m = ratioGmmFit(num, den, struct('k', 2, 'weighting', 'intensity'));
            reps = round((num + den) / 2);
            idx = repelem((1:numel(num))', reps);
            g = fitgmdist([log(num(idx)) log(den(idx))], 2, 'Replicates', 3);
            [~, o] = sort(exp(g.mu(:, 1) - g.mu(:, 2)));
            tc.verifyEqual(m.mu, g.mu(o, :), 'AbsTol', 0.02);
            tc.verifyEqual(m.weight, g.ComponentProportion(o)', 'AbsTol', 0.01);
            % and the weighting matters: bright population dominates
            tc.verifyGreaterThan(m.weight(2), 0.8);
            mp = ratioGmmFit(num, den, struct('k', 2));
            tc.verifyEqual(mp.weight, [0.5; 0.5], 'AbsTol', 0.01);
            tc.verifyEqual(m.weighting, 'intensity');
        end

        function kAutoPicksTrueK(tc)
            [num, den] = testRatioGmm.populations(1e5, [0.4 1 2.5], [0.3 0.4 0.3]);
            m = ratioGmmFit(num, den, struct('kAuto', true, 'kMax', 5));
            tc.verifyEqual(m.k, 3);
            tc.verifyEqual(m.ratio, [0.4; 1; 2.5], 'RelTol', 0.01);
            tc.verifySize(m.bicByK, [5 1]);
            [~, kBest] = min(m.bicByK);
            tc.verifyEqual(kBest, 3);
            tc.verifyTrue(m.kAuto);
        end

        function oneComponent(tc)
            [num, den] = testRatioGmm.populations(1e4, 1.3, 1);
            m = ratioGmmFit(num, den, struct('k', 1));
            tc.verifyEqual(m.ratio, 1.3, 'RelTol', 0.01);
            tc.verifyEqual(m.weight, 1, 'AbsTol', 1e-12);
        end

        function diagonalCovariance(tc)
            [num, den] = testRatioGmm.populations(2e4, [0.5 2], [0.5 0.5]);
            m = ratioGmmFit(num, den, struct('k', 2, 'covariance', 'diagonal'));
            for c = 1:2
                tc.verifyEqual(m.Sigma(1, 2, c), 0);
            end
            tc.verifyEqual(m.covariance, 'diagonal');
            tc.verifyEqual(m.nParams, 1 + 4 + 4);
        end

        function reproducibleWithSeed(tc)
            [num, den] = testRatioGmm.populations(2e4, [0.5 1 2], [1 1 1]);
            a = ratioGmmFit(num, den, struct('k', 3, 'seed', 7));
            b = ratioGmmFit(num, den, struct('k', 3, 'seed', 7));
            tc.verifyEqual(a.mu, b.mu);
            % and the global stream is not touched
            rng(11); x = rand;
            rng(11); ratioGmmFit(num, den, struct('k', 2)); y = rand;
            tc.verifyEqual(x, y);
        end

        function invalidPixelsIgnored(tc)
            [num, den] = testRatioGmm.populations(2e4, [0.5 2], [0.5 0.5]);
            m0 = ratioGmmFit(num, den, struct('k', 2));
            numBad = [num; 0; -3; NaN; Inf; 5];
            denBad = [den; 4; 4; 4; 4; 0];
            m1 = ratioGmmFit(numBad, denBad, struct('k', 2));
            tc.verifyEqual(m1.mu, m0.mu, 'AbsTol', 1e-9);
            tc.verifyError(@() ratioGmmFit([1 2 3], [1 2 3]), 'ratioGmmFit:tooFewPixels');
            tc.verifyError(@() ratioGmmFit(num, den, struct('weighting', 'x')), 'ratioGmmFit:weighting');
        end

        function classifiesPixels(tc)
            [num, den, cls] = testRatioGmm.populations(4e4, [0.5 2], [0.5 0.5]);
            m = ratioGmmFit(num, den, struct('k', 2));
            % as a [Y X 1 Z T] stack
            sz = [100 100 1 2 2];
            N = reshape(num, sz); D = reshape(den, sz);
            [L, pm] = ratioGmmClassify(m, N, D);
            tc.verifyClass(L, 'uint8');
            tc.verifySize(L, sz);
            tc.verifyEqual(mean(double(L(:)) == cls), 1, 'AbsTol', 1e-3);
            tc.verifyGreaterThanOrEqual(min(pm(:)), single(0.5));
            % mask and invalid pixels -> 0, posterior NaN
            mask = true(sz); mask(1:10, :, :, :, :) = false;
            N(11, 1, 1, 1, 1) = 0; D(12, 1, 1, 1, 1) = NaN;
            [L, pm] = ratioGmmClassify(m, N, D, mask);
            tc.verifyTrue(all(L(1:10, :) == 0, 'all'));
            tc.verifyEqual(L(11, 1, 1, 1, 1), uint8(0));
            tc.verifyEqual(L(12, 1, 1, 1, 1), uint8(0));
            tc.verifyTrue(all(isnan(pm(1:10, :)), 'all'));
        end

        function posteriorThresholdLeavesAmbiguous(tc)
            % overlapping populations: some pixels below 0.99 posterior
            [num, den] = testRatioGmm.populations(2e4, [0.8 1.2], [0.5 0.5], [], 0.15);
            m = ratioGmmFit(num, den, struct('k', 2));
            L0 = ratioGmmClassify(m, num, den);
            [L, pm] = ratioGmmClassify(m, num, den, [], 0.99);
            tc.verifyTrue(all(L0 > 0));
            amb = L == 0;
            tc.verifyGreaterThan(nnz(amb), 0);
            tc.verifyTrue(all(pm(amb) < 0.99));
            tc.verifyEqual(L(~amb), L0(~amb));
            % ambiguous pixels have intermediate ratios
            r = num ./ den;
            tc.verifyGreaterThan(min(r(amb)), 0.7);
            tc.verifyLessThan(max(r(amb)), 1.4);
        end

        function mergeJoinsSameRatioSplitByBrightness(tc)
            % ratio 1 at two brightnesses (one population split in two)
            % and ratio 3: k = 3 fit, merge at 5% -> 2 populations
            [num, den, cls] = testRatioGmm.populations(6e4, [1 1 3], [1 1 1], [100 1500 400], 0.05, 4);
            m = ratioGmmFit(num, den, struct('k', 3));
            tc.verifyEqual(m.ratio(1:2), [1; 1], 'RelTol', 0.02);
            g = ratioGmmMerge(m, 0.05);
            tc.verifyEqual(g.k, 2);
            tc.verifyEqual(g.kFit, 3);
            tc.verifyEqual(g.groupOf, [1; 1; 2]);
            tc.verifyEqual(g.ratio, [1; 3], 'RelTol', 0.02);
            tc.verifyEqual(g.weight, [2/3; 1/3], 'AbsTol', 0.01);
            tc.verifyEqual(sum(g.weight), 1, 'AbsTol', 1e-12);
            % moment matching: the group mean is the weighted mean of its
            % components, and its covariance contains their spread
            w = m.weight(1:2) / sum(m.weight(1:2));
            tc.verifyEqual(g.mu(1, :), w' * m.mu(1:2, :), 'AbsTol', 1e-12);
            tc.verifyGreaterThan(g.Sigma(2, 2, 1), max(m.Sigma(2, 2, 1:2)));
            tc.verifyEqual(g.logL, m.logL);
            tc.verifyEqual(g.mu(2, :), m.mu(3, :), 'AbsTol', 1e-12);   % untouched
            % pixels: the two dim/bright classes become group 1
            L = ratioGmmClassify(g, num, den);
            tc.verifyEqual(mean(double(L) == 1 + (cls == 3)), 1, 'AbsTol', 1e-3);
            % ellipses of the group
            E = ratioGmmEllipse(g, 1);
            tc.verifySize(E, [2 1]);
        end

        function mergeToleranceZeroAndChaining(tc)
            [num, den] = testRatioGmm.populations(3e4, [1 1.04 1.08 2], [1 1 1 1], [], 0.01, 5);
            m = ratioGmmFit(num, den, struct('k', 4));
            g0 = ratioGmmMerge(m, 0);
            tc.verifyEqual(g0.k, 4);
            tc.verifyEqual(g0.ratio, m.ratio, 'RelTol', 1e-12);
            % 1, 1.04, 1.08 differ by ~4% step to step: chained into one
            g = ratioGmmMerge(m, 0.05);
            tc.verifyEqual(g.groupOf, [1; 1; 1; 2]);
            tc.verifyError(@() ratioGmmMerge(g, 0.05), 'ratioGmmMerge:merged');
            tc.verifyError(@() ratioGmmMerge(m, -1), 'ratioGmmMerge:tolerance');
            % posterior threshold acts on the group posterior: a pixel
            % between populations 1 and 2 of the group is not ambiguous
            [~, pm] = ratioGmmClassify(g, num, den);
            [~, pm0] = ratioGmmClassify(m, num, den);
            tc.verifyGreaterThanOrEqual(min(pm - pm0), -1e-6);
        end

        function ellipsesAtMahalanobisRadius(tc)
            [num, den] = testRatioGmm.populations(2e4, [0.5 2], [0.5 0.5], [], 0.1);
            m = ratioGmmFit(num, den, struct('k', 2));
            E = ratioGmmEllipse(m, [1 2], 50);
            tc.verifySize(E, [2 2]);
            for c = 1:2
                for j = 1:2
                    P = log(E{c, j}) - m.mu(c, :);
                    d2 = sum((P / m.Sigma(:, :, c)) .* P, 2);
                    tc.verifyEqual(sqrt(d2), j * ones(50, 1), 'AbsTol', 1e-9);
                    tc.verifyEqual(E{c, j}(1, :), E{c, j}(end, :), 'AbsTol', 1e-9);
                end
            end
        end

    end
end
