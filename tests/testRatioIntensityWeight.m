classdef testRatioIntensityWeight < matlab.unittest.TestCase
%TESTRATIOINTENSITYWEIGHT Brightness weight that ignores the probe's state.
%
% A probe mixture with a fraction x in the Rmax state is simulated from
% rMin, rMax and the instrument factor. reporterCalibrate must recover x
% (so the weight uses the same convention for iFactor as the calibration),
% and (w*N + D) must not change with x.

    properties (TestParameter)
        type = {'redox', 'fraction', 'pH', 'binding'};
    end

    methods (Static)
        function [N, D] = mixture(x, rMin, rMax, k)
            % denominator 1 in the Rmin state, k in the Rmax state
            N = (1 - x) * rMin + x * k * rMax;
            D = (1 - x) + x * k;
        end
    end

    methods (Test)

        function brightnessIndependentOfState(tc, type)
            rMin = 0.3; rMax = 1.8;
            % k = D(Rmax state)/D(Rmin state); roGFP-like: D falls as R rises
            k = 0.4;
            if any(strcmp(type, {'pH', 'binding'}))
                f = 1 / k;     % beta = D(Rmin state)/D(Rmax state)
            else
                f = k;         % delta = D(Rmax state)/D(Rmin state)
            end
            r = struct('type', type, 'rMin', rMin, 'rMax', rMax, 'iFactor', f, ...
                'hillCoeff', 1, 'midpoint', -280, 'electrons', 2, 'temp', 293, ...
                'pH', 7, 'pH0', 7, 'pKa', 7, 'kd', 1, 'unit', 'nM');
            [w, cal] = ratioIntensityWeight(r);
            tc.verifyTrue(cal);
            tc.verifyGreaterThanOrEqual(w, 0);
            x = 0.1:0.1:0.9;
            [N, D] = testRatioIntensityWeight.mixture(x, rMin, rMax, k);
            norm = reporterCalibrate(N ./ D, r);
            tc.verifyEqual(double(norm), x, 'AbsTol', 1e-4, ...
                'simulated mixture does not match reporterCalibrate''s convention');
            I = (w * N + D) / (1 + w);
            tc.verifyEqual(I, repmat(I(1), size(I)), 'RelTol', 1e-10);
        end

        function unchangedDenominatorUsesItAlone(tc)
            w = ratioIntensityWeight(struct('type', 'redox', 'rMin', 0.2, 'rMax', 1, 'iFactor', 1));
            tc.verifyEqual(w, 0);
        end

        function fallsBackToMean(tc)
            % both channels rise with R (k > 1 for redox): no state-free mix
            [w, cal] = ratioIntensityWeight(struct('type', 'redox', 'rMin', 0.1, 'rMax', 1, 'iFactor', 5.5));
            tc.verifyEqual(w, 1); tc.verifyFalse(cal);
            % missing constants
            [w, cal] = ratioIntensityWeight(struct('type', 'redox', 'rMin', NaN, 'rMax', 1, 'iFactor', 1));
            tc.verifyEqual(w, 1); tc.verifyFalse(cal);
            % rMax not above rMin
            [w, cal] = ratioIntensityWeight(struct('type', 'binding', 'rMin', 2, 'rMax', 1, 'iFactor', 1));
            tc.verifyEqual(w, 1); tc.verifyFalse(cal);
        end

    end
end
