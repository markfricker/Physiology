classdef testReporterCalibrate < matlab.unittest.TestCase
%TESTREPORTERCALIBRATE  Unit tests for bindingCalibrate and reporterCalibrate.

    methods (Static)
        function R = forwardRatio(Q, rMin, rMax, beta)
            % ratio of a probe with Q = ([X]/Kd)^n: inverse of
            % Q = beta*(R - Rmin)/(Rmax - R)
            R = (beta*rMin + Q*rMax) ./ (beta + Q);
        end
    end

    methods (Test)

        function bindingRecoversConcentration(tc)
            kd = 250; n = 1.7; beta = 1.5; rMin = 0.6; rMax = 2.4;
            ca = [50 100 250 500 1000];
            R = testReporterCalibrate.forwardRatio((ca/kd).^n, rMin, rMax, beta);
            p = struct('rMin', rMin, 'rMax', rMax, 'iFactor', beta, ...
                'hillCoeff', n, 'scale', 'linear', 'kd', kd);
            [f, v] = bindingCalibrate(R, p);
            tc.verifyEqual(double(v), ca, 'RelTol', 1e-4);
            tc.verifyEqual(double(f), (ca/kd).^n ./ (1 + (ca/kd).^n), 'AbsTol', 1e-5);
            tc.verifyClass(v, 'single');
        end

        function bindingRecoversPh(tc)
            pKa = 6.9; beta = 1; rMin = 0.3; rMax = 3;
            pH = 6.2:0.2:7.6;
            R = testReporterCalibrate.forwardRatio(10.^(pH - pKa), rMin, rMax, beta);
            p = struct('rMin', rMin, 'rMax', rMax, 'iFactor', beta, ...
                'hillCoeff', 1, 'scale', 'log', 'pKa', pKa);
            [~, v] = bindingCalibrate(R, p);
            tc.verifyEqual(double(v), pH, 'AbsTol', 1e-4);
        end

        function bindingClipsAndKeepsNaN(tc)
            p = struct('rMin', 1, 'rMax', 2, 'kd', 100);
            [f, v] = bindingCalibrate(single([0.5 NaN 5]), p);
            tc.verifyTrue(isnan(f(2)) && isnan(v(2)));
            tc.verifyEqual(double(f([1 3])), [0.001 0.999], 'AbsTol', 1e-6);
            tc.verifyTrue(all(isfinite(v([1 3]))));
        end

        function bindingKeepsSize(tc)
            p = struct('rMin', 1, 'rMax', 2, 'kd', 100);
            R = 1 + rand(4, 5, 1, 3, 2, 'single');
            [f, v] = bindingCalibrate(R, p);
            tc.verifySize(f, size(R));
            tc.verifySize(v, size(R));
        end

        function redoxMatchesRedoxCalibrate(tc)
            r = struct('type', 'redox', 'rMin', 0.1, 'rMax', 1, 'iFactor', 5.5, ...
                'midpoint', -280, 'electrons', 2, 'pH0', 7, 'temp', 293, 'pH', 7.2);
            R = single(linspace(0.05, 1.1, 20));
            [o1, e1] = reporterCalibrate(R, r);
            [o2, e2] = redoxCalibrate(R, struct('rMin', 0.1, 'rMax', 1, 'iFactor', 5.5, ...
                'midpoint', -280, 'temp', 293, 'pH', 7.2, 'pH0', 7, 'n', 2));
            tc.verifyEqual(o1, o2);
            tc.verifyEqual(e1, e2);
        end

        function phAndBindingDispatch(tc)
            r = struct('type', 'pH', 'rMin', 0.3, 'rMax', 3, 'iFactor', 1, ...
                'hillCoeff', 1, 'pKa', 6.9);
            R = testReporterCalibrate.forwardRatio(10.^(7.1 - 6.9), 0.3, 3, 1);
            [~, v] = reporterCalibrate(R, r);
            tc.verifyEqual(double(v), 7.1, 'AbsTol', 1e-4);
            r = struct('type', 'binding', 'rMin', 0.3, 'rMax', 3, 'iFactor', 1, ...
                'hillCoeff', 1, 'kd', 224);
            R = testReporterCalibrate.forwardRatio(400/224, 0.3, 3, 1);
            [~, v] = reporterCalibrate(R, r);
            tc.verifyEqual(double(v), 400, 'RelTol', 1e-4);
        end

        function fractionIsLinearWithUnitIFactor(tc)
            r = struct('type', 'fraction', 'rMin', 1, 'rMax', 3, 'iFactor', 1);
            [f, c] = reporterCalibrate(single([0 1 2 3 4 NaN]), r);
            tc.verifyEqual(double(f), [0 0 0.5 1 1 NaN], 'AbsTol', 1e-6);
            tc.verifyEqual(c, f);
        end

        function unknownTypeErrors(tc)
            tc.verifyError(@() reporterCalibrate(1, struct('type', 'magic')), ...
                'reporterCalibrate:type');
        end
    end
end
