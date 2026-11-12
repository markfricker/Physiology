classdef testPhysiologyConvertToRgb < matlab.unittest.TestCase
%TESTPHYSIOLOGYCONVERTTORGB  Unit tests for physiologyConvertToRgb.m.
%
% USAGE
%   results = runtests('tests/testPhysiologyConvertToRgb');
%
% COVERAGE
%   Black background: S = 1, V = sqrt(I)                             — 1 test
%   White background: V = 1, S = I                                   — 1 test
%   intensityScaled: brightness comparable across sections; the
%     default still rescales each plane                              — 1 test

    methods (TestClassSetup)
        function addPaths(tc) %#ok<MANU>
            root = fullfile(fileparts(mfilename('fullpath')), '..');
            addpath(fullfile(root, 'utils'), fullfile(root, 'src'));
        end
    end

    methods (Static)
        function [S, I, M, cmap] = setup()
            % one mid-ratio value everywhere; two sections of different brightness
            S = 0.5 * ones(4, 4, 1, 2, 1, 'single');
            I = zeros(4, 4, 1, 2, 1, 'single');
            I(:,:,1,1) = 0.25;  I(:,:,1,2) = 1;
            I(1,1,1,:) = 0;     % a zero pixel so per-plane mat2gray stretches
            M = true(4, 4);
            cmap = hsv(256);
        end

        function H = hsvAt(rgb, z)
            H = reshape(rgb2hsv(double(squeeze(rgb(2,2,1,z,1,:))') / 255), 1, 3);
        end
    end

    methods (Test)
        function testBlackBackgroundCodesValue(tc)
            [S, I, M, c] = tc.setup();
            rgb = physiologyConvertToRgb(S, I, M, 0, 1, false, c, false, 0, 1, true);
            h = tc.hsvAt(rgb, 1);
            tc.verifyEqual(h(2), 1, 'AbsTol', 0.02);
            tc.verifyEqual(h(3), sqrt(0.25), 'AbsTol', 0.02);
        end

        function testWhiteBackgroundCodesSaturation(tc)
            [S, I, M, c] = tc.setup();
            rgb = physiologyConvertToRgb(S, I, M, 0, 1, true, c, false, 0, 1, true);
            h = tc.hsvAt(rgb, 1);
            tc.verifyEqual(h(3), 1, 'AbsTol', 0.02);
            tc.verifyEqual(h(2), 0.25, 'AbsTol', 0.02);   % linear: dim pixels fade to white
        end

        function testScaledKeepsBrightnessAcrossSections(tc)
            [S, I, M, c] = tc.setup();
            rgb = physiologyConvertToRgb(S, I, M, 0, 1, false, c, false, 0, 1, true);
            tc.verifyLessThan(tc.hsvAt(rgb, 1) * [0;0;1], tc.hsvAt(rgb, 2) * [0;0;1] - 0.3);
            % default: each plane stretched to its own maximum
            rgb = physiologyConvertToRgb(S, I, M, 0, 1, false, c, false, 0, 1);
            tc.verifyEqual(tc.hsvAt(rgb, 1) * [0;0;1], tc.hsvAt(rgb, 2) * [0;0;1], 'AbsTol', 0.02);
        end
    end
end
