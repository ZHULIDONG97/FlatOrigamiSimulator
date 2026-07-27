% Compute and draw the square-twist type 4 folding path.
clear;
clc;
close all;

scriptDir = fileparts(mfilename('fullpath'));
addpath(fullfile(fileparts(scriptDir), 'Common'));

% Parameters specific to type 4.
nSteps = 50;
axialStiffness = 1e7;
prestressLevel = 1e7;
regularization = 0;
tolerance = 1e-5;
initialControlEdge = 24;
finalControlEdges = [21 22 23 24];
mvAssignment = pi * [1 -1 1 -1 -1 1 1 -1 1 1 -1 1]';
plotIterations = true;
scaleFactor = 1;
viewAngle = [0 90];
axisLimits = [-2.21 2.21; -2.21 2.21; -2 2];

result = solveSquareTwist(mvAssignment, initialControlEdge, finalControlEdges, ...
    'mountainValley', [], nSteps, axialStiffness, prestressLevel, ...
    regularization, tolerance);
if plotIterations
    plotConfigurationHistory(result.XYZ_iter, result.sides, result.creases, ...
        result.faces_v, result.iRotation, result.rotangle_iter(:,1), ...
        result.rotangle_iter, scaleFactor, viewAngle, axisLimits);
end

numSteps = numel(result.energy);
figure;
plot(0:numSteps, [result.en_initial, result.energy], 'LineWidth', 1.5);
xlabel('Iteration');
ylabel('Strain energy');
grid on;
fontsize(15, 'points');
