function result = solveSquareTwist(mvAssignment, initialControlEdges, finalControlEdges, ...
    controlMode, totalControlAngle, nSteps, axialStiffness, prestressLevel, ...
    regularization, tolerance)
%SOLVESQUARETWIST Compute one square-twist folding path without plotting.

vertices = [
    -2 -2 0;  2 -2 0;  2  2 0; -2  2 0;
     0 -2 0;  1 -2 0;  2  0 0;  2  1 0;
     0  2 0; -1  2 0; -2  0 0; -2 -1 0;
     0 -1 0;  1  0 0;  0  1 0; -1  0 0];
sides = [
    1 5; 5 6; 6 2; 2 7; 7 8; 8 3;
    3 9; 9 10; 10 4; 4 11; 11 12; 12 1];
creases = [
    5 13; 6 14; 7 14; 8 15; 9 15; 10 16;
    11 16; 12 13; 13 14; 14 15; 15 16; 16 13];
edges = [sides; creases];

[faces_v, faces_e, ~, ~, ~, ~, sides_idx, sides, creases_idx, creases] = ...
    FacesGeneration(vertices, edges);
nv = size(vertices, 1);
ne = size(edges, 1);
neo = size(sides, 1);
nei = size(creases, 1);
iR = creases_idx - neo;

% Assemble self-stress force densities for the quadrilateral facets.
faceCount = numel(faces_v);
strutCount = 2*faceCount;
memberCount = ne + strutCount;
unitForceDensities = zeros(faceCount, memberCount);
struts = zeros(strutCount, 2);
strutIndex = 1;
for faceIndex = 1:faceCount
    faceNodes = faces_v{faceIndex};
    faceEdges = faces_e{faceIndex};
    facetVertices = vertices(faceNodes, :);
    facetConnectivity = [
         1 -1  0  0;
         0  1 -1  0;
         0  0  1 -1;
        -1  0  0  1;
         1  0 -1  0;
         0  1  0 -1];
    facetMembers = facetConnectivity * facetVertices;
    facetLengths = vecnorm(facetMembers, 2, 2);
    facetEquilibrium = [
        facetConnectivity' .* (facetMembers(:, 1) ./ facetLengths)';
        facetConnectivity' .* (facetMembers(:, 2) ./ facetLengths)';
        facetConnectivity' .* (facetMembers(:, 3) ./ facetLengths)'];
    selfStress = null(facetEquilibrium);
    forceDensity = sign(selfStress(1)) * selfStress ./ facetLengths;
    unitForceDensities(faceIndex, faceEdges) = forceDensity(1:4);

    struts(strutIndex, :) = faceNodes([1 3]);
    unitForceDensities(faceIndex, ne + strutIndex) = forceDensity(5);
    strutIndex = strutIndex + 1;
    struts(strutIndex, :) = faceNodes([2 4]);
    unitForceDensities(faceIndex, ne + strutIndex) = forceDensity(6);
    strutIndex = strutIndex + 1;
end

q0 = sum(unitForceDensities, 1)';
connectivityPairs = [edges; struts];
C = zeros(memberCount, nv);
for member = 1:memberCount
    C(member, connectivityPairs(member, 1)) = 1;
    C(member, connectivityPairs(member, 2)) = -1;
end


% iRotation = BuildRotationIndices(vertices, edges, faces_e, creases_idx);

nei = numel(creases_idx);
iRotation = zeros(nei, 4);
for i = 1:nei
    edgeIndex = creases_idx(i);
    node2 = edges(edgeIndex, 1);
    node3 = edges(edgeIndex, 2);
    adjacentFaces = find(cellfun(@(faceEdges) any(faceEdges == edgeIndex), faces_e));
    if numel(adjacentFaces) ~= 2
        error('BuildRotationIndices:InvalidCrease', ...
            'Crease %d must belong to exactly two faces.', edgeIndex);
    end

    face1Edges = faces_e{adjacentFaces(1)};
    face2Edges = faces_e{adjacentFaces(2)};
    node1 = previousFaceNode(edges(face1Edges, :), node2, node3);
    node4 = previousFaceNode(edges(face2Edges, :), node2, node3);

    r12 = vertices(node1, :) - vertices(node2, :);
    r32 = vertices(node3, :) - vertices(node2, :);
    if dot(cross(r32, r12), [0 0 1]) > 0
        iRotation(i, :) = [node1, node2, node3, node4];
    else
        iRotation(i, :) = [node1, node3, node2, node4];
    end
end

x = vertices(:, 1);
y = vertices(:, 2);
z = vertices(:, 3);
fixX = 16;
fixY = [16 14];
fixZ = [16 14 15];
[Tf, nfix] = TransformationFixed(fixX, fixY, fixZ, nv);
fixedDofs = sort([fixX(:); fixY(:) + nv; fixZ(:) + 2*nv]);
freeDofs = setdiff((1:3*nv)', fixedDofs, 'stable');

k0 = axialStiffness * ones(memberCount, 1);
q = prestressLevel * q0;
lengths = ((C*x).^2 + (C*y).^2 + (C*z).^2).^0.5;
L = diag(lengths);
L0_1 = inv(diag(k0))*diag(q) + inv(diag(lengths));
en_initial = 0.5*trace(diag(k0)*(L-inv(L0_1)).^2*L0_1);
rotangle_initial = RotationAngle(nei, iRotation, x, y, z);

initialControl = edgeIndices(initialControlEdges, creases_idx);
finalControl = edgeIndices(finalControlEdges, creases_idx);
rotangle_iter = zeros(nei, nSteps + 1);
rotangle_iter(:, 1) = rotangle_initial;
XYZ_iter = cell(1, nSteps);
energy = zeros(1, nSteps);
exitflag_iter = zeros(1, nSteps);
fixedIncrement = zeros(nfix, 1);
freeIdentity = eye(numel(freeDofs));

options = optimoptions('fmincon', 'Algorithm', 'interior-point', ...
    'StepTolerance', 1e-6, 'MaxFunctionEvaluations', 1e6, ...
    'MaxIterations', 1e4, 'Display', 'none', ...
    'SpecifyObjectiveGradient', true, 'SpecifyConstraintGradient', true);

for generation = 1:nSteps
    previousAngles = rotangle_iter(:, generation);
    [iconR, targetangle, predictionCreases, dtheta] = controlStep( ...
        generation, nSteps, controlMode, mvAssignment, totalControlAngle, ...
        initialControl, finalControl, iR, rotangle_initial, previousAngles);

    % Predict a compatible displacement and remove its stiff null-space component.
    K = tangentStiff(x, y, z, C, L0_1, k0, Tf);
    J = TransformationD2R(nei, nv, iRotation, x, y, z);
    Jfree = J(predictionCreases, freeDofs);
    Kfree = K(freeDofs, freeDofs);
    predicted = pinv(Jfree, tolerance) * dtheta;
    nullSpace = null(Jfree, tolerance);
    if isempty(nullSpace)
        du0 = predicted;
    else
        regularizedK = Kfree + regularization*freeIdentity;
        du0 = predicted - nullSpace*inv(nullSpace'*regularizedK*nullSpace) ...
            *nullSpace'*regularizedK*predicted; %#ok<MINV>
    end

    [du, ~, exitflag] = fmincon( ...
        @(increment) Strainenergy(increment, x, y, z, C, k0, L0_1, ...
            fixedIncrement, nv, Tf, nfix, regularization), ...
        du0, [], [], [], [], [], [], ...
        @(increment) GeoCon_FF(increment, x, y, z, iconR, nei, iRotation, ...
            fixedIncrement, Tf, nv, previousAngles, [], [], targetangle, nfix), options);

    displacement = zeros(3*nv, 1);
    displacement(freeDofs) = du;
    x = real(x + displacement(1:nv));
    y = real(y + displacement(nv+1:2*nv));
    z = real(z + displacement(2*nv+1:3*nv));
    lengths = ((C*x).^2 + (C*y).^2 + (C*z).^2).^0.5;
    L = diag(lengths);
    currentEnergy = 0.5*trace(diag(k0)*(L-inv(L0_1)).^2*L0_1);
    currentAngles = RotationAngle_unwrap(nei, iRotation, x, y, z, previousAngles);

    XYZ_iter{generation} = [x y z];
    rotangle_iter(:, generation+1) = currentAngles;
    energy(generation) = currentEnergy;
    exitflag_iter(generation) = exitflag;
    fprintf('Square twist generation %d/%d: energy %.6g, exit flag %d.\n', ...
        generation, nSteps, currentEnergy, exitflag);
end

% Return only geometry and per-generation values needed for inspection and plotting.
result.vertices = vertices;
result.sides = sides;
result.creases = creases;
result.faces_v = faces_v;
result.iRotation = iRotation;
result.XYZ_iter = XYZ_iter;
result.rotangle_iter = rotangle_iter;
result.energy = energy;
result.en_initial = en_initial;
result.exitflag_iter = exitflag_iter;
result.sides_idx = sides_idx;
result.creases_idx = creases_idx;
end

function indices = edgeIndices(edgeNumbers, creases_idx)
indices = zeros(numel(edgeNumbers), 1);
for i = 1:numel(edgeNumbers)
    index = find(creases_idx == edgeNumbers(i), 1);
    if isempty(index)
        error('solveSquareTwist:InvalidControlEdge', ...
            'Edge %d is not an interior crease.', edgeNumbers(i));
    end
    indices(i) = index;
end
end

function [iconR, targetangle, predictionCreases, dtheta] = controlStep( ...
    generation, nSteps, mode, mvAssignment, totalControlAngle, ...
    initialControl, finalControl, allCreases, initialAngles, previousAngles)

if strcmp(mode, 'uniform')
    iconR = initialControl;
    predictionCreases = initialControl;
    targetangle = initialAngles(initialControl) ...
        + generation*(totalControlAngle/nSteps);
    dtheta = targetangle - previousAngles(predictionCreases);
    return
end
if ~strcmp(mode, 'mountainValley')
    error('solveSquareTwist:InvalidControlMode', 'Unknown control mode: %s.', mode);
end
if numel(mvAssignment) ~= numel(allCreases)
    error('solveSquareTwist:InvalidAssignment', ...
        'The mountain-valley assignment must match the crease count.');
end

if generation == 1
    iconR = initialControl;
    targetangle = mvAssignment(iconR)/nSteps;
    predictionCreases = allCreases;
    dtheta = mvAssignment(predictionCreases)/nSteps;
elseif generation < nSteps
    iconR = initialControl;
    targetangle = generation*mvAssignment(iconR)/nSteps;
    predictionCreases = initialControl;
    dtheta = targetangle - previousAngles(predictionCreases);
else
    iconR = finalControl;
    targetangle = mvAssignment(iconR);
    predictionCreases = finalControl;
    dtheta = targetangle - previousAngles(predictionCreases);
end

end

function node = previousFaceNode(faceEdges, node2, node3)
rows2 = find(any(faceEdges == node2, 2));
rows3 = find(any(faceEdges == node3, 2));
creaseRow = intersect(rows2, rows3);
if isscalar(creaseRow)
    previousRow = mod(creaseRow - 2, size(faceEdges, 1)) + 1;
    node = setdiff(faceEdges(previousRow, :), [node2, node3]);
else
    node = [];
end
if ~isscalar(node)
    error('BuildRotationIndices:InvalidFace', ...
        'Unable to identify the adjacent vertex for a crease.');
end
end

