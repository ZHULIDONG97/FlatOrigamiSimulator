function result = solveSquareTwistND(mvAssignment, initialControlEdges, finalControlEdges, ...
    controlMode, totalControlAngle, nSteps, axialStiffness, prestressLevel, ...
    regularization, tolerance, predictorPrestressLevel)
%SOLVESQUARETWISTND Solve with scaled variables, shifted energy and analytic Hessian.

if nargin < 11
    predictorPrestressLevel = prestressLevel;
end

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
% Use independent assembled prestress levels for linear prediction and correction.
predictorInvL0 = inv(diag(k0))*diag(predictorPrestressLevel*q0) + inv(diag(lengths));
en_initial = 0.5*trace(diag(k0)*(L-inv(L0_1)).^2*L0_1);
rotangle_initial = RotationAngle(nei, iRotation, x, y, z);

initialControl = edgeIndices(initialControlEdges, creases_idx);
finalControl = edgeIndices(finalControlEdges, creases_idx);
rotangle_iter = zeros(nei, nSteps + 1);
rotangle_iter(:, 1) = rotangle_initial;
XYZ_iter = cell(1, nSteps);
energy = zeros(1, nSteps);
exitflag_iter = zeros(1, nSteps);
iterations = zeros(1,nSteps);
firstOrderOptimality = nan(1,nSteps);
constraintViolation = nan(1,nSteps);
relativeStepSize = nan(1,nSteps);
solverMessages = strings(1,nSteps);
predictorNullity = zeros(1,nSteps);
fixedIncrement = zeros(nfix, 1);
freeIdentity = eye(numel(freeDofs));

options = optimoptions('fmincon', 'Algorithm', 'interior-point', ...
    'StepTolerance', 1e-6, 'MaxFunctionEvaluations', 1e6, ...
    'MaxIterations', 1e4, 'Display', 'none', ...
    'SpecifyObjectiveGradient', true, 'SpecifyConstraintGradient', true);

% Use an identical reference length for both prestress cases.
referenceLength = max(lengths);
referenceRigidity = axialStiffness;
energyDivisor = referenceRigidity*referenceLength;
hatInvL0 = referenceLength*L0_1;
hatEA = (k0.*referenceLength)./energyDivisor;
barInitial = C*(vertices/referenceLength);
lengthInitial = sqrt(sum(barInitial.^2,2));
qInitial = hatEA.*(diag(hatInvL0)-1./lengthInitial);
stressInitial = C'*diag(qInitial)*C;
forceInitial = C'*(qInitial.*barInitial);
unscaledInitialBarrier = options.InitBarrierParam;
% Divide the initial barrier by the same energy scale as U-U_initial.
options = optimoptions(options,'OptimalityTolerance',1e-6, ...
    'StepTolerance',1e-12,'InitBarrierParam',unscaledInitialBarrier/energyDivisor);
scaledObjective = nan(1,nSteps);
stationarityInfinity = nan(1,nSteps);
controlHistory = cell(1,nSteps);
targetHistory = cell(1,nSteps);
nAttempted = 0;
assert(regularization == 0);

timePerStep = zeros(1,nSteps);
for generation = 1:nSteps
    previousAngles = rotangle_iter(:, generation);
    [iconR, targetangle, predictionCreases, dtheta] = controlStep( ...
        generation, nSteps, controlMode, mvAssignment, totalControlAngle, ...
        initialControl, finalControl, iR, rotangle_initial, previousAngles);
    controlHistory{generation} = iconR;
    targetHistory{generation} = targetangle;

    % Predict a compatible displacement and remove its stiff null-space component.
    stepTimer = tic;
    K = tangentStiff(x, y, z, C, predictorInvL0, k0, Tf);
    J = TransformationD2R(nei, nv, iRotation, x, y, z);
    Jfree = J(predictionCreases, freeDofs);
    Kfree = K(freeDofs, freeDofs);
    predicted = pinv(Jfree, tolerance) * dtheta;
    nullSpace = null(Jfree, tolerance);
    if isempty(nullSpace)
        du0 = predicted;
    else
        regularizedK = Kfree + regularization*freeIdentity;
        reduced = nullSpace'*regularizedK*nullSpace;
        predictorNullity(generation) = size(reduced,1)-rank(reduced,tolerance);
        rhs = nullSpace'*regularizedK*predicted;
        if predictorNullity(generation) > 0
            % With zero initial prestress, the flat predictor can retain mechanisms.
            % Use the minimum-norm correction for that singular system.
            du0 = predicted-nullSpace*(pinv(reduced,tolerance)*rhs);
        else
            du0 = predicted - nullSpace*inv(reduced) ...
                *nullSpace'*regularizedK*predicted; %#ok<MINV>
        end
    end

    % Scale variables and objective together and evaluate angular constraints in scaled coordinates.
    currentHat = [x y z]/referenceLength;
    objective = @(scaled)shiftedEnergy(scaled,currentHat,vertices/referenceLength, ...
        C,freeDofs,barInitial,lengthInitial,hatEA,stressInitial,forceInitial);
    constraints = @(scaled)GeoCon_FF(scaled,currentHat(:,1),currentHat(:,2), ...
        currentHat(:,3),iconR,nei,iRotation,fixedIncrement,Tf,nv,previousAngles, ...
        [],[],targetangle,nfix);
    hessian = @(scaled,multipliers)squareLagrangianHessian(scaled,multipliers, ...
        currentHat,C,hatInvL0,hatEA,freeDofs,iRotation(iconR,:));
    stepOptions = options;
    stepOptions.HessianFcn = hessian;
    duHat0 = du0/referenceLength;
    if generation == 1
        % Verify the complete Lagrangian Hessian at a deterministic direction.
        checkTimer = tic;
        verifyLagrangianHessian(objective,constraints,hessian,duHat0,numel(iconR));
        checkTime = toc(checkTimer);
    else
        checkTime = 0;
    end
    [duHat,fval,exitflag,solverOutput,multipliers] = fmincon( ...
        objective,duHat0,[],[],[],[],[],[],constraints,stepOptions);
    du = referenceLength*duHat;
    timePerStep(generation) = toc(stepTimer)-checkTime;
    scaledObjective(generation) = fval;
    [~,objectiveGradient] = objective(duHat);
    [~,~,~,constraintGradient] = constraints(duHat);
    stationarityInfinity(generation) = norm(objectiveGradient+ ...
        constraintGradient*multipliers.eqnonlin,inf);
    nAttempted = generation;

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
    iterations(generation) = solverOutput.iterations;
    firstOrderOptimality(generation) = solverOutput.firstorderopt;
    constraintViolation(generation) = solverOutput.constrviolation;
    relativeStepSize(generation) = solverOutput.stepsize;
    solverMessages(generation) = string(solverOutput.message);
    fprintf('Square twist generation %d/%d: energy %.6g, exit flag %d.\n', ...
        generation, nSteps, currentEnergy, exitflag);
end

% Return only geometry and per-generation values needed for inspection and plotting.
result.timePerStep = timePerStep;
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
result.C = C;
result.connectivityPairs = connectivityPairs;
result.k0 = k0;
result.L0_1 = L0_1;
result.options = options;
result.iterations = iterations;
result.firstOrderOptimality = firstOrderOptimality;
result.constraintViolation = constraintViolation;
result.stepSize = relativeStepSize;
result.solverMessages = solverMessages;
result.predictorNullity = predictorNullity;
result.scaledObjective = scaledObjective;
result.stationarityInfinity = stationarityInfinity;
result.nAttempted = nAttempted;
result.referenceLength = referenceLength;
result.referenceRigidity = referenceRigidity;
result.energyDivisor = energyDivisor;
result.useHessian = true;
result.useScaledBarrier = true;
result.unscaledInitialBarrier = unscaledInitialBarrier;
result.predictorPrestressLevel = predictorPrestressLevel;
result.correctorPrestressLevel = prestressLevel;
result.controlHistory = controlHistory;
result.targetHistory = targetHistory;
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



function [f,g] = shiftedEnergy(du,xyz,xyzInitial,C,freeDofs, ...
    barInitial,lengthInitial,EA,initialStress,initialForce)
% Evaluate (U-U_init)/(EA_ref L_ref) and its exact scaled gradient.
xyz(freeDofs) = xyz(freeDofs)+du(:);
deltaX = xyz-xyzInitial;
deltaBar = C*deltaX;
bar = barInitial+deltaBar;
lengths = sqrt(sum(bar.^2,2));
deltaLengths = sum(deltaBar.*(2*barInitial+deltaBar),2)./(lengths+lengthInitial);
materialWeight = EA./lengthInitial;
deltaForce = initialStress*deltaX;
f = sum(deltaX.*(initialForce+0.5*deltaForce),'all') + ...
    0.5*sum(materialWeight.*deltaLengths.^2);
if nargout>1
    force = initialForce+deltaForce+C'*((materialWeight.*deltaLengths./lengths).*bar);
    g = force(freeDofs);
end
end

function H = squareLagrangianHessian(du,multipliers,xyz,C,invL0,EA,freeDofs,control)
% Assemble objective and angular-constraint curvature in scaled coordinates.
xyz(freeDofs) = xyz(freeDofs)+du(:);
nv = size(xyz,1);
H = tangentStiff(xyz(:,1),xyz(:,2),xyz(:,3),C,invL0,EA,[]);
for iCrease = 1:size(control,1)
    if multipliers.eqnonlin(iCrease) == 0
        continue
    end
    nodes = control(iCrease,:);
    hingeDofs = reshape(nodes(:)+(0:2)*nv,[],1);
    H(hingeDofs,hingeDofs) = H(hingeDofs,hingeDofs) + ...
        multipliers.eqnonlin(iCrease)*creaseAngleHessian(xyz,nodes);
end
H = (H(freeDofs,freeDofs)+H(freeDofs,freeDofs)')/2;
end

function verifyLagrangianHessian(objective,constraints,hessian,point,nControls)
% Check one Hessian-vector product against the derivative of the Lagrangian gradient.
direction = cos((1:numel(point))');
direction = direction/norm(direction);
epsStep = 1e-6;
testDual.eqnonlin = 0.3*cos((1:nControls)');
plus = point+epsStep*direction;
minus = point-epsStep*direction;
[~,gPlus] = objective(plus);
[~,gMinus] = objective(minus);
[~,~,~,JPlus] = constraints(plus);
[~,~,~,JMinus] = constraints(minus);
approximate = (gPlus-gMinus+(JPlus-JMinus)*testDual.eqnonlin)/(2*epsStep);
exact = hessian(point,testDual)*direction;
relativeError = norm(exact-approximate)/max(1,norm(exact));
assert(relativeError < 1e-6);
fprintf('Lagrangian Hessian directional relative error %.3g.\n',relativeError);
end
