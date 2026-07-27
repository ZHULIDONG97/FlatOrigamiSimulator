clear
clc
close all

% Fold a closed Kresling cylinder by prescribing the diagonal creases.
scriptDir = fileparts(mfilename('fullpath'));
addpath(fullfile(fileparts(scriptDir), 'Common'));

%% Generate closed Kresling geometry
ClosedKreslingModel

%% Simulation settings
plotIterations = true;
scaleFactor = 1;
viewAngle = [35 25];
axisLimits = [-1.2 1.1; -1.2 1.1; -0.3 6.3];

tolmech = 1e-5;
Nstep = 100;
lamda = 0;

iconDiag = find(edgeType(creases_idx) == "diagonal");
iconVert = find(edgeType(creases_idx) == "vertical");
iconR1 = iconDiag;

targetStart = zeros(numel(iconDiag),1);
targetEnd = pi*ones(numel(iconDiag),1);

Asym = zeros(max(numel(iconVert)-1,0), nei);
for i = 2:numel(iconVert)
    Asym(i-1, iconVert(i)) = 1;
    Asym(i-1, iconVert(1)) = -1;
end
bsym = zeros(size(Asym,1),1);
Aeq = [];
beq = [];

bottomNodes = find(abs(z - min(z)) < 1e-10);
anchorNode = bottomNodes(1);
rotationLockNode = bottomNodes(max(2, round(numel(bottomNodes)/4) + 1));

% Keep the lower base on the xy plane. The additional in-plane constraints
% remove the remaining rigid translation in x/y and rigid rotation about z.
fixX = anchorNode;
fixY = [anchorNode rotationLockNode];
fixZ = bottomNodes(:)';
[Tf, nfix] = TransformationFixed(fixX, fixY, fixZ, nv);
fixedDofs = sort([fixX(:); fixY(:) + nv; fixZ(:) + 2*nv]);
freeDofs = setdiff((1:3*nv)', fixedDofs, 'stable');

CON = edges;
nm = size(CON,1);
C = zeros(nm,nv);
for i = 1:nm
    C(i, CON(i,1)) = 1;
    C(i, CON(i,2)) = -1;
end

k0 = 1e7*ones(nm,1);
q = zeros(nm,1);

u = C*x;
v = C*y;
w = C*z;
l = (u.^2 + v.^2 + w.^2).^0.5;
L = diag(l);
L0_1 = inv(diag(k0))*diag(q) + inv(diag(l));
en_initial = 0.5*trace(diag(k0)*(L-inv(L0_1)).^2*L0_1);

iter0 = 0;
iter = 0;
energy = zeros(1, Nstep);
XYZ_iter = cell(1, Nstep);
exitflag_iter = zeros(1, Nstep);
rotangle_iter = zeros(nei, Nstep+1);
rotangle_iter(:,1) = rotangle_initial;
rotangleCurrent = rotangle_initial;
dk = zeros(nfix,1);
freeIdentity = eye(numel(freeDofs));
options = optimoptions('fmincon', ...
    'Algorithm', 'interior-point', ...
    'StepTolerance', 1e-7, ...
    'ConstraintTolerance', 1e-7, ...
    'MaxFunctionEvaluations', 10000000, ...
    'MaxIterations', 100000, ...
    'Display', 'none', ...
    'SpecifyObjectiveGradient', true, ...
    'SpecifyConstraintGradient', true);

%% Fold simulation: diagonal creases from 0 to pi
for iter = iter0+1:iter0+Nstep
    N0iter = iter - iter0;

    rotangle0 = rotangleCurrent;
    targetangle = targetStart + N0iter*(targetEnd-targetStart)/Nstep;
    iconR = iconR1;
    iconP = iconR1;
    dtheta = targetangle - rotangle0(iconP);

    %% Linear prediction
    K = tangentStiff(x, y, z, C, L0_1, k0, Tf);
    J = TransformationD2R(nei,nv,iRotation,x,y,z);
    Jfree = J(:, freeDofs);
    Jcf = Jfree(iconP,:);
    Kf = K(freeDofs,freeDofs);

    if isempty(Asym)
        constraintMatrix = [Jcf;Aeq];
        constraintVector = [dtheta;beq];
    else
        AsymJf = Asym*Jfree;
        constraintMatrix = [Jcf;AsymJf;Aeq];
        constraintVector = [dtheta;bsym;beq];
    end

    dp = pinv(constraintMatrix,tolmech)*constraintVector;
    N = null(constraintMatrix,tolmech);

    if isempty(N)
        du0 = dp;
    else
        Kreg = Kf + freeIdentity*lamda;
        du0 = dp - N*((N'*Kreg*N)\(N'*Kreg*dp));
    end

    %% Nonlinear correction
    [du, ~, exitflag] = fmincon( ...
        @(du)Strainenergy(du,x,y,z,C,k0,L0_1,dk,nv,Tf,nfix,lamda), ...
        du0, [], [], Aeq, beq, [], [], ...
        @(du)GeoCon_FF(du,x,y,z,iconR,nei,iRotation,dk,Tf,nv, ...
        rotangleCurrent,Asym,bsym,targetangle,nfix), options);

    d = zeros(3*nv,1);
    d(freeDofs) = du;

    x = real(x + d(1:nv));
    y = real(y + d(nv+1:2*nv));
    z = real(z + d(2*nv+1:3*nv));

    u = C*x;
    v = C*y;
    w = C*z;
    l = (u.^2 + v.^2 + w.^2).^0.5;
    L = diag(l);
    en = 0.5*trace(diag(k0)*(L-inv(L0_1)).^2*L0_1);

    XYZ = [x y z];
    rotangle = RotationAngle_unwrap(nei,iRotation,x,y,z,rotangleCurrent);

    energy(iter) = en;
    XYZ_iter{iter} = XYZ;
    rotangle_iter(:,iter+1) = rotangle;
    exitflag_iter(iter) = exitflag;
    rotangleCurrent = rotangle;
    fprintf('Closed Kresling generation %d/%d completed (energy %.6g).\n', ...
        iter, Nstep, en);
end

%% Draw equilibrated configurations and the energy history
if plotIterations
    plotConfigurationHistory(XYZ_iter, sides, creases, faces_v, iRotation, ...
        rotangle_initial, rotangle_iter, scaleFactor, viewAngle, axisLimits);
end

numSteps = numel(energy);
figure;
plot(0:numSteps, [en_initial, energy], 'LineWidth', 1.5);
xlabel('Iteration');
ylabel('Strain energy');
grid on;
fontsize(15, 'points');
