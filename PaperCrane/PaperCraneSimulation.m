% Paper crane folding simulation
clear
clc
close all
tic

scriptDir = fileparts(mfilename('fullpath'));
addpath(fullfile(fileparts(scriptDir), 'Common'));

%% model generation
PaperCraneModel

%% simulation settings
plotIterations = true;
scaleFactor = 1;
viewAngle = [60 60];
axisLimits = [-11 11; -11 11; -11 11];

tolmech = 1e-5;
lamda = 0;
Nstep = 20;
Asym = [];
bsym = zeros(size(Asym,1),1);

fixX = 19;
fixY = [17 19];
fixZ = [17 18 19];

[Tf, nfix] = TransformationFixed(fixX, fixY, fixZ, nv);
fixedDofs = sort([fixX(:); fixY(:) + nv; fixZ(:) + 2*nv]);
freeDofs = setdiff((1:3*nv)', fixedDofs, 'stable');

iter = 0;
totalSteps = 3*Nstep;
energy = zeros(1, totalSteps);
XYZ_iter = cell(1, totalSteps);
rotangle_iter = rotangle_initial;
rotangle_iter_unwrapped = rotangle_iter;
exitflag_iter = zeros(1, totalSteps);
stage_iter = zeros(1, totalSteps);
freeIdentity = eye(numel(freeDofs));
options = optimoptions('fmincon', 'Algorithm', 'interior-point', ...
    'StepTolerance', 1e-6, ...
    'ConstraintTolerance', 1e-6, ...
    'MaxFunctionEvaluations', 1000000, ...
    'MaxIterations', 10000, ...
    'Display', 'none', ...
    'SpecifyObjectiveGradient', true, ...
    'SpecifyConstraintGradient', true);

%% Fold simulation step 1
MVassign = [-pi 0 -pi pi -pi 0 -pi 0 -pi 0 0 -pi 0 0 0 -pi 0 -pi pi -pi 0 -pi 0 pi -pi 0 pi 0 -pi pi 0 pi -pi 0 pi 0 -pi pi 0]';
iconC1 = [7 16 29 33 25 37 1 22]';
iconC2 = [7 16 29 33 25 37 1 22 35 27 34 36 26 28 2 6 17 21]';
[x,y,z,iter,energy,XYZ_iter,rotangle_iter,rotangle_iter_unwrapped,exitflag_iter,stage_iter] = ...
    runSquaretwistStage(x,y,z,C,k0,L0_1,Tf,nfix,nv,nei,iRotation,iR,creases_idx, ...
    iconC1,iconC2,MVassign,Nstep,rotangle_iter,rotangle_iter_unwrapped,iter, ...
    energy,XYZ_iter,exitflag_iter,stage_iter,1,lamda,tolmech,Asym,bsym, ...
    freeDofs,freeIdentity,options);
rotangle_iter_unwrapped = unwrap(rotangle_iter,[],2);

%% Fold simulation step 2
MVassign = pi*[-1 0 -1 0 -1 0 -1 1 -1 -1 1 -1 -1 1 -1 -1 0 -1 0 -1 0 -1 -1 1 -1 0 0 0 -1 1 1 1 -1 0 0 0 -1 1 1]';
iconC1 = [27 11 35 39 2 6 17 21]';
iconC2 = [27 8 10 13 14 35 2 6 17 21 30 32 24 38 29 33 37 25]';
[x,y,z,iter,energy,XYZ_iter,rotangle_iter,rotangle_iter_unwrapped,exitflag_iter,stage_iter] = ...
    runSquaretwistStage(x,y,z,C,k0,L0_1,Tf,nfix,nv,nei,iRotation,iR,creases_idx, ...
    iconC1,iconC2,MVassign,Nstep,rotangle_iter,rotangle_iter_unwrapped,iter, ...
    energy,XYZ_iter,exitflag_iter,stage_iter,2,lamda,tolmech,Asym,bsym, ...
    freeDofs,freeIdentity,options);
rotangle_iter_unwrapped = unwrap(rotangle_iter,[],2);

%% Fold simulation step 3
MVassign = pi*[-1 -0.6 -1 0 -1 -0.6 -1 1 -1 -1 1 -1 -1 1 -1 -1 -0.6 -1 0 -1 -0.6 -1 -1 1 -1 0.6 0 0.6 -1 1 1 1 -1 0.6 0 0.6 -1 1 1]';
iconC1 = [26 36 28 34 2 6 17 21 10 13 8 14 39 24 38 30 32]';
iconC2 = iconC1;
[x,y,z,iter,energy,XYZ_iter,rotangle_iter,rotangle_iter_unwrapped,exitflag_iter,stage_iter] = ...
    runSquaretwistStage(x,y,z,C,k0,L0_1,Tf,nfix,nv,nei,iRotation,iR,creases_idx, ...
    iconC1,iconC2,MVassign,Nstep,rotangle_iter,rotangle_iter_unwrapped,iter, ...
    energy,XYZ_iter,exitflag_iter,stage_iter,3,lamda,tolmech,Asym,bsym, ...
    freeDofs,freeIdentity,options);
rotangle_iter_unwrapped = unwrap(rotangle_iter,[],2);

T = toc;
fprintf('Paper crane simulation completed in %.3f seconds.\n', T);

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

%% local utilities
function [x,y,z,iter,energy,XYZ_iter,rotangle_iter,rotangle_iter_unwrapped,exitflag_iter,stage_iter] = ...
    runSquaretwistStage(x,y,z,C,k0,L0_1,Tf,nfix,nv,nei,iRotation,iR,creases_idx, ...
    iconC1,iconC2,MVassign,Nstep,rotangle_iter,rotangle_iter_unwrapped,iter, ...
    energy,XYZ_iter,exitflag_iter,stage_iter,runStage,lamda,tolmech,Asym,bsym, ...
    freeDofs,freeIdentity,options)

iconR1 = mapCreaseIds(iconC1, creases_idx);
iconR2 = mapCreaseIds(iconC2, creases_idx);
stageStart = rotangle_iter_unwrapped(:,end);
stageTarget = MVassign;
stageDelta = stageTarget - stageStart;
dk = zeros(nfix,1);
inverseRestLengths = max(abs(diag(L0_1)), eps);
restLengths = 1./inverseRestLengths;

for N0iter = 1:Nstep
    rotangle0 = rotangle_iter(:,end);

    if N0iter == 1
        iconR = iconR1;
        targetangle = stageStart(iconR) + stageDelta(iconR)/Nstep;
        iconP = iR;
        dtheta = stageDelta(iconP)/Nstep;
    elseif (N0iter < Nstep) && (N0iter > 1)
        iconR = iconR1;
        targetangle = stageStart(iconR) + N0iter*stageDelta(iconR)/Nstep;
        iconP = iconR1;
        dtheta = targetangle - rotangle0(iconP);
    else
        iconR = iconR2;
        targetangle = stageTarget(iconR);
        iconP = iconR2;
        dtheta = targetangle - rotangle0(iconP);
    end

    iter = iter + 1;

    K = tangentStiff(x, y, z, C, L0_1, k0, Tf);
    J = TransformationD2R(nei,nv,iRotation,x,y,z);
    Jfree = J(:,freeDofs);
    Jcf = Jfree(iconP,:);
    Kf = K(freeDofs,freeDofs);

    if isempty(Asym)
        dp = pinv(Jcf,tolmech)*dtheta;
        N = null(Jcf,tolmech);
    else
        AsymJf = Asym*Jfree;
        dp = pinv([Jcf;AsymJf],tolmech)*[dtheta;bsym];
        N = null([Jcf;AsymJf],tolmech);
    end

    if isempty(N)
        du0 = dp;
    else
        Kreg = Kf + freeIdentity*lamda;
        du0 = dp - N*((N'*Kreg*N)\(N'*Kreg*dp));
    end

    [du, ~, exitflag] = fmincon(@(du)Strainenergy(du,x,y,z,C,k0,L0_1,dk,nv,Tf,nfix,lamda,true), ...
        du0, [], [], [], [], [], [], ...
        @(du)GeoCon_FF(du,x,y,z,iconR,nei,iRotation,dk,Tf,nv, ...
        rotangle_iter,Asym,bsym,targetangle,nfix), options);

    d = zeros(3*nv,1);
    d(freeDofs) = du;

    x = real(x + d(1:nv));
    y = real(y + d(nv+1:2*nv));
    z = real(z + d(2*nv+1:3*nv));

    u = C*x;
    v = C*y;
    w = C*z;
    l = (u.^2 + v.^2 + w.^2).^0.5;
    en = 0.5*sum(k0 .* inverseRestLengths .* (l - restLengths).^2);

    XYZ = [x y z];
    rotangle = RotationAngle_unwrap(nei,iRotation,x,y,z,rotangle_iter);

    energy(iter) = en;
    XYZ_iter{iter} = XYZ;
    rotangle_iter(:,iter) = rotangle;
    exitflag_iter(iter) = exitflag;
    stage_iter(iter) = runStage;
    fprintf('Stage %d generation %d/%d completed (energy %.6g).\n', ...
        runStage, N0iter, Nstep, energy(iter));
end
end

function iconR = mapCreaseIds(iconC, creases_idx)
iconR = zeros(length(iconC),1);
for ii = 1:length(iconC)
    idx = find(creases_idx == iconC(ii),1);
    if isempty(idx)
        error('Crease id %d was not found in creases_idx.', iconC(ii));
    end
    iconR(ii) = idx;
end
end
