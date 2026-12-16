function R = RunEvans20Fold(M, controlFirst, controlFinal, Nstep, fix, resultPath, caseName, opt)
%RUNEVANS20FOLD Trace the Mars pattern with the scaled corrector.
% The paper uses SQP, MV signs for three steps and full terminal control.

vertices = M.vertices; xyzInitial = vertices;
C = M.C; k0 = M.k0; L0_1 = M.L0_1; iRotation = M.iRotation; MVassign = M.MVassign;
nv = M.nv; nei = M.nei;
[Tf,nfix] = TransformationFixed(fix.X, fix.Y, fix.Z, nv);
freeDofs = Tf(nfix+1:end,:)*(1:3*nv)';
initialLengths = vecnorm(C*vertices,2,2);
rotangle_initial = RotationAngle(nei,iRotation,vertices(:,1),vertices(:,2),vertices(:,3));
lamda = 0; tolmech = 1e-5;
referenceLength = max(initialLengths);
energyDivisor = k0(1)*referenceLength;
if nargin < 8, opt = struct(); end
if isfield(opt,'initialBarrierParam'), initialBarrierParam = opt.initialBarrierParam; else, initialBarrierParam = 1e-12; end
stopAfter = Nstep; if isfield(opt,'stopAfter'), stopAfter = opt.stopAfter; end
options = optimoptions('fmincon','Algorithm','interior-point', ...
    'SpecifyObjectiveGradient',true,'SpecifyConstraintGradient',true, ...
    'OptimalityTolerance',1e-6,'StepTolerance',1e-12,'ConstraintTolerance',1e-7, ...
    'InitBarrierParam',max([initialBarrierParam 1e-12]),'MaxIterations',100000, ...
    'MaxFunctionEvaluations',10000000,'Display','none');
xyz = vertices;
controlHistory = cell(1,Nstep);
targetHistory = cell(1,Nstep);
scaledObjective = nan(1,Nstep);
XYZ_iter = cell(1,Nstep);
rotangle_iter = zeros(nei,Nstep+1); rotangle_iter(:,1) = rotangle_initial;
[iterations, exitflag_iter] = deal(zeros(1,Nstep));
[firstOrderOptimality, constraintViolation, energy, nMech, predictorTime, solveTime] = deal(nan(1,Nstep));
messages = cell(1,Nstep);
en_initial = 0.5*sum(k0.*diag(L0_1).*(initialLengths-1./diag(L0_1)).^2);
for step = 1:stopAfter
    previousAngles = rotangle_iter(:,step);
    tic
    if step < Nstep
        control = controlFirst;
        target = step*MVassign(control)/Nstep;
        predictionCreases = control;
        increment = target-previousAngles(control);
        mvSigns = [];
        if isfield(opt,'signSteps') && step <= opt.signSteps
            mvSigns = sign(MVassign);
        end
        if step == 1
            predictionCreases = (1:nei)';
            increment = MVassign/Nstep;
            mvSigns = sign(MVassign);
        end
    else
        control = controlFinal;
        target = MVassign(control);
        predictionCreases = control;
        increment = target-previousAngles(control);
        mvSigns = [];
    end
    K = tangentStiff(xyz(:,1),xyz(:,2),xyz(:,3),C,L0_1,k0,Tf);
    J = TransformationD2R(nei,nv,iRotation,xyz(:,1),xyz(:,2),xyz(:,3));
    J = J(predictionCreases,freeDofs);
    dp = pinv(J,tolmech)*increment;
    N = null(J,tolmech);
    Kfree = K(freeDofs,freeDofs);
    reduced = N'*Kfree*N; rhs = N'*Kfree*dp;
    if isempty(N)
        du0 = dp;
    elseif rank(reduced,tolmech) < size(reduced,1)
        du0 = dp-N*(pinv(reduced,tolmech)*rhs);
    else
        du0 = dp-N*(reduced\rhs);
    end
    % residual mechanisms of the controlled system (reduced tangent stiffness)
    if ~isempty(N)
        nMech(step) = size(reduced,1) - rank(reduced, tolmech*max(1,norm(reduced)));
    else
        nMech(step) = 0;
    end
    predictorTime(step) = toc; tic
    stepOptions = options;
    if isfield(opt,'algorithmByStep') && ~isempty(opt.algorithmByStep{min(step,end)})
        stepOptions = optimoptions(options,'Algorithm',opt.algorithmByStep{min(step,end)});
    end
    [du,~,flag,solverOutput] = scaledFoldCorrector(du0,xyz,xyzInitial,C,k0, ...
        L0_1,Tf,zeros(nfix,1),iRotation,previousAngles,control,target, ...
        [],[],lamda,stepOptions,mvSigns,initialBarrierParam);
    messages{step} = solverOutput.message;
    solveTime(step) = toc;
    xyz(freeDofs) = xyz(freeDofs)+du;
    currentAngles = RotationAngle_unwrap(nei,iRotation,xyz(:,1),xyz(:,2),xyz(:,3),previousAngles);
    controlHistory{step} = control;
    targetHistory{step} = target;
    scaledObjective(step) = solverOutput.scaledObjective;
    XYZ_iter{step} = xyz;
    rotangle_iter(:,step+1) = currentAngles;
    iterations(step) = solverOutput.iterations;
    exitflag_iter(step) = flag;
    firstOrderOptimality(step) = solverOutput.firstorderopt;
    constraintViolation(step) = solverOutput.constrviolation;
    len = vecnorm(C*xyz,2,2);
    energy(step) = 0.5*sum(k0.*diag(L0_1).*(len-1./diag(L0_1)).^2);
    fprintf('%s step %02d/%02d flag %d iter %d opt %.3g viol %.3g dU/U0 %.3e mech %d\n', ...
        caseName,step,Nstep,flag,iterations(step),firstOrderOptimality(step), ...
        constraintViolation(step),(energy(step)-en_initial)/en_initial,nMech(step));
end
%% Strain, panel planarity and terminal rotation error
strain = zeros(size(C,1),Nstep);
planarity = zeros(numel(M.faces_v),Nstep);
for s = 1:Nstep
    X = XYZ_iter{s}; if isempty(X), X = xyz; end
    strain(:,s) = (vecnorm(C*X,2,2)-initialLengths)./initialLengths;
    for f = 1:numel(M.faces_v)
        nd = M.faces_v{f}(:);
        if numel(nd) < 4, continue; end
        P = X(nd,:); Pc = P-mean(P,1);
        [~,~,Vs] = svd(Pc,0); nrm = Vs(:,3);
        planarity(f,s) = sum((Pc*nrm).^2)/sum(vecnorm(P-circshift(P,-1),2,2).^2);
    end
end
etaFlat = max(abs(abs(rotangle_iter(:,end))-pi));
etaU = max(energy-en_initial)/energyDivisor;
R = struct('caseName',caseName,'XYZ_iter',{XYZ_iter},'rotangle_iter',rotangle_iter, ...
    'energy',energy,'en_initial',en_initial,'iterations',iterations,'exitflag',exitflag_iter, ...
    'firstOrderOptimality',firstOrderOptimality,'constraintViolation',constraintViolation, ...
    'strain',strain,'planarity',planarity,'epsMaxPct',100*max(abs(strain(:))), ...
    'PiMaxPct',100*max(planarity(:)),'etaFlatDeg',rad2deg(etaFlat),'etaU',etaU, ...
    'nMech',nMech,'predictorTime',predictorTime,'solveTime',solveTime, ...
    'controlFirst',controlFirst,'controlFinal',controlFinal,'Nstep',Nstep,'fix',fix, ...
    'energyDivisor',energyDivisor,'messages',{messages});
save(resultPath,'-struct','R');
save(resultPath,'M','stepOptions','controlHistory','targetHistory','scaledObjective','-append');
end
