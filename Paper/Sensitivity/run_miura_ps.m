function resultPath = run_miura_ps(projectRoot,outputDir,caseName,ratio,tag)
% Table 1 Miura run (MiuraConvergence/run_miura_conv base settings) with the
% prestress level scaled to alpha_p = ratio*EA (archived models: alpha_p = EA = 1e7).
% Records iterations and spectral data of K_N at every predictor.
sourceFile = fullfile(projectRoot,'models',"miura_"+caseName+".mat");
S = load(sourceFile);
vertices = S.vertices; xyzInitial = vertices; C = S.C; k0 = S.k0(:);
faces_v = S.faces_v; iRotation = S.iRotation; MVassign = S.MVassign; creases_idx = S.creases_idx;
nv = size(vertices,1); nei = size(iRotation,1);
[Tf,nfix] = TransformationFixed(S.fixX,S.fixY,S.fixZ,nv);
initialLengths = vecnorm(C*vertices,2,2);
qArchived = k0.*(diag(S.L0_1)-1./initialLengths);
alphaArchived = 1e7;
q = (ratio*k0(1)/alphaArchived)*qArchived;          % alpha_p = ratio*EA
L0_1 = diag(q./k0 + 1./initialLengths);
assert(all(diag(L0_1)>0));
assert(norm(C'*(q.*(C*vertices)),inf) < 1e-7*max(1,ratio*k0(1)));
freeDofs = Tf(nfix+1:end,:)*(1:3*nv)';
rotangle_initial = RotationAngle(nei,iRotation,vertices(:,1),vertices(:,2),vertices(:,3));
controlFirst = find(creases_idx==176);
[~,controlFinal] = ismember(131:220,creases_idx);
Nstep = 30; lamda = 0; tolmech = 1e-5;
referenceLength = max(initialLengths);
energyDivisor = k0(1)*referenceLength;
initialBarrierParam = 1e-12;
options = optimoptions('fmincon','Algorithm','interior-point', ...
    'SpecifyObjectiveGradient',true,'SpecifyConstraintGradient',true, ...
    'OptimalityTolerance',1e-6,'StepTolerance',1e-12,'ConstraintTolerance',1e-7, ...
    'InitBarrierParam',initialBarrierParam,'MaxIterations',100000, ...
    'MaxFunctionEvaluations',10000000,'Display','none');
xyz = vertices;
XYZ_iter = cell(1,Nstep);
rotangle_iter = zeros(nei,Nstep+1); rotangle_iter(:,1) = rotangle_initial;
[iterations, exitflag_iter] = deal(zeros(1,Nstep));
[firstOrderOptimality, constraintViolation, energy, condKN, lamMinRel, nZero, solveTime] = deal(nan(1,Nstep));
en_initial = 0.5*sum(k0.*diag(L0_1).*(initialLengths-1./diag(L0_1)).^2);
resultPath = fullfile(outputDir,"miura_"+caseName+"_"+tag+".mat");
for step = 1:Nstep
    previousAngles = rotangle_iter(:,step);
    if step<Nstep
        control = controlFirst; target = step*MVassign(control)/Nstep;
        predictionCreases = control; increment = target-previousAngles(control); mvSigns = [];
        if step==1
            predictionCreases = (1:nei)'; increment = MVassign/Nstep; mvSigns = sign(MVassign);
        end
    else
        control = controlFinal; target = MVassign(control);
        predictionCreases = control; increment = target-previousAngles(control); mvSigns = [];
    end
    K = tangentStiff(xyz(:,1),xyz(:,2),xyz(:,3),C,L0_1,k0,Tf);
    J = TransformationD2R(nei,nv,iRotation,xyz(:,1),xyz(:,2),xyz(:,3));
    J = J(predictionCreases,freeDofs);
    dp = pinv(J,tolmech)*increment;
    N = null(J,tolmech);
    Kfree = K(freeDofs,freeDofs);
    reduced = N'*Kfree*N; rhs = N'*Kfree*dp;
    [condKN(step), lamMinRel(step), nZero(step)] = kn_stats(reduced, tolmech);
    if isempty(N)
        du0 = dp;
    elseif rank(reduced,tolmech)<size(reduced,1)
        du0 = dp-N*(pinv(reduced,tolmech)*rhs);
    else
        du0 = dp-N*(reduced\rhs);
    end
    t = tic;
    [du,~,flag,solverOutput] = scaledFoldCorrectorTol(du0,xyz,xyzInitial,C,k0, ...
        L0_1,Tf,zeros(nfix,1),iRotation,previousAngles,control,target, ...
        [],[],lamda,options,mvSigns,initialBarrierParam);
    solveTime(step) = toc(t);
    xyz(freeDofs) = xyz(freeDofs)+du;
    rotangle_iter(:,step+1) = RotationAngle_unwrap(nei,iRotation,xyz(:,1),xyz(:,2),xyz(:,3),previousAngles);
    XYZ_iter{step} = xyz;
    iterations(step) = solverOutput.iterations; exitflag_iter(step) = flag;
    firstOrderOptimality(step) = solverOutput.firstorderopt;
    constraintViolation(step) = solverOutput.constrviolation;
    len = vecnorm(C*xyz,2,2);
    energy(step) = 0.5*sum(k0.*diag(L0_1).*(len-1./diag(L0_1)).^2);
    fprintf('Miura %s %s step %02d flag %d iter %d opt %.3g viol %.3g condKN %.3g nZero %d\n', ...
        caseName,tag,step,flag,iterations(step),firstOrderOptimality(step),constraintViolation(step),condKN(step),nZero(step));
end
completedSteps = Nstep;
save(resultPath,'caseName','ratio','sourceFile','vertices','xyzInitial','C','k0','L0_1','q', ...
    'faces_v','iRotation','creases_idx','MVassign','nv','nei','Nstep','energyDivisor','XYZ_iter', ...
    'rotangle_initial','rotangle_iter','iterations','exitflag_iter','firstOrderOptimality', ...
    'constraintViolation','energy','en_initial','completedSteps','condKN','lamMinRel','nZero','solveTime');
end
