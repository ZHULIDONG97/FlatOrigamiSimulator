function resultPath = run_miura_conv(projectRoot,outputDir,caseOnly,P)
% Copy of Table1/run_table1_miura.m with solver tolerances, Nstep and tolmech as inputs.
% Recompute the two Table 1 Miura cases from their archived initial models.

%% Configuration and initial paper geometry.
modelNames = string(caseOnly);
for caseName = modelNames
    sourceFile = fullfile(projectRoot,'models',"miura_"+caseName+".mat");
    S = load(sourceFile);
    vertices = S.vertices;
    xyzInitial = vertices;
    C = S.C;
    k0 = S.k0(:);
    L0_1 = S.L0_1;
    faces_v = S.faces_v;
    iRotation = S.iRotation;
    MVassign = S.MVassign;
    creases_idx = S.creases_idx;
    nv = size(vertices,1);
    nei = size(iRotation,1);
    [Tf,nfix] = TransformationFixed(S.fixX,S.fixY,S.fixZ,nv);
    assert(nv==121 && nei==180 && S.Nstep==30 && S.lamda==0);
    initialLengths = vecnorm(C*vertices,2,2);
    assert(all(initialLengths>0) && all(k0==1e7));
    q = k0.*(diag(L0_1)-1./initialLengths);
    assert(norm(C'*(q.*(C*vertices)),inf)<1e-7);
    freeDofs = Tf(nfix+1:end,:)*(1:3*nv)';
    rotangle_initial = RotationAngle(nei,iRotation,vertices(:,1),vertices(:,2),vertices(:,3));
    assert(norm(rotangle_initial,inf)<1e-12);
    controlFirst = find(creases_idx==176);
    [found,controlFinal] = ismember(131:220,creases_idx);
    assert(all(found));
    Nstep = P.Nstep;
    lamda = 0;
    tolmech = P.tolmech;
    referenceLength = max(initialLengths);
    referenceRigidity = k0(1);
    energyDivisor = referenceRigidity*referenceLength;
    initialBarrierParam = 1e-12;
    alg = 'interior-point'; if isfield(P,'alg'), alg = P.alg; end
    options = optimoptions('fmincon','Algorithm',alg, ...
        'SpecifyObjectiveGradient',true,'SpecifyConstraintGradient',true, ...
        'OptimalityTolerance',P.optTol,'StepTolerance',P.stepTol,'ConstraintTolerance',P.conTol, ...
        'InitBarrierParam',initialBarrierParam,'MaxIterations',100000, ...
        'MaxFunctionEvaluations',10000000,'Display','none');
    xyz = vertices;
    XYZ_iter = cell(1,Nstep);
    rotangle_iter = zeros(nei,Nstep+1);
    rotangle_iter(:,1) = rotangle_initial;
    controlHistory = cell(1,Nstep);
    targetHistory = cell(1,Nstep);
    iterations = zeros(1,Nstep);
    exitflag_iter = zeros(1,Nstep);
    firstOrderOptimality = nan(1,Nstep);
    constraintViolation = nan(1,Nstep);
    scaledObjective = nan(1,Nstep);
    stationarityInfinity = nan(1,Nstep);
    complementarityInfinity = nan(1,Nstep);
    solverMessages = strings(1,Nstep);
    energy = nan(1,Nstep);
    en_initial = 0.5*sum(k0.*diag(L0_1).*(initialLengths-1./diag(L0_1)).^2);
    resultPath = fullfile(outputDir,"miura_"+caseName+"_"+P.tag+".mat");
    optionsBase = options;
    for step = 1:Nstep
        options = optionsBase;
        if isfield(P,'sqpLast') && step > Nstep-P.sqpLast
            options = optimoptions(optionsBase,'Algorithm','sqp');
        end
        previousAngles = rotangle_iter(:,step);
        if step<Nstep
            control = controlFirst;
            target = step*MVassign(control)/Nstep;
            predictionCreases = control;
            increment = target-previousAngles(control);
            mvSigns = [];
            if step==1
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
        % Keep the prestressed physical tangent in the original linear predictor.
        K = tangentStiff(xyz(:,1),xyz(:,2),xyz(:,3),C,L0_1,k0,Tf);
        J = TransformationD2R(nei,nv,iRotation,xyz(:,1),xyz(:,2),xyz(:,3));
        J = J(predictionCreases,freeDofs);
        dp = pinv(J,tolmech)*increment;
        N = null(J,tolmech);
        Kfree = K(freeDofs,freeDofs);
        reduced = N'*Kfree*N;
        rhs = N'*Kfree*dp;
        if isempty(N)
            du0 = dp;
        elseif rank(reduced,tolmech)<size(reduced,1)
            du0 = dp-N*(pinv(reduced,tolmech)*rhs);
        else
            du0 = dp-N*(reduced\rhs);
        end
        [du,~,flag,solverOutput] = scaledFoldCorrectorTol(du0,xyz,xyzInitial,C,k0, ...
            L0_1,Tf,zeros(nfix,1),iRotation,previousAngles,control,target, ...
            [],[],lamda,options,mvSigns,initialBarrierParam);
        assert(strcmp(options.Algorithm,"sqp") || solverOutput.initialBarrierParam==initialBarrierParam);
        xyz(freeDofs) = xyz(freeDofs)+du;
        currentAngles = RotationAngle_unwrap(nei,iRotation,xyz(:,1),xyz(:,2),xyz(:,3),previousAngles);
        XYZ_iter{step} = xyz;
        rotangle_iter(:,step+1) = currentAngles;
        controlHistory{step} = control;
        targetHistory{step} = target;
        iterations(step) = solverOutput.iterations;
        exitflag_iter(step) = flag;
        firstOrderOptimality(step) = solverOutput.firstorderopt;
        constraintViolation(step) = solverOutput.constrviolation;
        scaledObjective(step) = solverOutput.scaledObjective;
        stationarityInfinity(step) = solverOutput.stationarityInfinity;
        complementarityInfinity(step) = solverOutput.complementarityInfinity;
        solverMessages(step) = string(solverOutput.message);
        length = vecnorm(C*xyz,2,2);
        energy(step) = 0.5*sum(k0.*diag(L0_1).*(length-1./diag(L0_1)).^2);
        completedSteps = step;
        save(resultPath,'caseName','sourceFile','vertices','xyzInitial','C','k0','L0_1', ...
            'faces_v','iRotation','creases_idx','MVassign','nv','nei','Nstep','lamda', ...
            'referenceLength','referenceRigidity','energyDivisor','initialBarrierParam','options','XYZ_iter', ...
            'rotangle_initial','rotangle_iter','controlHistory','targetHistory', ...
            'iterations','exitflag_iter','firstOrderOptimality','constraintViolation', ...
            'scaledObjective','stationarityInfinity','complementarityInfinity', ...
            'solverMessages','energy','en_initial','completedSteps');
        fprintf('Miura %s step %02d/%02d flag %d iter %d optimality %.4g violation %.4g\n', ...
            caseName,step,Nstep,flag,iterations(step),firstOrderOptimality(step),constraintViolation(step));
    end
end
end
