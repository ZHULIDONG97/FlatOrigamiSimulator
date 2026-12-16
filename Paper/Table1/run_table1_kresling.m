function run_table1_kresling(projectRoot,outputDir,caseName)
% Recompute the three Table 1 Kresling examples using scaled energy correction.

%% Preserve the paper geometry, folding schedule and regularization.
assert(ismember(caseName,["kresling_type1","kresling_type2","kresling_closed"]));
sourceFile = fullfile(projectRoot,'models',caseName+".mat");
if caseName=="kresling_closed"
    deferClosedKreslingDrawing = true;
    ClosedKreslingModel;
    iconDiag = find(edgeType(creases_idx)=="diagonal");
    iconVert = find(edgeType(creases_idx)=="vertical");
    bottomNodes = find(abs(z-min(z))<1e-10);
    anchorNode = bottomNodes(1);
    rotationLockNode = bottomNodes(max(2,round(numel(bottomNodes)/4)+1));
    fixX = anchorNode;
    fixY = [anchorNode rotationLockNode];
    fixZ = bottomNodes(:)';
    CON = edges;
    nm = size(CON,1);
    C = zeros(nm,nv);
    for i = 1:nm
        C(i,CON(i,1)) = 1;
        C(i,CON(i,2)) = -1;
    end
else
    KreslingStripModel;
    fixX = 1;
    fixY = [1 5];
    fixZ = [1 5 6];
end
xyzInitial = vertices;
reference = load(sourceFile,'vertices','C','iRotation','creases_idx','L0_1');
assert(isequal(vertices,reference.vertices) && isequal(C,reference.C) && ...
    isequal(iRotation,reference.iRotation) && isequal(creases_idx,reference.creases_idx), ...
    'The regenerated model must match the paper reference.');
[Tf,nfix] = TransformationFixed(fixX,fixY,fixZ,nv);
freeDofs = Tf(nfix+1:end,:)*(1:3*nv)';
dk = zeros(nfix,1);
k0 = 1e7*ones(nm,1);
q = zeros(nm,1);
lengthInitial = vecnorm(C*vertices,2,2);
L0_1 = diag(1./lengthInitial);
assert(norm(L0_1-reference.L0_1,inf)<1e-12);
rotangle_initial = RotationAngle(nei,iRotation,x,y,z);
rotangleCurrent = rotangle_initial;
Nstep = 100;
lambdaHistory = zeros(1,Nstep);
if caseName=="kresling_type2"
    lambdaHistory(1:54) = 1e4;
end
tolmech = 1e-5;
constraintTolerance = 1e-6;
if caseName=="kresling_closed"
    constraintTolerance = 1e-7;
end
options = optimoptions('fmincon','Algorithm','interior-point', ...
    'OptimalityTolerance',1e-6,'StepTolerance',1e-12, ...
    'ConstraintTolerance',constraintTolerance,'MaxFunctionEvaluations',10000000, ...
    'MaxIterations',100000,'Display','none', ...
    'SpecifyObjectiveGradient',true,'SpecifyConstraintGradient',true);

%% Initialize only the histories required for reproducible numerical comparison.
XYZ_iter = cell(1,Nstep);
rotangle_iter = zeros(nei,Nstep+1);
rotangle_iter(:,1) = rotangle_initial;
energy = zeros(1,Nstep);
en_initial = 0;
exitflag_iter = zeros(1,Nstep);
iterations = zeros(1,Nstep);
firstOrderOptimality = nan(1,Nstep);
constraintViolation = nan(1,Nstep);
finalStepSize = nan(1,Nstep);
scaledObjective = nan(1,Nstep);
stationarityInfinity = nan(1,Nstep);
solverMessages = strings(1,Nstep);
solverAlgorithm = repmat(string(options.Algorithm),1,Nstep);
if caseName~="kresling_type2"
    solverAlgorithm(end) = "sqp";
end
targetHistory = cell(1,Nstep);
controlHistory = cell(1,Nstep);
symmetryHistory = cell(1,Nstep);
completedSteps = 0;
resultPath = fullfile(outputDir,caseName+".mat");

if caseName=="kresling_type1"
    stageTarget1 = zeros(nei,1);
    firstStageCreases = find(ismember(creases_idx,[2:4:46 3:4:47]));
    stageTarget1(firstStageCreases) = MVassign(firstStageCreases);
elseif caseName=="kresling_type2"
    Asym0 = zeros(22,nei);
    for i = 1:11
        Asym0(2*i-1,creases_idx==4*i-2) = 1;
        Asym0(2*i-1,creases_idx==4*i+2) = -1;
        Asym0(2*i,creases_idx==4*i-1) = 1;
        Asym0(2*i,creases_idx==4*i+3) = -1;
    end
else
    Asym0 = zeros(max(numel(iconVert)-1,0),nei);
    for i = 2:numel(iconVert)
        Asym0(i-1,iconVert(i)) = 1;
        Asym0(i-1,iconVert(1)) = -1;
    end
end

%% Trace the exact paper control schedule with the current scaled corrector.
for iter = 1:Nstep
    Asym = [];
    bsym = [];
    if caseName=="kresling_type1"
        if iter==1
            stageStart = rotangleCurrent;
            stageTarget = stageTarget1;
        elseif iter==51
            stageStart = rotangleCurrent;
            stageTarget = MVassign;
        end
        stageStep = mod(iter-1,50)+1;
        if iter<=50
            controls = [2:4:46 3:4:47 52:84 90 121];
        else
            controls = [52:84 88:123];
        end
        [found,iconR] = ismember(controls,creases_idx);
        assert(all(found));
        iconR = iconR(:);
        targetangle = stageStart(iconR)+(stageTarget(iconR)-stageStart(iconR))*stageStep/50;
        if stageStep==50
            targetangle = stageTarget(iconR);
        end
        iconP = iconR;
        if stageStep==1
            iconP = (1:nei)';
            dtheta = (stageTarget-stageStart)/50;
        else
            dtheta = targetangle-rotangleCurrent(iconP);
        end
    elseif caseName=="kresling_type2"
        if iter<Nstep
            [found,iconR] = ismember(88:123,creases_idx);
            assert(all(found));
            iconR = iconR(:);
            Asym = Asym0;
            bsym = zeros(size(Asym,1),1);
            targetangle = iter*MVassign(iconR)/Nstep;
        else
            [found,iconR] = ismember([88:123 2:4:46 3:4:47],creases_idx);
            assert(all(found));
            iconR = iconR(:);
            targetangle = MVassign(iconR);
        end
        iconP = iconR;
        if iter==1
            iconP = (1:nei)';
            dtheta = MVassign/Nstep;
        else
            dtheta = targetangle-rotangleCurrent(iconP);
        end
    else
        iconR = iconDiag;
        iconP = iconR;
        targetangle = iter*pi*ones(numel(iconR),1)/Nstep;
        dtheta = targetangle-rotangleCurrent(iconP);
        Asym = Asym0;
        bsym = zeros(size(Asym,1),1);
    end
    lamda = lambdaHistory(iter);

    % Retain the native linear predictor and use the established pinv convention at singular states.
    xyz = [x y z];
    K = tangentStiff(x,y,z,C,L0_1,k0,Tf);
    J = TransformationD2R(nei,nv,iRotation,x,y,z);
    Jfree = J(:,freeDofs);
    linearConstraint = Jfree(iconP,:);
    linearTarget = dtheta;
    if ~isempty(Asym)
        linearConstraint = [linearConstraint;Asym*Jfree];
        linearTarget = [linearTarget;bsym];
    end
    dp = pinv(linearConstraint,tolmech)*linearTarget;
    N = null(linearConstraint,tolmech);
    du0 = dp;
    if ~isempty(N)
        Kreg = K(freeDofs,freeDofs)+2*lamda*eye(numel(freeDofs));   % Hessian of the corrector penalty lamda*||u||^2
        reduced = N'*Kreg*N;
        rhs = N'*Kreg*dp;
        if rank(reduced,tolmech)<size(reduced,1)
            du0 = dp-N*(pinv(reduced,tolmech)*rhs);
        else
            du0 = dp-N*(reduced\rhs);
        end
    end

    % Use SQP at the singular flat endpoint with the same target and control set.
    stepOptions = options;
    if solverAlgorithm(iter)=="sqp"
        stepOptions.Algorithm = 'sqp';
    end
    [du,~,exitflag,solverOutput] = scaledFoldCorrector(du0,xyz,xyzInitial,C,k0,L0_1, ...
        Tf,dk,iRotation,rotangleCurrent,iconR,targetangle,Asym,bsym,lamda,stepOptions,[]);
    displacement = zeros(3*nv,1);
    displacement(freeDofs) = du;
    xyz = real(xyz+reshape(displacement,nv,3));
    x = xyz(:,1);
    y = xyz(:,2);
    z = xyz(:,3);
    lengths = vecnorm(C*xyz,2,2);
    energy(iter) = sum(k0.*(lengths-lengthInitial).^2./lengthInitial)/2;
    rotangleCurrent = RotationAngle_unwrap(nei,iRotation,x,y,z,rotangleCurrent);
    XYZ_iter{iter} = xyz;
    rotangle_iter(:,iter+1) = rotangleCurrent;
    exitflag_iter(iter) = exitflag;
    iterations(iter) = solverOutput.iterations;
    firstOrderOptimality(iter) = solverOutput.firstorderopt;
    constraintViolation(iter) = solverOutput.constrviolation;
    finalStepSize(iter) = solverOutput.stepsize;
    scaledObjective(iter) = solverOutput.scaledObjective;
    stationarityInfinity(iter) = solverOutput.stationarityInfinity;
    solverMessages(iter) = string(solverOutput.message);
    targetHistory{iter} = targetangle;
    controlHistory{iter} = iconR;
    symmetryHistory{iter} = Asym;
    completedSteps = iter;
    energyDivisor = solverOutput.energyDivisor;
    referenceLength = solverOutput.referenceLength;
    referenceRigidity = solverOutput.referenceRigidity;
    if iter==1
        initialBarrierParam = solverOutput.initialBarrierParam;
    end
    save(resultPath,'caseName','sourceFile','xyzInitial','vertices','C','k0','L0_1','q', ...
        'faces_v','iRotation','creases_idx','Nstep','XYZ_iter','rotangle_initial','rotangle_iter', ...
        'energy','en_initial','exitflag_iter','iterations','firstOrderOptimality', ...
        'constraintViolation','finalStepSize','solverMessages','solverAlgorithm','targetHistory','controlHistory', ...
        'scaledObjective','stationarityInfinity', ...
        'symmetryHistory','lambdaHistory','completedSteps','options','energyDivisor', ...
        'referenceLength','referenceRigidity','initialBarrierParam');
    fprintf('%s step %03d/%03d | exit %d | iterations %d | first-order %.3g | violation %.3g\n', ...
        caseName,iter,Nstep,exitflag,iterations(iter),firstOrderOptimality(iter),constraintViolation(iter));
end
end
