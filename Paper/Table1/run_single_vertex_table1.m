function run_single_vertex_table1(projectRoot,outputDir)
% Recompute the two full degree-4 vertex paths with scaled energy and barrier.

%% Configuration and the published five-node crease pattern.
radius = 1;
sectorAngles = [90 45 90 135]*pi/180;
axialStiffness = 1e7;
NstepPerDirection = 50;
tolmech = 1e-5;
lamda = 0;
types = [1 2];
mvAssignments = {[1;-1;1;1],[1;1;-1;1]};
theta = [0;cumsum(sectorAngles(1:end-1)')];
vertices = [radius*cos(theta),radius*sin(theta),zeros(4,1);0 0 0];
xyzInitial = vertices;
nv = size(vertices,1);
nei = 4;
neo = 4;
sides = [(1:4)',[2;3;4;1]];
creases = [(1:4)',5*ones(4,1)];
edges = [sides;creases];
faces_v = [(1:4)',[2;3;4;1],5*ones(4,1)];
faces_e = [(1:4)',(5:8)',[6;7;8;5]];
C = zeros(size(edges,1),nv);
for member = 1:size(edges,1)
    C(member,edges(member,1)) = 1;
    C(member,edges(member,2)) = -1;
end
iRotation = zeros(nei,4);
for crease = 1:nei
    adjacent = find(any(faces_e==neo+crease,2));
    opposite1 = setdiff(faces_v(adjacent(1),:),[crease 5]);
    opposite2 = setdiff(faces_v(adjacent(2),:),[crease 5]);
    normal = cross(vertices(5,:)-vertices(crease,:), ...
        vertices(opposite1,:)-vertices(crease,:));
    iRotation(crease,:) = [opposite1 crease 5 opposite2];
    if normal(3)<0
        iRotation(crease,[2 3]) = iRotation(crease,[3 2]);
    end
end
sourceFile = fullfile(projectRoot,'models','single_vertex.mat');
source = load(sourceFile,'vertices','C','iRotation');
assert(isequal(source.vertices,vertices) && isequal(source.C,C) && ...
    isequal(source.iRotation,iRotation),'The crease convention must match the archived model.');
k0 = axialStiffness*ones(size(edges,1),1);
restLengths = vecnorm(C*vertices,2,2);
L0_1 = diag(1./restLengths);
q = zeros(size(k0));
plevel = 0;
en_initial = 0;
referenceLength = max(restLengths);
referenceRigidity = axialStiffness;
energyDivisor = referenceRigidity*referenceLength;
rotangle_initial = RotationAngle(nei,iRotation,vertices(:,1),vertices(:,2),vertices(:,3));
[Tf,nfix] = TransformationFixed(5,[5 1],[5 1 2],nv);
freeDofs = Tf(nfix+1:end,:)*(1:3*nv)';
options = optimoptions('fmincon','Algorithm','interior-point', ...
    'SpecifyObjectiveGradient',true,'SpecifyConstraintGradient',true, ...
    'OptimalityTolerance',1e-6,'StepTolerance',1e-12,'ConstraintTolerance',1e-8, ...
    'InitBarrierParam',0.1/energyDivisor,'MaxFunctionEvaluations',1000000, ...
    'MaxIterations',10000,'Display','none');

%% Follow each MV assignment from flat toward both signed flat-folded ends.
for modelType = types
    Nstep = 2*NstepPerDirection;
    XYZ_iter = cell(1,Nstep);
    rotangle_iter = zeros(nei,Nstep+1);
    energy = zeros(1,Nstep);
    exitflag_iter = zeros(1,Nstep);
    iterations = zeros(1,Nstep);
    firstOrderOptimality = nan(1,Nstep);
    constraintViolation = nan(1,Nstep);
    finalStepSize = nan(1,Nstep);
    scaledObjective = nan(1,Nstep);
    stationarityInfinity = nan(1,Nstep);
    complementarityInfinity = nan(1,Nstep);
    solverMessages = strings(1,Nstep);
    controlHistory = cell(1,Nstep);
    targetHistory = cell(1,Nstep);
    branchIndex = repelem(1:2,NstepPerDirection);
    branchStep = repmat(1:NstepPerDirection,1,2);
    for direction = 1:2
        xyz = vertices;
        angles = rotangle_initial;
        MVassign = (3-2*direction)*mvAssignments{modelType};
        for generation = 1:NstepPerDirection
            iter = (direction-1)*NstepPerDirection+generation;
            iconR = 1;
            iconP = iconR;
            if generation==1
                iconP = 1:nei;
            elseif generation==NstepPerDirection
                iconR = [1;2];
                iconP = iconR;
            end
            targetangle = generation*pi*MVassign(iconR)/NstepPerDirection;
            dtheta = targetangle-angles(iconP);
            if generation==1
                dtheta = pi*MVassign(iconP)/NstepPerDirection;
            end
            K = tangentStiff(xyz(:,1),xyz(:,2),xyz(:,3),C,L0_1,k0,Tf);
            J = TransformationD2R(nei,nv,iRotation,xyz(:,1),xyz(:,2),xyz(:,3));
            Jcf = J(iconP,freeDofs);
            dp = pinv(Jcf,tolmech)*dtheta;
            N = null(Jcf,tolmech);
            Kreg = K(freeDofs,freeDofs)+2*lamda*eye(numel(freeDofs));   % Hessian of the corrector penalty lamda*||u||^2
            du0 = dp-N*(pinv(N'*Kreg*N,tolmech)*(N'*Kreg*dp));
            [du,~,exitflag,solverOutput] = scaledFoldCorrector(du0,xyz,vertices, ...
                C,k0,L0_1,Tf,zeros(nfix,1),iRotation,angles,iconR,targetangle, ...
                [],[],lamda,options,[]);
            displacement = Tf'*[zeros(nfix,1);du];
            xyz = real(xyz+reshape(displacement,nv,3));
            angles = RotationAngle_unwrap(nei,iRotation,xyz(:,1),xyz(:,2),xyz(:,3),angles);
            XYZ_iter{iter} = xyz;
            rotangle_iter(:,iter+1) = angles;
            lengths = vecnorm(C*xyz,2,2);
            energy(iter) = 0.5*sum(k0.*(lengths-restLengths).^2./restLengths);
            exitflag_iter(iter) = exitflag;
            iterations(iter) = solverOutput.iterations;
            firstOrderOptimality(iter) = solverOutput.firstorderopt;
            constraintViolation(iter) = solverOutput.constrviolation;
            finalStepSize(iter) = solverOutput.stepsize;
            scaledObjective(iter) = solverOutput.scaledObjective;
            stationarityInfinity(iter) = solverOutput.stationarityInfinity;
            complementarityInfinity(iter) = solverOutput.complementarityInfinity;
            solverMessages(iter) = string(solverOutput.message);
            controlHistory{iter} = iconR;
            targetHistory{iter} = targetangle;
            fprintf('Single vertex Type %d | direction %d | step %d/%d | flag %d | iterations %d.\n', ...
                modelType,direction,generation,NstepPerDirection,exitflag,iterations(iter));
        end
    end
    completedSteps = Nstep;
    resultPath = fullfile(outputDir,sprintf('single_vertex_type%d.mat',modelType));
    save(resultPath,'modelType','vertices','xyzInitial','nv','nei','neo','sides','creases', ...
        'faces_v','iRotation','C','k0','L0_1','q','plevel','en_initial','referenceLength', ...
        'referenceRigidity','energyDivisor','Nstep','NstepPerDirection','rotangle_initial', ...
        'lamda','tolmech','XYZ_iter','rotangle_iter','energy','exitflag_iter','iterations', ...
        'firstOrderOptimality','constraintViolation','finalStepSize','solverMessages', ...
        'scaledObjective','stationarityInfinity','complementarityInfinity', ...
        'controlHistory','targetHistory','branchIndex','branchStep','options','completedSteps','sourceFile');
end
end
