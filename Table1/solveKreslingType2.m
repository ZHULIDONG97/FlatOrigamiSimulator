function [XYZ_iter,rotangle_iter,energy,exitflag_iter,controlHistory,Asym] = ...
    solveKreslingType2(vertices,C,iRotation,creases_idx,MVassign)
%SOLVEKRESLINGTYPE2 Trace the unclosed type-2 path with the Table 1 corrector.
% The demo provides the strip geometry and signed mountain/valley targets.
% No saved configuration or terminal result is used.
threads = maxNumCompThreads;
restoreThreads = onCleanup(@()maxNumCompThreads(threads)); %#ok<NASGU>
maxNumCompThreads(6);
nv = size(vertices,1);
nc = size(iRotation,1);
[Tf,nfix] = TransformationFixed(1,[1 5],[1 5 6],nv);
free = Tf(nfix+1:end,:)*(1:3*nv)';
dk = zeros(nfix,1);
k0 = 1e7*ones(size(C,1),1);
length0 = vecnorm(C*vertices,2,2);
invL0 = diag(1./length0);
tol = 1e-5;
options = optimoptions('fmincon','Algorithm','interior-point','Display','none', ...
    'OptimalityTolerance',1e-6,'StepTolerance',1e-12,'ConstraintTolerance',1e-6, ...
    'SpecifyObjectiveGradient',true,'SpecifyConstraintGradient',true, ...
    'MaxIterations',100000,'MaxFunctionEvaluations',10000000);

% Model edges 2 and 3 are the first creases of the two horizontal rows.
[found,diagonal] = ismember(88:123,creases_idx);
assert(all(found))
[found,rows] = ismember([2:4:46;3:4:47],creases_idx);
assert(all(found,'all'))
Asym = zeros(22,nc);
for j = 1:11
    Asym(2*j-1,rows(1,j:j+1)) = [1 -1];
    Asym(2*j,rows(2,j:j+1)) = [1 -1];
end
bsym = zeros(size(Asym,1),1);
nSteps = 100;
XYZ_iter = cell(1,nSteps);
rotangle_iter = zeros(nc,nSteps);
energy = zeros(1,nSteps);
exitflag_iter = zeros(1,nSteps);
controlHistory = cell(1,nSteps);
xyz = vertices;
angle = RotationAngle(nc,iRotation,xyz(:,1),xyz(:,2),xyz(:,3));
for step = 1:nSteps
    lambda = 1e4*(step<=54);
    control = diagonal(:);
    if step == nSteps
        control = [control;rows(:,1)];
        target = MVassign(control);
    else
        target = step*MVassign(control)/nSteps;
    end
    predicted = control;
    increment = target-angle(control);
    if step == 1
        predicted = (1:nc)';
        increment = MVassign/nSteps;
    end

    % Include the same 22 symmetry equations in the predictor and corrector.
    K = tangentStiff(xyz(:,1),xyz(:,2),xyz(:,3),C,invL0,k0,Tf);
    J = TransformationD2R(nc,nv,iRotation,xyz(:,1),xyz(:,2),xyz(:,3));
    Jfree = J(:,free);
    B = [Jfree(predicted,:);Asym*Jfree];
    dp = pinv(B,tol)*[increment;bsym];
    N = null(B,tol);
    guess = dp;
    if ~isempty(N)
        Kreg = K(free,free)+2*lambda*eye(numel(free));
        H = N'*Kreg*N;
        rhs = N'*Kreg*dp;
        if rank(H,tol)<size(H,1)
            guess = dp-N*(pinv(H,tol)*rhs);
        else
            guess = dp-N*(H\rhs);
        end
    end
    [du,~,flag,info] = scaledFoldCorrector(guess,xyz,vertices,C,k0,invL0,Tf,dk, ...
        iRotation,angle,control,target,Asym,bsym,lambda,options,[]);
    if flag~=1 || info.firstorderopt>options.OptimalityTolerance || ...
            info.constrviolation>options.ConstraintTolerance
        error('Kresling:Convergence','Check convergence at increment %d (exit %d).',step,flag)
    end
    xyz(free) = xyz(free)+du;
    angle = RotationAngle_unwrap(nc,iRotation,xyz(:,1),xyz(:,2),xyz(:,3),angle);
    lengths = vecnorm(C*xyz,2,2);
    energy(step) = sum(k0.*(lengths-length0).^2./length0)/2;
    XYZ_iter{step} = xyz;
    rotangle_iter(:,step) = angle;
    controlHistory{step} = control;
    exitflag_iter(step) = flag;
    fprintf('Generation %d/%d completed (energy %.6g).\n',step,nSteps,energy(step))
end
end
