function [du,fval,exitflag,solverOutput,multipliers] = scaledFoldCorrectorTol( ...
    du0,xyz,xyzInitial,C,k0,invL0,Tf,dk,iRotation,angleHistory,control,target, ...
    Asym,bsym,lambda,options,mvSigns,initialBarrierParam)
%SCALEDFOLDCORRECTORTOL Minimize normalized energy using the selected fmincon algorithm.

nv = size(xyz,1);
nfix = numel(dk);
freeDofs = Tf(nfix+1:end,:)*(1:3*nv)';
referenceLength = max(vecnorm(C*xyzInitial,2,2));
referenceRigidity = k0(1);
assert(referenceLength>0 && referenceRigidity>0 && all(k0>0));
energyDivisor = referenceRigidity*referenceLength;
current = xyz/referenceLength;
initial = xyzInitial/referenceLength;
bar0 = sparse(C)*initial;
length0 = vecnorm(bar0,2,2);
hatEA = (referenceLength*k0(:))/energyDivisor;
hatInvL0 = referenceLength*invL0;
q0 = hatEA.*(diag(hatInvL0)-1./length0);
stress = C'*spdiags(q0,0,numel(q0),numel(q0))*C;
force0 = C'*(q0.*bar0);
fixed = Tf'*[dk(:);zeros(numel(freeDofs),1)]/referenceLength;
lambdaHat = lambda*referenceLength^2/energyDivisor;
objective = @(u)scaledFoldEnergy(u,current,initial,freeDofs,fixed, ...
    sparse(C),bar0,length0,hatEA,stress,force0,lambdaHat);
constraints = @(u)GeoCon_FF(u,current(:,1),current(:,2),current(:,3),control, ...
    size(iRotation,1),iRotation,dk/referenceLength,Tf,nv,angleHistory, ...
    Asym,bsym,target,nfix,mvSigns);
hessian = @(u,dual)scaledFoldHessian(u,dual,current,freeDofs,fixed, ...
    sparse(C),hatInvL0,hatEA,iRotation,control,Asym,mvSigns,lambdaHat);

options = optimoptions(options,'SpecifyObjectiveGradient',true, ...
    'SpecifyConstraintGradient',true);   % tolerances taken from the caller (convergence study)
if strcmp(options.Algorithm,'interior-point')
    % Match the barrier to the objective scale unless the caller supplies a normalized value.
    if nargin<18 || isempty(initialBarrierParam)
        initialBarrierParam = 0.1/energyDivisor;
    end
    options = optimoptions(options,'InitBarrierParam',initialBarrierParam,'HessianFcn',hessian);
elseif strcmp(options.Algorithm,'sqp')
    options = optimoptions(options,'HessianFcn',[]);
    initialBarrierParam = NaN;
else
    error('scaledFoldCorrector:UnsupportedAlgorithm', ...
        'Use interior-point or sqp with the scaled corrector.');
end
[u,fhat,exitflag,solverOutput,multipliers] = fmincon(objective,du0/referenceLength, ...
    [],[],[],[],[],[],constraints,options);
du = referenceLength*u;
fval = energyDivisor*fhat;
solverOutput.scaledObjective = fhat;
solverOutput.referenceLength = referenceLength;
solverOutput.referenceRigidity = referenceRigidity;
solverOutput.energyDivisor = energyDivisor;
solverOutput.initialBarrierParam = initialBarrierParam;
solverOutput.optimalityTolerance = options.OptimalityTolerance;
solverOutput.stepTolerance = options.StepTolerance;
solverOutput.constraintTolerance = options.ConstraintTolerance;

% Record the directly evaluated Lagrangian residual for later comparisons.
[~,gradient] = objective(u);
[c,~,cgrad,ceqgrad] = constraints(u);
balance = gradient+ceqgrad*multipliers.eqnonlin;
solverOutput.complementarityInfinity = 0;
if ~isempty(c)
    balance = balance+cgrad*multipliers.ineqnonlin;
    solverOutput.complementarityInfinity = norm(c.*multipliers.ineqnonlin,inf);
end
solverOutput.stationarityInfinity = norm(balance,inf);
end
