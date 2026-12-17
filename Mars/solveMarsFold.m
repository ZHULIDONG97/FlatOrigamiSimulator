function [XYZ_iter, rotangle_iter, energy, exitflag_iter, en_initial] = ...
    solveMarsFold(M, Nstep, controlCrease, signSteps, fixX, fixY, fixZ, terminalMode)
%SOLVEMARSFOLD Trace a Mars folding path under signed crease-angle control.
% Existing seven-argument calls prescribe all crease rotations at the endpoint.
if nargin < 8, terminalMode = "expanded"; end
nv = M.nv;
nei = M.nei;
assert(isscalar(controlCrease) && ismember(controlCrease,1:nei));
assert(Nstep>=2 && ismember(signSteps,1:Nstep-1));
terminalCreases = marsTerminalControls(M,controlCrease,terminalMode);
[Tf,nfix] = TransformationFixed(fixX,fixY,fixZ,nv);
freeDofs = Tf(nfix+1:end,:)*(1:3*nv)';
dk = zeros(nfix,1);
tolmech = 1e-5;
options = optimoptions('fmincon','Algorithm','sqp','Display','none', ...
    'SpecifyObjectiveGradient',true,'SpecifyConstraintGradient',true, ...
    'OptimalityTolerance',1e-6,'StepTolerance',1e-12,'ConstraintTolerance',1e-7, ...
    'MaxIterations',100000,'MaxFunctionEvaluations',10000000);

% Use one thread for the nearly singular linear systems and restore it on exit.
oldThreads = maxNumCompThreads(1);
threadCleanup = onCleanup(@() maxNumCompThreads(oldThreads));
xyz = M.vertices;
C = M.C;
iRotation = M.iRotation;
MVassign = M.MVassign;
invL0 = diag(M.L0_1);
lengths = vecnorm(C*xyz,2,2);
en_initial = 0.5*sum(M.k0.*invL0.*(lengths-1./invL0).^2);

% Scale coordinates by the longest member and energy by EA times that length.
Lref = max(lengths);
initial = xyz/Lref;
Cs = sparse(C);
bar0 = Cs*initial;
length0 = vecnorm(bar0,2,2);
energyScale = M.k0(1)*Lref;
EA = (Lref*M.k0)/energyScale;
q0 = EA.*(Lref*invL0-1./length0);
stress = C'*spdiags(q0,0,numel(q0),numel(q0))*C;
force0 = C'*(q0.*bar0);

XYZ_iter = cell(1,Nstep);
rotangle_iter = zeros(nei,Nstep+1);
rotangle_iter(:,1) = RotationAngle(nei,iRotation,xyz(:,1),xyz(:,2),xyz(:,3));
energy = zeros(1,Nstep);
exitflag_iter = zeros(1,Nstep);
for step = 1:Nstep
    % Select the branch with all MV signs, then drive one crease until closure.
    previous = rotangle_iter(:,step);
    if step==Nstep
        control = terminalCreases;
        target = MVassign(control);
    else
        control = controlCrease;
        target = step*MVassign(control)/Nstep;
    end
    mvSigns = [];
    if step<=signSteps, mvSigns = sign(MVassign); end
    predictionCreases = control;
    increment = target-previous(control);
    if step==1
        predictionCreases = (1:nei)';
        increment = MVassign/Nstep;
    end

    % Minimize quadratic energy in the null space of the linearized controls.
    K = tangentStiff(xyz(:,1),xyz(:,2),xyz(:,3),C,M.L0_1,M.k0,Tf);
    J = TransformationD2R(nei,nv,iRotation,xyz(:,1),xyz(:,2),xyz(:,3));
    J = J(predictionCreases,freeDofs);
    dp = pinv(J,tolmech)*increment;
    N = null(J,tolmech);
    du0 = dp;
    if ~isempty(N)
        Kfree = K(freeDofs,freeDofs);
        reduced = N'*Kfree*N;
        rhs = N'*Kfree*dp;
        if rank(reduced,tolmech)<size(reduced,1)
            du0 = dp-N*(pinv(reduced,tolmech)*rhs);
        else
            du0 = dp-N*(reduced\rhs);
        end
    end

    % Correct the predicted state using nonlinear crease rotations.
    current = xyz/Lref;
    objective = @(u)marsEnergy(u,current-initial,freeDofs,Cs,bar0,length0,EA,stress,force0);
    constraints = @(u)GeoCon_FF(u,current(:,1),current(:,2),current(:,3), ...
        control,nei,iRotation,dk,Tf,nv,previous,[],[],target,nfix,mvSigns);
    [u,~,flag] = fmincon(objective,du0/Lref,[],[],[],[],[],[],constraints,options);
    if flag<=0
        error('solveMarsFold:NoConvergence','Step %d failed with exit flag %d.',step,flag);
    end
    xyz(freeDofs) = xyz(freeDofs)+Lref*u;
    XYZ_iter{step} = xyz;
    rotangle_iter(:,step+1) = RotationAngle_unwrap(nei,iRotation, ...
        xyz(:,1),xyz(:,2),xyz(:,3),previous);
    lengths = vecnorm(C*xyz,2,2);
    energy(step) = 0.5*sum(M.k0.*invL0.*(lengths-1./invL0).^2);
    exitflag_iter(step) = flag;
    fprintf('Mars step %d/%d, energy %.10g, exit flag %d.\n',step,Nstep,energy(step),flag);
end
end
