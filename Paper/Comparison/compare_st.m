function R = compare_st(type, method)
% Compare the two correctors on the same initial square twist.
root = fileparts(fileparts(mfilename('fullpath')));
m = load(fullfile(root,'models','square_twist.mat'));
X0 = m.vertices; nv = size(X0,1); C = m.C; L0 = vecnorm(C*X0,2,2);
iRot = m.iRotation; nei = size(iRot,1); creases_idx = m.creases_idx(:);
nSteps = 50; EA = 1e7; central = 21:24;
assignments = pi*[ 1 -1 -1  1  1 -1 -1  1  1 -1  1 -1;
                  -1  1  1 -1  1 -1 -1  1 -1  1  1 -1;
                   1 -1  1 -1 -1  1  1 -1  1  1 -1  1];
if type==1, MV = []; init = central; else, MV = assignments(type-1,:)'; init = 24; if type==2, init = central; end, end
[~,initR] = ismember(init,creases_idx); [~,finR] = ismember(central,creases_idx); initR = initR(:); finR = finR(:);
% control schedule (controlStep of solveSquareTwistND)
    function [ctrl, target, pc, dth] = sched(step, prev)
        if type==1
            ctrl = finR; target = step*pi/nSteps*ones(4,1); pc = ctrl; dth = target-prev(pc);
        elseif step==1
            ctrl = initR; target = MV(ctrl)/nSteps; pc = (1:nei)'; dth = MV/nSteps;
        elseif step<nSteps
            ctrl = initR; target = step*MV(ctrl)/nSteps; pc = ctrl; dth = target-prev(pc);
        else
            ctrl = finR; target = MV(ctrl); pc = ctrl; dth = target-prev(pc);
        end
    end
[ctrlErr, epsS, iters] = deal(nan(1,nSteps));
angles = zeros(nei,nSteps+1);
switch method
case "opt"
    if type==1
        r = solveSquareTwistND([],central,central,'uniform',pi,nSteps,EA,EA,0,1e-5,EA);
    else
        r = solveSquareTwistND(MV,init,central,'mountainValley',[],nSteps,EA,EA,0,1e-5,EA);
    end
    tSolve = sum(r.timePerStep);
    for step = 1:nSteps
        X = r.XYZ_iter{step}; cur = r.rotangle_iter(:,step+1); angles(:,step+1) = cur;
        ctrlErr(step) = rad2deg(max(abs(cur(r.controlHistory{step})-r.targetHistory{step}(:))));
        epsS(step) = 100*max(abs(vecnorm(C*X,2,2)-L0)./L0); iters(step) = r.iterations(step);
    end
case "ff"
    [Tf,nfix] = TransformationFixed(16,[16 14],[16 14 15],nv);
    freeDofs = Tf(nfix+1:end,:)*(1:3*nv)'; k0 = m.k0(:); L0_1 = m.L0_1;
    timePerStep = zeros(1,nSteps);
    xyz = X0; prev = zeros(nei,1); tol = 1e-5;
    for step = 1:nSteps
        [ctrl, target, pc, dth] = sched(step, prev);
        stepTimer = tic;
        K = tangentStiff(xyz(:,1),xyz(:,2),xyz(:,3),C,L0_1,k0,Tf);
        J = TransformationD2R(nei,nv,iRot,xyz(:,1),xyz(:,2),xyz(:,3)); J = J(pc,freeDofs);
        dp = pinv(J,tol)*dth; N = null(J,tol); Kf = K(freeDofs,freeDofs);
        if isempty(N), du0 = dp; else
            red = N'*Kf*N; rhs = N'*Kf*dp;
            if rank(red,tol)<size(red,1), du0 = dp-N*(pinv(red,tol)*rhs); else, du0 = dp-N*(red\rhs); end
        end
        xyz(freeDofs) = xyz(freeDofs)+du0;
        [x,y,z,it] = ff_corrector(xyz(:,1),xyz(:,2),xyz(:,3),nv,nfix,k0,C,Tf,L0_1,1,nei,iRot,ctrl,5000,1e-6*EA);
        xyz = [x y z]; iters(step) = it;
        timePerStep(step) = toc(stepTimer);
        cur = RotationAngle_unwrap(nei,iRot,x,y,z,prev); prev = cur; angles(:,step+1) = cur;
        ctrlErr(step) = rad2deg(max(abs(cur(ctrl)-target)));
        epsS(step) = 100*max(abs(vecnorm(C*xyz,2,2)-L0)./L0);
    end
    tSolve = sum(timePerStep);
otherwise
    error('Unknown corrector method.');
end
fin = angles(:,end);
if type==1, etaFlat = NaN; else, etaFlat = rad2deg(max(abs(abs(fin)-pi))); end
if ~isempty(MV), mvWrong = nnz(sign(fin)~=sign(MV)); else, mvWrong = NaN; end
R = struct('type',type,'method',method,'ctrlErr',ctrlErr,'epsS',epsS,'iters',iters, ...
    'etaFlat',etaFlat,'time',tSolve,'angles',angles,'mvWrong',mvWrong);
end
