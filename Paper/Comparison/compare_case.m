function R = compare_case(caseName, method, sched, ffTol)
% Compare correctors with the same Miura geometry and predictor.
root = fileparts(fileparts(mfilename('fullpath')));
f = fullfile(root,'models',"miura_"+caseName+".mat");
S = load(f); vertices = S.vertices; xyzInitial = vertices; C = S.C; k0 = S.k0(:); L0_1 = S.L0_1;
iRotation = S.iRotation; MVassign = S.MVassign; creases_idx = S.creases_idx;
nv = size(vertices,1); nei = size(iRotation,1);
[Tf,nfix] = TransformationFixed(S.fixX,S.fixY,S.fixZ,nv);
freeDofs = Tf(nfix+1:end,:)*(1:3*nv)'; L0 = vecnorm(C*vertices,2,2);
controlFirst = find(creases_idx==176); [~,controlFinal] = ismember(131:220,creases_idx);
Nstep = 30; if sched=="mmt", Nstep = 50; end; tolmech = 1e-5;
options = optimoptions('fmincon','Algorithm','interior-point','SpecifyObjectiveGradient',true, ...
    'SpecifyConstraintGradient',true,'OptimalityTolerance',1e-6,'StepTolerance',1e-12, ...
    'ConstraintTolerance',1e-7,'InitBarrierParam',1e-12,'MaxIterations',100000, ...
    'MaxFunctionEvaluations',10000000,'Display','none');
xyz = vertices; prev = zeros(nei,1); ftol = 1e-3; if ffTol=="scaled", ftol = 1e-6*k0(1); end
[iters, tsec, ctrlErr, epsS, flipped] = deal(nan(1,Nstep));
for step = 1:Nstep
    if sched=="mmt"
        control = controlFinal(:); target = step*MVassign(control)/Nstep; pc = control;
        inc = target-prev(control); mvSigns = []; if step==1, mvSigns = sign(MVassign); end
    elseif step<Nstep
        control = controlFirst; target = step*MVassign(control)/Nstep;
        pc = control; inc = target-prev(control); mvSigns = [];
        if step==1, pc = (1:nei)'; inc = MVassign/Nstep; mvSigns = sign(MVassign); end
    else
        control = controlFinal; target = MVassign(control); pc = control; inc = target-prev(control); mvSigns = [];
    end
    tt = tic;
    K = tangentStiff(xyz(:,1),xyz(:,2),xyz(:,3),C,L0_1,k0,Tf);
    J = TransformationD2R(nei,nv,iRotation,xyz(:,1),xyz(:,2),xyz(:,3)); J = J(pc,freeDofs);
    dp = pinv(J,tolmech)*inc; N = null(J,tolmech); Kf = K(freeDofs,freeDofs);
    if isempty(N), du0 = dp; else
        red = N'*Kf*N; rhs = N'*Kf*dp;
        if rank(red,tolmech)<size(red,1), du0 = dp-N*(pinv(red,tolmech)*rhs); else, du0 = dp-N*(red\rhs); end
    end
    if method=="opt"
        [du,~,~,out] = scaledFoldCorrector(du0,xyz,xyzInitial,C,k0,L0_1,Tf,zeros(nfix,1),iRotation,prev,control,target,[],[],0,options,mvSigns,1e-12);
        xyz(freeDofs) = xyz(freeDofs)+du; iters(step) = out.iterations;
    else
        xyz(freeDofs) = xyz(freeDofs)+du0;

        [x,y,z,it] = ff_corrector(xyz(:,1),xyz(:,2),xyz(:,3),nv,nfix,k0,C,Tf,L0_1,1,nei,iRotation,control,5000,ftol);
        xyz = [x y z]; iters(step) = it;
    end
    tsec(step) = toc(tt);
    cur = RotationAngle_unwrap(nei,iRotation,xyz(:,1),xyz(:,2),xyz(:,3),prev);
    ctrlErr(step) = rad2deg(max(abs(cur(control)-target)));
    epsS(step) = 100*max(abs(vecnorm(C*xyz,2,2)-L0)./L0);
    flipped(step) = nnz(sign(cur).*sign(MVassign) < 0 & abs(cur) > 1e-3);
    prev = cur;
end
etaFlat = rad2deg(max(abs(abs(prev)-pi)));
R = struct('caseName',caseName,'method',method,'iters',iters,'tsec',tsec,'ctrlErr',ctrlErr, ...
    'epsS',epsS,'flipped',flipped,'etaFlat',etaFlat);
end
