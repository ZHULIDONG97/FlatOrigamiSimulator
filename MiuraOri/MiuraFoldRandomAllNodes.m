% nonlinear folding analysis of Miura-ori using constrained angle control
% Variant of MiuraFold.m with all nodes randomly perturbed in plane before
% the Kawasaki flat-foldability projection.
% Written in the same workflow as Kresling/SymFoldVarlamda.m:
% model generation -> iRotation -> tangent stiffness -> linear prediction
% -> constrained strain-energy minimization.

clear
clc
close all

scriptDir = fileparts(mfilename('fullpath'));
addpath(fullfile(fileparts(scriptDir), 'Common'));

%% experiment configuration
randomPerturbSeed = 20260618;
randomPerturbScale = 0.01;
ifixFlat = [];
fixX = 61;
fixY = [61 72];
fixZ = [61 72 62];
controlCrease = 176;
controlCrease2 = 131:220;

%% Standard pattern generation
a = 1;
b = 1;
alpha = 60*(pi/180);
m = 10;
n = 10;

vertices = zeros((m+1)*(n+1),3);
for i = 0:m
    for j = 0:n
        if mod(j, 2) == 0
            x0 = i*a;
            y0 = j*b*sin(alpha);
        else
            x0 = i*a + b*cos(alpha);
            y0 = j*b*sin(alpha);
        end
        vertexIndex = i*(n+1)+j+1;
        vertices(vertexIndex,:) = [x0, y0, 0];
    end
end


sides = zeros(2*(m+n),2);
creases = zeros(m*(n-1)+(m-1)*n,2);

% left boundary
for i = 1:n
    sides(i,:) = [i i+1];
end
% bottom boundary
for i = 1:m
    sides(n+i,:) = [(i-1)*(n+1)+1 i*(n+1)+1];
end
% right boundary
for i = 1:n
    sides(n+m+i,:) = [(n+1)*m+i (n+1)*m+i+1];
end
% top boundary
for i = 1:m
    sides(2*n+m+i,:) = [i*(n+1) (i+1)*(n+1)];
end

% horizontal internal creases
for i = 1:m
    for j = 1:n-1
        index1 = (i-1)*(n+1)+j+1;
        index2 = (i-1)*(n+1)+j+1+n+1;
        creaseIndex = (i-1)*(n-1)+j;
        creases(creaseIndex,:) = [index1 index2];
    end
end
% vertical internal creases
for i = 1:m-1
    for j = 1:n
        index1 = i*(n+1)+j;
        index2 = i*(n+1)+j+1;
        creaseIndex = m*(n-1)+(i-1)*n+j;
        creases(creaseIndex,:) = [index1 index2];
    end
end

edges = [sides; creases];

faces_v = zeros(m*n,4);
faces_e = zeros(m*n,4);
for i = 1:m
    for j = 1:n
        base = (i-1)*(n+1)+j;
        base2 = base+n+1;
        base3 = base+n+2;
        base4 = base+1;
        faceIndex = (i-1)*n+j;
        faces_v(faceIndex,:) = [base base2 base3 base4];

        [in1,~] = find(edges == base);
        [in2,~] = find(edges == base2);
        [in3,~] = find(edges == base3);
        [in4,~] = find(edges == base4);
        faces_e(faceIndex,:) = [...
            intersect(in1,in2) intersect(in2,in3) ...
            intersect(in3,in4) intersect(in1,in4)];
    end
end
faces_v_cell = num2cell(faces_v,2);

nv = size(vertices,1);
ne = size(edges,1);
neo = size(sides,1);
nei = size(creases,1);
nf = size(faces_v,1);
sides_idx = (1:neo)';
creases_idx = (neo+1:neo+nei)';
iR = 1:nei;

if any(ifixFlat ~= fix(ifixFlat)) || any(ifixFlat < 1) || any(ifixFlat > nv)
    error('ifixFlat must contain integer node indices in the range 1:%d.',nv);
end
if ~isscalar(randomPerturbSeed) || randomPerturbSeed ~= fix(randomPerturbSeed)
    error('randomPerturbSeed must be an integer scalar.');
end
if ~isscalar(randomPerturbScale) || randomPerturbScale < 0
    error('randomPerturbScale must be a nonnegative scalar.');
end
fixedNodes = [fixX(:); fixY(:); fixZ(:)];
if any(fixedNodes ~= fix(fixedNodes)) || any(fixedNodes < 1) || ...
        any(fixedNodes > nv)
    error('fixX, fixY, and fixZ must contain integer node indices in the range 1:%d.',nv);
end
if ~isscalar(controlCrease) || controlCrease ~= fix(controlCrease) || ...
        ~ismember(controlCrease,creases_idx)
    error('controlCrease %g is not an internal crease index.',controlCrease);
end

x0 = vertices(:,1);
y0 = vertices(:,2);
z0 = vertices(:,3);

x = vertices(:,1);
y = vertices(:,2);
z = vertices(:,3);

%% flat-foldable in-plane perturbation of the unfolded pattern
vertices_inner_idx = zeros((m-1)*(n-1),1);
cnt = 1;
for i = 1:m-1
    for j = 1:n-1
        vertices_inner_idx(cnt) = i*(n+1) + j + 1;
        cnt = cnt + 1;
    end
end
nvi = length(vertices_inner_idx);

iVertexAngle = zeros(nvi,5);
iVertexAngle(:,1) = vertices_inner_idx;

inc = cell(nv,1);
for k = 1:ne
    ia = edges(k,1);
    ib = edges(k,2);
    inc{ia}(end+1) = k;
    inc{ib}(end+1) = k;
end

for v = 1:nvi
    vi_idx = vertices_inner_idx(v);
    e = inc{vi_idx};
    ang = zeros(numel(e),1);

    for t = 1:numel(e)
        edge_idx = e(t);
        other_idx = sum(edges(edge_idx,:)) - vi_idx;
        d = vertices(other_idx,:) - vertices(vi_idx,:);
        ang(t) = atan2(d(2),d(1));
    end

    [~, order] = sort(ang);
    e = e(order);
    iVertexAngle(v,2:5) = sum(edges(e,:),2) - vi_idx;
end

fdStep = 1e-6;
tolC = 1e-8;
tolTarget = 1e-8;
tolPinv = 1e-6;
alphaFlat = 0.5;
maxFlatIter = 200;
maxFlatNewton = 100;

ifree = setdiff((1:nv)',ifixFlat);
nfree = length(ifree);
XYfree_base = [x(ifree); y(ifree)];

ceqFun = @(XYfree) KawasakiResidual(XYfree,iVertexAngle,x,y,nvi,ifree);
rng(randomPerturbSeed);
patternSpan = mean([max(x)-min(x), max(y)-min(y)]);
randomXY = randomPerturbScale*patternSpan*(2*rand(nfree,2)-1);
XYfree_target = XYfree_base + [randomXY(:,1); randomXY(:,2)];

XYfree = XYfree_base;
flatResidualHist = zeros(maxFlatIter,1);
flatTargetHist = zeros(maxFlatIter,1);
flatExitflag = 0;

for flatIter = 1:maxFlatIter
    c = ceqFun(XYfree);
    nc = norm(c);
    targetError = XYfree - XYfree_target;
    nt = norm(targetError);
    flatResidualHist(flatIter) = nc;
    flatTargetHist(flatIter) = nt;

    if nc < tolC && nt < tolTarget
        flatExitflag = 1;
        break
    end

    J = FiniteDifferenceJacobian(ceqFun,XYfree, ...
        fdStep*max(1,norm(XYfree)),numel(c));
    dXY0 = -targetError;
    if norm(dXY0) > 1
        dXY0 = dXY0/norm(dXY0);
    end

    Jp = pinv(J,tolPinv);
    dXYproj = dXY0 - Jp*(J*dXY0);
    if norm(dXYproj) < 1e-12
        dXYproj = dXY0;
    end

    XYfree = XYfree + alphaFlat*dXYproj;

    for newtonIter = 1:maxFlatNewton
        cN = ceqFun(XYfree);
        nN = norm(cN);
        if nN < tolC
            break
        end

        JN = FiniteDifferenceJacobian(ceqFun,XYfree, ...
            fdStep*max(1,norm(XYfree)),numel(cN));
        dN = -pinv(JN,tolPinv)*cN;

        lam = 1;
        for ls = 1:10
            XYtry = XYfree + lam*dN;
            if norm(ceqFun(XYtry)) < (1 - 1e-4*lam)*nN
                XYfree = XYtry;
                break
            end
            lam = lam/2;
        end
    end
end

flatResidualHist = flatResidualHist(1:flatIter);
flatTargetHist = flatTargetHist(1:flatIter);
XYfree_opt = XYfree;
flatFval = norm(XYfree_opt - XYfree_target);
flatOutput.iterations = flatIter;
flatOutput.residualNorm = flatResidualHist(end);
flatOutput.targetErrorNorm = flatTargetHist(end);
flatOutput.algorithm = 'tangent prediction and Newton correction';

x(ifree) = XYfree_opt(1:nfree);
y(ifree) = XYfree_opt(nfree+1:end);
vertices(:,1) = x;
vertices(:,2) = y;
flatKawasakiResidual = KawasakiResidual([x(ifree); y(ifree)], ...
    iVertexAngle,x,y,nvi,ifree);
actualDisplacement = [x(ifree); y(ifree)] - XYfree_base;
actualDisplacementXY = [actualDisplacement(1:nfree), ...
    actualDisplacement(nfree+1:end)];
targetDisplacementXY = [randomXY(:,1), randomXY(:,2)];
fprintf('Flat-foldable perturbation residual norm = %.3e\n', ...
    norm(flatKawasakiResidual));
fprintf('Random all-node perturbation seed = %d, scale = %.6g\n', ...
    randomPerturbSeed,randomPerturbScale);
fprintf('Random perturbation target RMS/max displacement = %.6g / %.6g\n', ...
    sqrt(mean(sum(targetDisplacementXY.^2,2))), ...
    max(sqrt(sum(targetDisplacementXY.^2,2))));
fprintf('Flat-foldable projected RMS/max displacement = %.6g / %.6g\n', ...
    sqrt(mean(sum(actualDisplacementXY.^2,2))), ...
    max(sqrt(sum(actualDisplacementXY.^2,2))));
%% Tensegrity modeling
ns = size(faces_v,1)*2;
nm = ne + ns;
qunits = zeros(size(faces_v,1),nm);
struts = zeros(ns,2);
k = 1;

for i = 1:size(faces_v,1)
    vertex_se = faces_v(i,:);
    edge_se = faces_e(i,:);
    xf = vertices(vertex_se,1);
    yf = vertices(vertex_se,2);
    zf = vertices(vertex_se,3);
    Cf = [1 -1 0 0;
          0 1 -1 0;
          0 0 1 -1;
         -1 0 0 1;
          1 0 -1 0;
          0 1 0 -1];
    u = Cf*xf;
    v = Cf*yf;
    w = Cf*zf;
    l = (u.^2 + v.^2 + w.^2).^0.5;
    D = [Cf'*diag(u)/diag(l); Cf'*diag(v)/diag(l); Cf'*diag(w)/diag(l)];
    Sf = null(D);
    qf = sign(Sf(1))*Sf./l;

    for j = 1:4
        qunits(i,edge_se(j)) = qf(j);
    end
    struts(k,:) = [vertex_se(1), vertex_se(3)];
    qunits(i,ne+k) = qf(5);
    k = k+1;
    struts(k,:) = [vertex_se(2), vertex_se(4)];
    qunits(i,ne+k) = qf(6);
    k = k+1;
end

CON = [edges; struts];
C = zeros(nm,nv);
for i = 1:nm
    C(i,CON(i,1)) = 1;
    C(i,CON(i,2)) = -1;
end

%% define indices of four vertices that decide rotation angle
iRotation = zeros(nei,4);
for i = 1:nei
    ia = creases_idx(i);
    idx_j = creases(i,1);
    idx_k = creases(i,2);
    [index_f,~] = find(faces_e == ia);
    index_f1 = index_f(1);
    index_f2 = index_f(2);
    face1_e = faces_e(index_f1,:);
    face2_e = faces_e(index_f2,:);

    edges1 = edges(face1_e,:);
    edges2 = edges(face2_e,:);

    for j = 1:length(edges1)
        [rowj,~] = find(edges1 == idx_j);
        [rowk,~] = find(edges1 == idx_k);
        icc = intersect(rowj,rowk);
        if icc == 1
            icc = length(edges2);
        else
            icc = icc-1;
        end
        idx_i = setdiff(edges1(icc,:),[idx_j idx_k]);
    end
    for j = 1:length(edges2)
        [rowj,~] = find(edges2 == idx_j);
        [rowk,~] = find(edges2 == idx_k);
        icc = intersect(rowj,rowk);
        if icc == 1
            icc = length(edges2);
        else
            icc = icc-1;
        end
        idx_l = setdiff(edges2(icc,:),[idx_j idx_k]);
    end

    rij = [x(idx_i)-x(idx_j), y(idx_i)-y(idx_j), z(idx_i)-z(idx_j)];
    rkj = [x(idx_k)-x(idx_j), y(idx_k)-y(idx_j), z(idx_k)-z(idx_j)];
    Fabn = cross(rkj,rij);
    if Fabn(3) > 0
        iRotation(i,:) = [idx_i idx_j idx_k idx_l];
    else
        iRotation(i,:) = [idx_i idx_k idx_j idx_l];
    end
end

%% mountain-valley target assignment
MVassign_hor = repmat([pi, -pi],1,m*(n-1)/2);
MVassign_ver = zeros(1,(m-1)*n);
for i = 1:m-1
    indices = (i-1)*n+(1:n);
    MVassign_ver(indices) = ones(1,n)*pi*(-1)^i;
end
MVassign = [MVassign_hor MVassign_ver]';

iconHor = 1:m*(n-1);
iconVer = m*(n-1)+1:nei;

%% initial mechanical settings
plevel = 1e7;
q = plevel*sum(qunits,1);
tolmech = 1e-5;
lamda = 0;
Nstep = 30;
plotIterations = true;
scaleFactor = 1;
viewAngle = [144 40];
axisLimits = [-1 12; -1 10; -6 5];

k0 = 1e7*ones(length(q),1);

u = C*x;
v = C*y;
w = C*z;
l = (u.^2 + v.^2 + w.^2).^0.5;
L = diag(l);
L0_1 = inv(diag(k0))*diag(q) + inv(diag(l));
en_initial = 0.5*trace(diag(k0)*(L-inv(L0_1)).^2*L0_1);
rotangle_initial = RotationAngle(nei,iRotation,x,y,z);

%% boundary conditions
[Tf, nfix] = TransformationFixed(fixX, fixY, fixZ, nv);
fixedDofs = sort([fixX(:); fixY(:) + nv; fixZ(:) + 2*nv]);
freeDofs = setdiff((1:3*nv)', fixedDofs, 'stable');

Asym0 = [];
bsym0 = [];
Aeq = [];
beq = [];

%% Initialize generation storage
iter = 0;
iter0=iter;
energy = zeros(1, Nstep);
XYZ_iter = cell(1, Nstep);
rotangle_iter = zeros(nei, Nstep+1);
rotangle_iter(:,1) = rotangle_initial;
exitflag_iter = zeros(1, Nstep);
rotangleCurrent = rotangle_initial;
dk = zeros(nfix,1);
freeIdentity = eye(numel(freeDofs));
options = optimoptions('fmincon', ...
    'Algorithm', 'interior-point', ...
    'StepTolerance', 1e-7, ...
    'HessianApproximation', 'lbfgs', ...
    'ConstraintTolerance', 1e-7, ...
    'MaxFunctionEvaluations', 10000000, ...
    'MaxIterations', 100000, ...
    'Display', 'none', ...
    'SpecifyObjectiveGradient', true, ...
    'SpecifyConstraintGradient', true);

%% Fold simulation
iconC1 = controlCrease;
iconC2 = controlCrease2;

iconR1 = zeros(length(iconC1),1);
for i=1:length(iconC1)
   iconR1(i)=find(creases_idx==(iconC1(i)));
end

iconR2 = zeros(length(iconC2),1);
for i=1:length(iconC2)
   iconR2(i)=find(creases_idx==(iconC2(i)));
end

for iter = 1:Nstep
    rotangle0 = rotangleCurrent;
    N0iter = iter-iter0;

    if N0iter==1
    Asym = Asym0;
    bsym=bsym0;
    iconR = iconR1;
    targetangle = MVassign(iconR)/Nstep;
    iconP = iR;
    dtheta = MVassign(iconP)/Nstep;
    MVsignConstraint = sign(MVassign);
    % dtheta = MVassign(iconP)/10;
    elseif (N0iter<Nstep)&&(N0iter>1)
    Asym = Asym0;
    bsym=bsym0;
    iconR = iconR1;
    targetangle = N0iter* MVassign(iconR)/Nstep;
    iconP = iconR1;
    dtheta = targetangle-rotangle0(iconP);
    MVsignConstraint = [];
    else
    Asym = [];
    bsym = [];
    iconR = iconR2;
    targetangle = MVassign(iconR);
    iconP = iconR2;
    dtheta = targetangle-rotangle0(iconP);
    MVsignConstraint = [];
    end
    %% linear prediction
    K = tangentStiff(x, y, z, C, L0_1, k0, Tf);
    J = TransformationD2R(nei,nv,iRotation,x,y,z);
    Jfree = J(:,freeDofs);
    Jcf = Jfree(iconP,:);
    Kf = K(freeDofs,freeDofs);

    if isempty(Asym)
        constraintMatrix = [Jcf;Aeq];
        constraintVector = [dtheta;beq];
    else
        AsymJf = Asym*Jfree;
        constraintMatrix = [Jcf;AsymJf;Aeq];
        constraintVector = [dtheta;bsym;beq];
    end

    dp = pinv(constraintMatrix,tolmech)*constraintVector;
    N = null(constraintMatrix,tolmech);

    if isempty(N)
        du0 = dp;
    else
        Kreg = Kf + freeIdentity*lamda;
        du0 = dp - N*((N'*Kreg*N)\(N'*Kreg*dp));
    end

    %% constrained energy minimization
    [du, ~, exitflag] = fmincon( ...
        @(du)Strainenergy(du,x,y,z,C,k0,L0_1,dk,nv,Tf,nfix,lamda), ...
        du0, [], [], Aeq, beq, [], [], ...
        @(du)GeoCon_FF(du,x,y,z,iconR,nei,iRotation,dk,Tf,nv, ...
        rotangleCurrent,Asym,bsym,targetangle,nfix, ...
        MVsignConstraint), options);

    d = zeros(3*nv,1);
    d(freeDofs) = du;

    x = real(x + d(1:nv));
    y = real(y + d(nv+1:2*nv));
    z = real(z + d(2*nv+1:3*nv));

    u = C*x;
    v = C*y;
    w = C*z;
    l = (u.^2 + v.^2 + w.^2).^0.5;
    L = diag(l);
    en = 0.5*trace(diag(k0)*(L-inv(L0_1)).^2*L0_1);
    rotangle = RotationAngle_unwrap(nei,iRotation,x,y,z,rotangleCurrent);
    XYZ = [x y z];

    energy(iter) = en;
    XYZ_iter{iter} = XYZ;
    rotangle_iter(:,iter+1) = rotangle;
    exitflag_iter(iter) = exitflag;
    rotangleCurrent = rotangle;
    fprintf('Generation %d/%d completed (energy %.6g).\n', iter, Nstep, energy(iter));
end

%% Draw equilibrated configurations and the energy history
if plotIterations
    plotConfigurationHistory(XYZ_iter, sides, creases, faces_v_cell, ...
        iRotation, rotangle_initial, rotangle_iter, scaleFactor, ...
        viewAngle, axisLimits);
end

numSteps = numel(energy);
figure;
plot(0:numSteps, [en_initial, energy], 'LineWidth', 1.5);
xlabel('Iteration');
ylabel('Strain energy');
grid on;
fontsize(15, 'points');

function J = FiniteDifferenceJacobian(fun,x0,h,nRows)
J = zeros(nRows,numel(x0));
dx = zeros(size(x0));
for i = 1:numel(x0)
    dx(i) = h;
    fp = fun(x0 + dx);
    fm = fun(x0 - dx);
    J(:,i) = (fp - fm)/(2*h);
    dx(i) = 0;
end
end
