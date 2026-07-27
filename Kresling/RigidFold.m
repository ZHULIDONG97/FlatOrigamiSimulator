% Compute a two-stage rigid-folding path for the Kresling strip.
clear
clc
close all
scriptDir = fileparts(mfilename('fullpath'));
addpath(fullfile(fileparts(scriptDir), 'Common'));
Nx = 12; Ny = 3;         % 4x4 cells => (Nx+1)x(Ny+1) vertices

% -------------------------------------------------------------------------
% Step 1: Build original graph (grid e + random diagonals)
% -------------------------------------------------------------------------

% Original grid vertex coordinates (integer lattice)
% Vertex id: vid(i,j) with i=0..Nx, j=0..Ny
vid = zeros(Nx+1, Ny+1);
V0 = zeros((Nx+1)*(Ny+1), 2);
id = 0;
for i = 0:Nx
    for j = 0:Ny
        id = id + 1;
        vid(i+1,j+1) = id;
        V0(id,:) = [i, j];
    end
end
nV = size(V0,1);

center = [Nx/2, Ny/2];
V0 = V0 - center;
corners = V0([1 Nx+1 (Nx+1)*Ny+1 (Nx+1)*(Ny+1)],:);

nHorizontalEdges = Nx*(Ny+1);
nVerticalEdges = (Nx+1)*Ny;
Eframe = zeros(nHorizontalEdges+nVerticalEdges,2);  % original e (vertex ids)

addE = @(a,b) [min(a,b), max(a,b)];

% Axis-aligned grid e
for i = 0:Nx-1
    for j = 0:Ny
        a = vid(i+1,j+1); b = vid(i+2,j+1);
        edgeIndex = i*(Ny+1)+j+1;
        Eframe(edgeIndex,:) = addE(a,b);
    end
end
for i = 0:Nx
    for j = 0:Ny-1
        a = vid(i+1,j+1); b = vid(i+1,j+2);
        edgeIndex = nHorizontalEdges+i*Ny+j+1;
        Eframe(edgeIndex,:) = addE(a,b);
    end
end

% Random diagonals per cell
Ediag = zeros(Nx*Ny,2);
diagState = zeros(Nx,Ny); % 0 none, 1 "\", 2 "/"
for i = 1:Nx
    for j = 1:Ny
        if mod(j,2)==0
            diagState(i,j) = 2;
        else
            diagState(i,j) = 1 ;
        end

        % cell corners:
        % (i-1,j-1) ---- (i,  j-1)
        %    |               |
        % (i-1,j)   ----  (i,  j)
        bl = vid(i,   j);     % (i-1, j-1) in 1-based vid indexing shift handled already
        br = vid(i+1, j);
        tl = vid(i,   j+1);
        tr = vid(i+1, j+1);

        if diagState(i,j) == 1
            % "\" : connect bl - tr
            edgeIndex = (i-1)*Ny+j;
            Ediag(edgeIndex,:) = addE(bl, tr);
        elseif diagState(i,j) == 2
            % "/" : connect tl - br
            edgeIndex = (i-1)*Ny+j;
            Ediag(edgeIndex,:) = addE(tl, br);
        end
    end
end

E0 = [Eframe;Ediag];
nEf = size(Eframe,1);
nEd = size(Ediag,1);
nE0 = size(E0,1);

x0=V0(:,1);
y0=V0(:,2);

V = V0;

V(:,1) = 0.5*V0(:,1);
V(:,2) = 2*V0(:,2);

vertices = [V,zeros(size(V,1),1)];
edges = E0;

[faces_v, faces_e, vertices_outer_idx, vertices_outer,vertices_inner_idx, ...
    vertices_inner, sides_idx ,sides, creases_idx, creases] = FacesGeneration(vertices, edges);


% define number and sequence
nv=size(vertices,1);
ne=size(edges,1);
neo=size(sides,1);
nei=size(creases,1);
nf=size(faces_v,1);
iR = 1:nei ; % Rotation angle index

nm = ne;


CON=[edges];
C=zeros(nm,nv);
for i = 1:nm      % connectivity matrix
    C( i, CON(i,1) ) = 1;
    C( i, CON(i,2) ) = -1;
end

x=vertices(:,1);
y=vertices(:,2);
z=vertices(:,3);

% MV assignment

% mountain 
Val_idx = [2:4:46 90:3:123 88:3:121 53:3:83]';
Mou_idx = setdiff(creases_idx,Val_idx);
Fla_idx = [];

MVassign = zeros(nei,1);
for i = 1:numel(Mou_idx)
    MVassign (find(creases_idx==Mou_idx(i))) = -pi;
end
for i = 1:numel(Val_idx)
    MVassign (find(creases_idx==Val_idx(i))) = pi;
end
%%  define indices of four vertices that decide rotation angle
iRotation=zeros(nei,4);
for i=1:nei
i_e=creases_idx(i);
i2_v=edges(i_e,1);
i3_v=edges(i_e,2);
iface=find(cellfun(@(x) any(x == i_e), faces_e));
face1_e= cell2mat(faces_e(iface(1),:));
face2_e= cell2mat(faces_e(iface(2),:));
edges1=edges(face1_e,:);
edges2=edges(face2_e,:);

% counterclockwise find node 3/4
for j = 1:length(edges1)
   [row2,~]=find(edges1==i2_v);
   [row3,~]=find(edges1==i3_v);
   icc=intersect(row2,row3);
   if icc==1
       icc=length(edges2);
   else
       icc=icc-1;
   end
   i1_v=setdiff(edges1(icc,:),[i2_v i3_v]);
end
for j = 1:length(edges2)
   [row2,~]=find(edges2==i2_v);
   [row3,~]=find(edges2==i3_v);
   icc=intersect(row2,row3);
   if icc==1
       icc=length(edges2);
   else
       icc=icc-1;
   end
   i4_v=setdiff(edges2(icc,:),[i2_v i3_v]);
end

x1=x(i1_v);  y1=y(i1_v);  z1=z(i1_v);
x2=x(i2_v);  y2=y(i2_v);  z2=z(i2_v);
x3=x(i3_v);  y3=y(i3_v);  z3=z(i3_v);

r12=[x1-x2,y1-y2,z1-z2];
r32=[x3-x2,y3-y2,z3-z2];

Fabn=cross(r32,r12);
if Fabn(3)>0
    iRotation(i,1)=i1_v;
    iRotation(i,2)=i2_v;
    iRotation(i,3)=i3_v;
    iRotation(i,4)=i4_v;
else
    iRotation(i,1)=i1_v;
    iRotation(i,2)=i3_v;
    iRotation(i,3)=i2_v;
    iRotation(i,4)=i4_v;
end
end

%% initial mechanical settings
tolmech=1e-5; %mechanism tolerence
k0 = 1e7 * ones(nm,1); % axial stiffness
q = zeros(nm,1);
lamda = 0;
Nstep = 50;
plotIterations = true;
scaleFactor = 1;
viewAngle = [0 90];
axisLimits = [-5 4; -4 4; -4 3];
% lamda_iter=0.1*ones(Nstep,1);
% lamda_iter(1:54)=10000;

% fixX = [1];
% fixY = [1:4:49];
% fixZ = [1];
fixX = [1];
fixY = [1 5];
fixZ = [1 5 6];

[Tf, nfix] = TransformationFixed(fixX, fixY, fixZ, nv);
fixedDofs = sort([fixX(:); fixY(:) + nv; fixZ(:) + 2*nv]);
freeDofs = setdiff((1:3*nv)', fixedDofs, 'stable');

u = C*x;
v = C*y;
w = C*z;
l = (u.^2 + v.^2 + w.^2) .^0.5;
L = diag(l);
L0_1 = inv(diag(k0))*diag(q) + inv(diag(l));
en_initial = 0.5*trace(diag(k0)*(L-inv(L0_1)).^2*L0_1);
rotangle_initial = RotationAngle(nei,iRotation,x,y,z);

%% Initialize generation storage
iter = 0;
tic
totalSteps = 2*Nstep;
energy = zeros(1, totalSteps);
XYZ_iter = cell(1, totalSteps);
rotangle_iter = zeros(nei, totalSteps);
exitflag_iter = zeros(1, totalSteps);
rotangleCurrent = rotangle_initial;
dk = zeros(nfix,1);
freeIdentity = eye(numel(freeDofs));
options = optimoptions('fmincon', 'Algorithm', 'sqp', ...
    'StepTolerance', 1e-7, 'MaxFunctionEvaluations', 10000000, ...
    'MaxIterations', 100000, 'Display', 'none', ...
    'SpecifyObjectiveGradient', true, 'SpecifyConstraintGradient', true);
K = tangentStiff(x, y, z, C, L0_1, k0, Tf);

MVassign1 = zeros(nei,1);
iValidC = [2:4:46 3:4:47];
iValidR = mapCreaseIds(iValidC, creases_idx);
MVassign1 (iValidR) = MVassign (iValidR);
MVassign2 = MVassign;

%% simulation step 1

iconC1 = [2:4:46 3:4:47 52:84 90 121]';
iconR1 = mapCreaseIds(iconC1, creases_idx);
iconR2 = iconR1;

stageStart = rotangleCurrent;
stageTarget = MVassign1;
stageDelta = stageTarget - stageStart;

Asym = [];
bsym = [];
Aeq = [];
beq = [];

for N0iter = 1:Nstep

    rotangle0 = rotangleCurrent;

    if N0iter == 1
        iconR = iconR1;
        targetangle = stageStart(iconR) + stageDelta(iconR)/Nstep;
        iconP = iconR1;
        dtheta = stageDelta(iconP)/Nstep;
    elseif (N0iter < Nstep) && (N0iter > 1)
        iconR = iconR1;
        targetangle = stageStart(iconR) + N0iter*stageDelta(iconR)/Nstep;
        iconP = iconR1;
        dtheta = targetangle - rotangle0(iconP);
    else
        iconR = iconR2;
        targetangle = stageTarget(iconR);
        iconP = iconR2;
        dtheta = targetangle - rotangle0(iconP);
    end

    iter = iter + 1;

    % linear prediction
    J= TransformationD2R(nei,nv,iRotation,x,y,z);
    Jfree = J(:, freeDofs);
    Jcf = Jfree(iconP,:);
    Kf = K(freeDofs, freeDofs);

    if isempty(Asym)
    dp = pinv([Jcf;Aeq],1e-5)*[dtheta;beq];
    N = null([Jcf;Aeq],tolmech);
    else
    AsymJf = Asym*Jfree;
    dp = pinv([Jcf;AsymJf;Aeq],1e-5)*[dtheta;bsym;beq];
    N = null([Jcf;AsymJf;Aeq],tolmech);
    end

    if isempty(N)
        du0 = dp;
    else
        Kreg = Kf + freeIdentity*lamda;
        du0 = dp - N*((N'*Kreg*N)\(N'*Kreg*dp));
    end

    % Optimization minimize strain energy
     [du, ~, exitflag] = fmincon(@(du)Strainenergy(du,x, y, z,C,k0,L0_1,dk,nv,Tf,nfix,lamda), ...
        du0, [], [], Aeq, beq, [], [],...
        @(du)GeoCon_FF(du,x,y,z,iconR,nei,iRotation,dk,Tf,nv,rotangleCurrent,Asym,bsym,targetangle,nfix), options);

    d = zeros(3*nv,1);
    d(freeDofs) = du;

    x = x + d(1:nv);
    y = y + d(nv+1 : 2*nv);
    z = z + d(2*nv +1 : 3*nv);
    x=real(x);
    y=real(y);
    z=real(z);
    u = C*x;
    v = C*y;
    w = C*z;
    l = (u.^2 + v.^2 + w.^2) .^0.5;
    L = diag(l);
    en = 0.5*trace(diag(k0)*(L-inv(L0_1)).^2*L0_1);

    XYZ = [x y z];

    %crease rotation angle
    rotangle = RotationAngle_unwrap(nei,iRotation,x,y,z,rotangleCurrent);
    K = tangentStiff(x, y, z, C, L0_1, k0, Tf);

    energy(iter) = en; 
    XYZ_iter{iter}=XYZ;
    rotangle_iter(:,iter)=rotangle;
    exitflag_iter(iter)=exitflag;
    rotangleCurrent = rotangle;
    fprintf('Rigid fold generation %d: energy %.6g, exit flag %d.\n', ...
        iter, en, exitflag);

end

%% simulation step 2

iconC1 = [52:84 88:123]';
iconR1 = mapCreaseIds(iconC1, creases_idx);
iconR2 = iconR1;

stageStart = rotangleCurrent;
stageTarget = MVassign2;
stageDelta = stageTarget - stageStart;

Asym = [];
bsym = [];
Aeq = [];
beq = [];

for N0iter = 1:Nstep

    rotangle0 = rotangleCurrent;

    if N0iter == 1
        iconR = iconR1;
        targetangle = stageStart(iconR) + stageDelta(iconR)/Nstep;
        iconP = iconR1;
        dtheta = stageDelta(iconP)/Nstep;
    elseif (N0iter < Nstep) && (N0iter > 1)
        iconR = iconR1;
        targetangle = stageStart(iconR) + N0iter*stageDelta(iconR)/Nstep;
        iconP = iconR1;
        dtheta = targetangle - rotangle0(iconP);
    else
        iconR = iconR2;
        targetangle = stageTarget(iconR);
        iconP = iconR2;
        dtheta = targetangle - rotangle0(iconP);
    end

    iter = iter + 1;

    % linear prediction
    J= TransformationD2R(nei,nv,iRotation,x,y,z);
    Jfree = J(:, freeDofs);
    Jcf = Jfree(iconP,:);
    Kf = K(freeDofs, freeDofs);

    if isempty(Asym)
    dp = pinv([Jcf;Aeq],1e-5)*[dtheta;beq];
    N = null([Jcf;Aeq],tolmech);
    else
    AsymJf = Asym*Jfree;
    dp = pinv([Jcf;AsymJf;Aeq],1e-5)*[dtheta;bsym;beq];
    N = null([Jcf;AsymJf;Aeq],tolmech);
    end

    if isempty(N)
        du0 = dp;
    else
        Kreg = Kf + freeIdentity*lamda;
        du0 = dp - N*((N'*Kreg*N)\(N'*Kreg*dp));
    end

    % Optimization minimize strain energy
     [du, ~, exitflag] = fmincon(@(du)Strainenergy(du,x, y, z,C,k0,L0_1,dk,nv,Tf,nfix,lamda), ...
        du0, [], [], Aeq, beq, [], [],...
        @(du)GeoCon_FF(du,x,y,z,iconR,nei,iRotation,dk,Tf,nv,rotangleCurrent,Asym,bsym,targetangle,nfix), options);

    d = zeros(3*nv,1);
    d(freeDofs) = du;

    x = x + d(1:nv);
    y = y + d(nv+1 : 2*nv);
    z = z + d(2*nv +1 : 3*nv);
    x=real(x);
    y=real(y);
    z=real(z);
    u = C*x;
    v = C*y;
    w = C*z;
    l = (u.^2 + v.^2 + w.^2) .^0.5;
    L = diag(l);
    en = 0.5*trace(diag(k0)*(L-inv(L0_1)).^2*L0_1);

    XYZ = [x y z];

    %crease rotation angle
    rotangle = RotationAngle_unwrap(nei,iRotation,x,y,z,rotangleCurrent);
    K = tangentStiff(x, y, z, C, L0_1, k0, Tf);

    energy(iter) = en; 
    XYZ_iter{iter}=XYZ;
    rotangle_iter(:,iter)=rotangle;
    exitflag_iter(iter)=exitflag;
    rotangleCurrent = rotangle;
    fprintf('Rigid fold generation %d: energy %.6g, exit flag %d.\n', ...
        iter, en, exitflag);

end

%% Draw equilibrated configurations and the energy history
if plotIterations
    plotConfigurationHistory(XYZ_iter, sides, creases, faces_v, iRotation, ...
        rotangle_initial, rotangle_iter, scaleFactor, viewAngle, axisLimits);
end

numSteps = numel(energy);
figure;
plot(0:numSteps, [en_initial, energy], 'LineWidth', 1.5);
xlabel('Iteration');
ylabel('Strain energy');
grid on;
fontsize(15, 'points');

function iconR = mapCreaseIds(iconC, creases_idx)
iconR = zeros(length(iconC),1);
for ii = 1:length(iconC)
    idx = find(creases_idx == iconC(ii),1);
    if isempty(idx)
        error('Crease id %d was not found in creases_idx.', iconC(ii));
    end
    iconR(ii) = idx;
end
end
