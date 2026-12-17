
clear
clc
close all

% Symmetric Kresling folding simulation with an explicit geometric ratio.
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
Mou_idx = setdiff(creases_idx,[88:123]');
Val_idx = [88:123]';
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

%% Trace the two-penalty path with the same scaled solver as Table 1
addpath(fullfile(fileparts(scriptDir),'Table1'));
plotIterations = true;
scaleFactor = 1;
viewAngle = [0 90];
axisLimits = [-5 4; -4 4; -5 4];
rotangle_initial = RotationAngle(nei,iRotation,x,y,z);
en_initial = 0;

% Use 36 zigzag controls and 22 symmetry equations throughout the path.
% At the last increment, add one horizontal control per row.
[XYZ_iter,rotangle_iter,energy,exitflag_iter,controlHistory,Asym] = ...
    solveKreslingType2(vertices,C,iRotation,creases_idx,MVassign);
iconR = controlHistory{end};
XYZ = XYZ_iter{end};
x = XYZ(:,1);
y = XYZ(:,2);
z = XYZ(:,3);
etaFlatDeg = rad2deg(max(abs(abs(rotangle_iter(:,end))-pi)));
fprintf('Final fold-angle error %.9g degrees.\n',etaFlatDeg);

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
