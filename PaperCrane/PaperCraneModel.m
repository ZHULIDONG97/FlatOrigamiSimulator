% Paper crane pattern modeling

scriptDir = fileparts(mfilename('fullpath'));
addpath(fullfile(fileparts(scriptDir), 'Common'));

%% tensegrity modeling
vertices_outer = [
    -10 -10 0;
      0 -10 0;
     10 -10 0;
     10   0 0;
     10  10 0;
      0  10 0;
    -10  10 0;
    -10   0 0;
     10  10-3.6 0;
     10-3.6 10 0;
    ];

vertices_inner = [
      0 -(20-10*sqrt(2)) 0;
     10-5*sqrt(2) -(10-5*sqrt(2)) 0;
     20-10*sqrt(2) 0 0;
     10-5*sqrt(2) 10-5*sqrt(2) 0;
      0 20-10*sqrt(2) 0;
    -(10-5*sqrt(2)) 10-5*sqrt(2) 0;
    -(20-10*sqrt(2)) 0 0;
    -(10-5*sqrt(2)) -(10-5*sqrt(2)) 0;
      0 0 0;
     10-2.4*(sqrt(2)-1) 10-2.4 0;
     10-3.6/sqrt(2) 10-3.6/sqrt(2) 0;
     10-2.4 10-2.4*(sqrt(2)-1) 0
    ];

vertices = [vertices_outer; vertices_inner];

edges_inner = [
     1 11;  2 11;  3 11;  3 12;  3 13;  4 13; 13 20;  9 20;  5 20; 20 21;
     5 21;  5 22; 21 22; 10 22; 14 21; 15 22;  6 15;  7 15;  7 16;  7 17;
     8 17;  1 17;  1 18; 11 18; 11 19; 11 12; 12 19; 12 13; 13 19; 13 14;
    14 19; 14 15; 15 19; 15 16; 16 19; 16 17; 17 19; 17 18; 18 19];

edges_outer = [
     1  2;
     2  3;
     3  4;
     4  9;
     9  5;
     5 10;
    10  6;
     6  7;
     7  8;
     8  1];

edges = [edges_inner; edges_outer];

[faces_v, faces_e, vertices_outer_idx, vertices_outer, vertices_inner_idx, ...
    vertices_inner, sides_idx, sides, creases_idx, creases] = FacesGeneration(vertices, edges);

x = vertices(:,1);
y = vertices(:,2);
z = vertices(:,3);

%% define number and sequence
nv = size(vertices,1);
ne = size(edges,1);
neo = size(sides,1);
nei = size(creases,1);
iR = (1:nei)';

lengths = cellfun(@numel, faces_v);
faces_idx4 = find(lengths == 4);
faces_idx3 = find(lengths == 3);

%% tensegrity model for quadrilateral facets
ns = 0;
struts = zeros(2*numel(faces_idx4),2);
qunits = zeros(size(faces_v,1), ne + size(struts,1));
Cface = [1 -1 0 0;
         0 1 -1 0;
         0 0 1 -1;
        -1 0 0 1;
         1 0 -1 0;
         0 1 0 -1];
Ct = Cface';

for faceIndex = 1:numel(faces_idx4)
        i = faces_idx4(faceIndex);
        vertex_idx = cell2mat(faces_v(i,:));
        edge_idx = cell2mat(faces_e(i,:));
        xf = vertices(vertex_idx,1);
        yf = vertices(vertex_idx,2);
        zf = vertices(vertex_idx,3);

        u = Cface*xf;
        v = Cface*yf;
        w = Cface*zf;
        l = (u.^2 + v.^2 + w.^2).^0.5;
        D = [Ct.*(u./l)'; Ct.*(v./l)'; Ct.*(w./l)'];
        Sf = null(D);
        qface = sign(Sf(1))*Sf./l;

        qunits(i, edge_idx(1:4)) = qface(1:4);

        ns = ns + 1;
        struts(ns,:) = [vertex_idx(1), vertex_idx(3)];
        qunits(i, ne+ns) = qface(5);

        ns = ns + 1;
        struts(ns,:) = [vertex_idx(2), vertex_idx(4)];
        qunits(i, ne+ns) = qface(6);
end

q0 = sum(qunits,1)';
CON = [edges; struts];
nm = size(CON,1);

C = zeros(nm,nv);
for i = 1:nm
    C(i, CON(i,1)) = 1;
    C(i, CON(i,2)) = -1;
end

%% define indices of four vertices that decide rotation angle
iRotation = zeros(nei,4);
for i = 1:nei
    i_e = creases_idx(i);
    i2_v = edges(i_e,1);
    i3_v = edges(i_e,2);
    iface = find(cellfun(@(edgeList) any(edgeList == i_e), faces_e));
    face1_e = cell2mat(faces_e(iface(1),:));
    face2_e = cell2mat(faces_e(iface(2),:));
    edges1 = edges(face1_e,:);
    edges2 = edges(face2_e,:);

    [row2,~] = find(edges1 == i2_v);
    [row3,~] = find(edges1 == i3_v);
    icc = intersect(row2,row3);
    if icc == 1
        icc = length(edges1);
    else
        icc = icc - 1;
    end
    i1_v = setdiff(edges1(icc,:), [i2_v i3_v]);

    [row2,~] = find(edges2 == i2_v);
    [row3,~] = find(edges2 == i3_v);
    icc = intersect(row2,row3);
    if icc == 1
        icc = length(edges2);
    else
        icc = icc - 1;
    end
    i4_v = setdiff(edges2(icc,:), [i2_v i3_v]);

    r12 = [x(i1_v)-x(i2_v), y(i1_v)-y(i2_v), z(i1_v)-z(i2_v)];
    r32 = [x(i3_v)-x(i2_v), y(i3_v)-y(i2_v), z(i3_v)-z(i2_v)];
    Fabn = cross(r32,r12);

    if Fabn(3) > 0
        iRotation(i,:) = [i1_v i2_v i3_v i4_v];
    else
        iRotation(i,:) = [i1_v i3_v i2_v i4_v];
    end
end

%% initial mechanical settings
plevel = 1e7;
q = plevel*q0;

k0 = 1e7*ones(nm,1);

u = C*x;
v = C*y;
w = C*z;
l = (u.^2 + v.^2 + w.^2) .^0.5;
L = diag(l);
L0_1 = inv(diag(k0))*diag(q) + inv(diag(l));
l0_1 = diag(L0_1);
en_initial = 0.5*trace(diag(k0)*(L-inv(L0_1)).^2*L0_1);
rotangle_initial = RotationAngle(nei,iRotation,x,y,z);
rotangle_iter = rotangle_initial;

%% model summary
fprintf('Paper crane model generated.\n');
fprintf('Vertices: %d\n', nv);
fprintf('Edges: %d, sides: %d, creases: %d\n', ne, neo, nei);
fprintf('Faces: %d quadrilateral, %d triangular\n', numel(faces_idx4), numel(faces_idx3));
fprintf('Tensegrity members: %d, struts: %d\n', nm, size(struts,1));
fprintf('Initial strain energy: %.12g\n', en_initial);

if ~exist('deferPaperCraneDrawing', 'var') || ~deferPaperCraneDrawing
    figure('Color', 'w', 'Name', 'Paper crane model')
    Drawpaper(x,y,z,sides,creases,faces_v,neo,nei,iRotation,rotangle_iter);
    view([60 60])
    title('Paper crane model')
end
