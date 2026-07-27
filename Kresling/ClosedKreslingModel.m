% Standard closed Kresling model generated from the existing Kresling pattern.
% The strip is closed in the circumferential direction. The circumferential
% chord length equals the horizontal edge length of the flat pattern, so every
% triangular facet keeps the same side lengths as the original pattern.

scriptDir = fileparts(mfilename('fullpath'));
addpath(fullfile(fileparts(scriptDir), 'Common'));

Nx = 12;          % number of cells around the circumference
Ny = 3;           % number of cell rows in height
edgeCirc = 0.5;   % horizontal edge length used in the existing scripts
edgeHeight = 2.0; % vertical edge length used in the existing scripts

radius = edgeCirc/(2*sin(pi/Nx));
thetaStep = 2*pi/Nx;

vid = zeros(Nx, Ny + 1);
vertices = zeros(Nx*(Ny + 1), 3);

id = 0;
for i = 1:Nx
    theta = (i - 1)*thetaStep;
    for j = 1:(Ny + 1)
        id = id + 1;
        vid(i,j) = id;
        vertices(id,:) = [radius*cos(theta), radius*sin(theta), (j - 1)*edgeHeight];
    end
end

edges = zeros(0,2);
edgeType = strings(0,1);
edgeMap = containers.Map('KeyType','char','ValueType','double');

for j = 1:(Ny + 1)
    for i = 1:Nx
        ip = mod(i, Nx) + 1;
        [edges, edgeType, edgeMap] = addEdge(edges, edgeType, edgeMap, vid(i,j), vid(ip,j), "hoop");
    end
end

for j = 1:Ny
    for i = 1:Nx
        [edges, edgeType, edgeMap] = addEdge(edges, edgeType, edgeMap, vid(i,j), vid(i,j+1), "vertical");
    end
end

diagState = zeros(Nx, Ny);
for j = 1:Ny
    for i = 1:Nx
        ip = mod(i, Nx) + 1;
        if mod(j,2) == 1
            diagState(i,j) = 1; % "\"
            [edges, edgeType, edgeMap] = addEdge(edges, edgeType, edgeMap, vid(i,j), vid(ip,j+1), "diagonal");
        else
            diagState(i,j) = 2; % "/"
            [edges, edgeType, edgeMap] = addEdge(edges, edgeType, edgeMap, vid(i,j+1), vid(ip,j), "diagonal");
        end
    end
end

faces_v = cell(2*Nx*Ny, 1);
faces_e = cell(2*Nx*Ny, 1);
f = 0;
for j = 1:Ny
    for i = 1:Nx
        ip = mod(i, Nx) + 1;
        bl = vid(i,j);
        br = vid(ip,j);
        tl = vid(i,j+1);
        tr = vid(ip,j+1);

        if diagState(i,j) == 1
            f = f + 1;
            faces_v{f} = [bl br tr];
            faces_e{f} = edgeIds([bl br; br tr; bl tr], edgeMap);

            f = f + 1;
            faces_v{f} = [bl tr tl];
            faces_e{f} = edgeIds([bl tr; tr tl; tl bl], edgeMap);
        else
            f = f + 1;
            faces_v{f} = [bl br tl];
            faces_e{f} = edgeIds([bl br; br tl; tl bl], edgeMap);

            f = f + 1;
            faces_v{f} = [br tr tl];
            faces_e{f} = edgeIds([br tr; tr tl; tl br], edgeMap);
        end
    end
end

sides_idx = find(edgeType == "hoop" & isBoundaryHoop(edges, vid, Ny));
creases_idx = setdiff((1:size(edges,1))', sides_idx);
sides = edges(sides_idx,:);
creases = edges(creases_idx,:);

iRotation = buildCreaseRotations(creases_idx, edges, faces_v, faces_e, ...
    vertices);

x = vertices(:,1);
y = vertices(:,2);
z = vertices(:,3);
nv = size(vertices,1);
ne = size(edges,1);
neo = size(sides,1);
nei = size(creases,1);

fprintf('Closed Kresling model generated.\n');
fprintf('Nodes: %d, edges: %d, triangular faces: %d\n', nv, ne, numel(faces_v));
fprintf('Radius: %.12g\n', radius);

checkTriangleLengths(vertices, faces_v, edgeCirc, edgeHeight);
rotangle_initial = RotationAngle(nei, iRotation, x, y, z);

if ~exist('deferClosedKreslingDrawing', 'var') || ~deferClosedKreslingDrawing
    figure('Color','w', 'Name', 'Standard closed Kresling model')
    Drawpaper(x,y,z,sides,creases,faces_v,neo,nei,iRotation,rotangle_initial);
set(gcf, 'Color', 'w')
axis equal
axis off
view(35, 25)
title('Standard closed Kresling model')


    title('Standard closed Kresling model')
end

function [edges, edgeType, edgeMap, idx] = addEdge(edges, edgeType, edgeMap, a, b, typeName)
    key = edgeKey(a, b);
    if isKey(edgeMap, key)
        idx = edgeMap(key);
        return
    end
    edges(end+1,:) = [a b];
    edgeType(end+1,1) = typeName;
    idx = size(edges,1);
    edgeMap(key) = idx;
end

function ids = edgeIds(edgePairs, edgeMap)
    ids = zeros(1, size(edgePairs,1));
    for kk = 1:size(edgePairs,1)
        ids(kk) = edgeMap(edgeKey(edgePairs(kk,1), edgePairs(kk,2)));
    end
end

function key = edgeKey(a, b)
    a = double(a);
    b = double(b);
    if a > b
        tmp = a;
        a = b;
        b = tmp;
    end
    key = sprintf('%d_%d', a, b);
end

function mask = isBoundaryHoop(edgeList, idGrid, nRows)
    bottom = sort(idGrid(:,1));
    top = sort(idGrid(:,nRows + 1));
    mask = false(size(edgeList,1), 1);
    for kk = 1:size(edgeList,1)
        e = sort(edgeList(kk,:));
        mask(kk) = all(ismember(e, bottom)) || all(ismember(e, top));
    end
end

function checkTriangleLengths(V, F, a, b)
    target = sort([a, b, hypot(a,b)]);
    maxErr = 0;
    for kk = 1:numel(F)
        ids = F{kk};
        p = V(ids,:);
        lens = sort([norm(p(1,:) - p(2,:)), ...
                     norm(p(2,:) - p(3,:)), ...
                     norm(p(3,:) - p(1,:))]);
        maxErr = max(maxErr, max(abs(lens - target)));
    end
    fprintf('Max triangle side-length error: %.3e\n', maxErr);
end

function drawEdges(edgeList, x, y, z, colorValue, lineStyle, lineWidth)
    for kk = 1:size(edgeList,1)
        a = edgeList(kk,1);
        b = edgeList(kk,2);
        plot3([x(a) x(b)], [y(a) y(b)], [z(a) z(b)], ...
            'Color', colorValue, ...
            'LineStyle', lineStyle, ...
            'LineWidth', lineWidth);
    end
end

function iRotation = buildCreaseRotations(creaseIds, edgeList, Fv, Fe, V)
    iRotation = zeros(numel(creaseIds), 4);
    x = V(:,1);
    y = V(:,2);
    z = V(:,3);

    for ii = 1:numel(creaseIds)
        edgeId = creaseIds(ii);
        faceIds = find(cellfun(@(ids) any(ids == edgeId), Fe));
        if numel(faceIds) ~= 2
            error('Crease edge %d must have exactly two adjacent faces.', edgeId);
        end

        a = edgeList(edgeId, 1);
        b = edgeList(edgeId, 2);
        face1 = Fv{faceIds(1)};
        face2 = Fv{faceIds(2)};
        c = setdiff(face1, [a b]);
        d = setdiff(face2, [a b]);

        if numel(c) ~= 1 || numel(d) ~= 1
            error('Crease edge %d must connect two triangular faces.', edgeId);
        end

        candidates = [
            c a b d
            c b a d
            d a b c
            d b a c
        ];

        angles = zeros(size(candidates,1), 1);
        upperScore = zeros(size(candidates,1), 1);
        for jj = 1:size(candidates,1)
            angles(jj) = localRotationAngle(candidates(jj,:), x, y, z);
            upperScore(jj) = outwardNormalScore(candidates(jj,:), V);
        end

        [~, idx] = max(upperScore);
        iRotation(ii,:) = candidates(idx,:);
    end
end

function score = outwardNormalScore(ids, V)
    i1 = ids(1);
    i2 = ids(2);
    i3 = ids(3);
    i4 = ids(4);

    p1 = V(i1,:);
    p2 = V(i2,:);
    p3 = V(i3,:);
    p4 = V(i4,:);

    edge23 = p3 - p2;
    normal1 = cross(edge23, p1 - p2);
    normal2 = cross(edge23, p3 - p4);

    radial1 = outwardRadialDirection((p1 + p2 + p3)/3);
    radial2 = outwardRadialDirection((p2 + p3 + p4)/3);

    score = normalizedDot(normal1, radial1) + normalizedDot(normal2, radial2);
end

function radial = outwardRadialDirection(point)
    radial = [point(1), point(2), 0];
    if norm(radial) < eps
        radial = [1, 0, 0];
    else
        radial = radial/norm(radial);
    end
end

function value = normalizedDot(a, b)
    if norm(a) < eps || norm(b) < eps
        value = -inf;
    else
        value = dot(a,b)/(norm(a)*norm(b));
    end
end

function angle = localRotationAngle(ids, x, y, z)
    i1 = ids(1);
    i2 = ids(2);
    i3 = ids(3);
    i4 = ids(4);

    rij = [x(i1)-x(i2), y(i1)-y(i2), z(i1)-z(i2)];
    rkj = [x(i3)-x(i2), y(i3)-y(i2), z(i3)-z(i2)];
    rkl = [x(i3)-x(i4), y(i3)-y(i4), z(i3)-z(i4)];

    m = cross(rkj, rij);
    n = cross(rkj, rkl);
    angle = atan2((cross(n,m)/rkj)*norm(rkj), dot(n,m));
end
