function report = MiuraFlatFoldablePerturbationDemo(varargin)
%MIURAFLATFOLDABLEPERTURBATIONDEMO Build a randomized flat-foldable Miura pattern.
%
% The demo perturbs all non-corner vertices of a Miura-ori crease pattern
% and projects the target coordinates back to the Kawasaki flat-foldability
% constraints at every interior degree-4 vertex.

scriptDir = fileparts(mfilename('fullpath'));
addpath(fullfile(fileparts(scriptDir), 'Common'));

p = inputParser;
p.addParameter('m', 10, @(x) isnumeric(x) && isscalar(x) && x >= 2);
p.addParameter('n', 10, @(x) isnumeric(x) && isscalar(x) && x >= 2);
p.addParameter('a', 1, @(x) isnumeric(x) && isscalar(x) && x > 0);
p.addParameter('b', 1, @(x) isnumeric(x) && isscalar(x) && x > 0);
p.addParameter('alphaDegrees', 60, @(x) isnumeric(x) && isscalar(x));
p.addParameter('perturbationScale', 0.02, @(x) isnumeric(x) && isscalar(x) && x >= 0);
p.addParameter('seed', 20260619, @(x) isnumeric(x) && isscalar(x));
p.parse(varargin{:});
opts = p.Results;

alpha = opts.alphaDegrees*pi/180;
model = buildMiuraPattern(opts.m, opts.n, opts.a, opts.b, alpha);
projection = projectRandomFlatFoldable(model, opts.perturbationScale, opts.seed);

perturbedVertices = model.vertices;
perturbedVertices(:,1) = projection.x;
perturbedVertices(:,2) = projection.y;

displacement = perturbedVertices(:,1:2) - model.vertices(:,1:2);
freeDisplacement = displacement(projection.ifree,:);

report = struct();
report.m = opts.m;
report.n = opts.n;
report.alphaDegrees = opts.alphaDegrees;
report.seed = opts.seed;
report.perturbationScale = opts.perturbationScale;
report.kawasakiResidualNorm = norm(projection.residual);
report.maxKawasakiResidual = max(abs(projection.residual));
report.iterations = projection.iterations;
report.exitflag = projection.exitflag;
report.rmsDisplacement = sqrt(mean(sum(freeDisplacement.^2, 2)));
report.maxDisplacement = max(sqrt(sum(freeDisplacement.^2, 2)));

[faces_v, faces_e, ~, ~, ~, ~, ~, sides, creases_idx, creases] = ...
    FacesGeneration(perturbedVertices, model.edges);
iRotation = BuildRotationIndices(perturbedVertices, model.edges, faces_e, creases_idx);
rotangle = RotationAngle(size(creases,1), iRotation, ...
    perturbedVertices(:,1), perturbedVertices(:,2), perturbedVertices(:,3));

figure('Color', 'w', 'Name', 'Random flat-foldable Miura-ori');
Drawpaper(perturbedVertices(:,1), perturbedVertices(:,2), perturbedVertices(:,3), ...
    sides, creases, faces_v, size(sides,1), size(creases,1), iRotation, rotangle);
view(0, 90)
title('Random flat-foldable Miura-ori')

fprintf(['Projection completed in %d iterations; Kawasaki residual norm: ', ...
    '%.3e.\n'], report.iterations, report.kawasakiResidualNorm);
end

function model = buildMiuraPattern(m, n, a, b, alpha)
vertices = zeros((m + 1)*(n + 1), 3);
idx = 0;
for i = 0:m
    for j = 0:n
        idx = idx + 1;
        if mod(j, 2) == 0
            x0 = i*a;
        else
            x0 = i*a + b*cos(alpha);
        end
        y0 = j*b*sin(alpha);
        vertices(idx,:) = [x0, y0, 0];
    end
end

sides = zeros(0,2);
creases = zeros(0,2);

for j = 1:n
    sides(end+1,:) = [j, j + 1]; %#ok<AGROW>
end
for i = 1:m
    sides(end+1,:) = [(i - 1)*(n + 1) + 1, i*(n + 1) + 1]; %#ok<AGROW>
end
for j = 1:n
    sides(end+1,:) = [(n + 1)*m + j, (n + 1)*m + j + 1]; %#ok<AGROW>
end
for i = 1:m
    sides(end+1,:) = [i*(n + 1), (i + 1)*(n + 1)]; %#ok<AGROW>
end

for i = 1:m
    for j = 1:n-1
        index1 = (i - 1)*(n + 1) + j + 1;
        index2 = index1 + n + 1;
        creases(end+1,:) = [index1, index2]; %#ok<AGROW>
    end
end
for i = 1:m-1
    for j = 1:n
        index1 = i*(n + 1) + j;
        index2 = i*(n + 1) + j + 1;
        creases(end+1,:) = [index1, index2]; %#ok<AGROW>
    end
end

edges = [sides; creases];
interiorVertices = zeros((m - 1)*(n - 1), 1);
count = 0;
for i = 1:m-1
    for j = 1:n-1
        count = count + 1;
        interiorVertices(count) = i*(n + 1) + j + 1;
    end
end

iVertexAngle = buildInteriorVertexNeighborOrder(vertices, edges, interiorVertices);

MVassignHor = repmat([pi, -pi], 1, m*(n - 1)/2);
MVassignVer = [];
for i = 1:m-1
    MVassignVer = [MVassignVer, ones(1,n)*pi*(-1)^i]; %#ok<AGROW>
end

model = struct();
model.vertices = vertices;
model.sides = sides;
model.creases = creases;
model.edges = edges;
model.iVertexAngle = iVertexAngle;
model.MVassign = [MVassignHor, MVassignVer]';
model.m = m;
model.n = n;
end

function iVertexAngle = buildInteriorVertexNeighborOrder(vertices, edges, interiorVertices)
nv = size(vertices, 1);
ne = size(edges, 1);
inc = cell(nv, 1);
for k = 1:ne
    ia = edges(k, 1);
    ib = edges(k, 2);
    inc{ia}(end+1) = k;
    inc{ib}(end+1) = k;
end

iVertexAngle = zeros(numel(interiorVertices), 5);
iVertexAngle(:,1) = interiorVertices(:);

for v = 1:numel(interiorVertices)
    vi = interiorVertices(v);
    incidentEdges = inc{vi};
    angle = zeros(numel(incidentEdges), 1);

    for t = 1:numel(incidentEdges)
        edgeId = incidentEdges(t);
        other = sum(edges(edgeId,:)) - vi;
        d = vertices(other,:) - vertices(vi,:);
        angle(t) = atan2(d(2), d(1));
    end

    [~, order] = sort(angle);
    incidentEdges = incidentEdges(order);
    iVertexAngle(v,2:5) = sum(edges(incidentEdges,:), 2) - vi;
end
end

function projection = projectRandomFlatFoldable(model, perturbationScale, seed)
vertices = model.vertices;
nv = size(vertices, 1);
m = model.m;
n = model.n;
cornerNodes = [1, n + 1, m*(n + 1) + 1, (m + 1)*(n + 1)]';
ifree = setdiff((1:nv)', cornerNodes);

x0 = vertices(:,1);
y0 = vertices(:,2);
nfree = numel(ifree);
XYbase = [x0(ifree); y0(ifree)];

rng(seed);
spanX = max(x0) - min(x0);
spanY = max(y0) - min(y0);
step = perturbationScale*mean([spanX, spanY]);
randomDisplacement = step*(2*rand(nfree, 2) - 1);
XYtarget = XYbase + [randomDisplacement(:,1); randomDisplacement(:,2)];

fun = @(XYfree) kawasakiResidual(XYfree, model.iVertexAngle, x0, y0, ifree);
XYfree = XYtarget;

tol = 1e-9;
fdStep = 1e-6;
maxIter = 60;
exitflag = 0;

for iter = 1:maxIter
    residual = fun(XYfree);
    if norm(residual) < tol
        exitflag = 1;
        break
    end

    J = finiteDifferenceJacobian(fun, XYfree, fdStep*max(1, norm(XYfree)));
    correction = -pinv(J, 1e-8)*residual;

    lambda = 1;
    currentNorm = norm(residual);
    accepted = false;
    for ls = 1:12
        trial = XYfree + lambda*correction;
        trialNorm = norm(fun(trial));
        if trialNorm < currentNorm
            XYfree = trial;
            accepted = true;
            break
        end
        lambda = lambda/2;
    end

    if ~accepted
        break
    end
end

x = x0;
y = y0;
x(ifree) = XYfree(1:nfree);
y(ifree) = XYfree(nfree+1:end);

projection = struct();
projection.x = x;
projection.y = y;
projection.ifree = ifree;
projection.XYtarget = XYtarget;
projection.XYbase = XYbase;
projection.residual = fun(XYfree);
projection.iterations = iter;
projection.exitflag = exitflag;
end

function ceq = kawasakiResidual(XYfree, iVertexAngle, x0, y0, ifree)
nfree = numel(ifree);
x = x0;
y = y0;
x(ifree) = XYfree(1:nfree);
y(ifree) = XYfree(nfree+1:end);

nvi = size(iVertexAngle, 1);
ceq = zeros(2*nvi, 1);

for i = 1:nvi
    iv = iVertexAngle(i, 1);
    in1 = iVertexAngle(i, 2);
    in2 = iVertexAngle(i, 3);
    in3 = iVertexAngle(i, 4);
    in4 = iVertexAngle(i, 5);

    dx1 = x(in1) - x(iv); dy1 = y(in1) - y(iv);
    dx2 = x(in2) - x(iv); dy2 = y(in2) - y(iv);
    dx3 = x(in3) - x(iv); dy3 = y(in3) - y(iv);
    dx4 = x(in4) - x(iv); dy4 = y(in4) - y(iv);

    a1 = atan2(dx1*dy2 - dy1*dx2, dx1*dx2 + dy1*dy2);
    a2 = atan2(dx2*dy3 - dy2*dx3, dx2*dx3 + dy2*dy3);
    a3 = atan2(dx3*dy4 - dy3*dx4, dx3*dx4 + dy3*dy4);
    a4 = atan2(dx4*dy1 - dy4*dx1, dx4*dx1 + dy4*dy1);

    ceq(2*(i - 1) + 1) = (a1 + a3 - pi)/pi;
    ceq(2*(i - 1) + 2) = (a2 + a4 - pi)/pi;
end
end

function J = finiteDifferenceJacobian(fun, x0, h)
f0 = fun(x0);
J = zeros(numel(f0), numel(x0));
for i = 1:numel(x0)
    dx = zeros(size(x0));
    dx(i) = h;
    fp = fun(x0 + dx);
    fm = fun(x0 - dx);
    J(:,i) = (fp - fm)/(2*h);
end
end
