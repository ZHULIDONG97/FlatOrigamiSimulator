function M = MarsModel(pattern, prestressLevel, axialStiffness)
%MARSMODEL Build the regular or perturbed Mars tessellation.
%   Crease geometry adapted from Evans et al. (2015), Fig. 20(a).
%   Panels with more than three nodes use the generalized Gruenbaum
%   construction (center node on the convex hull, fan, closing
%   member between the two neighbouring nodes). Each unit is checked for
%   super-stability: one self-stress, PSD force-density matrix of rank
%   n_e-3, and no affine motion preserving member lengths (conic condition).

scriptDir = fileparts(mfilename('fullpath'));
addpath(fullfile(fileparts(scriptDir),'Common'));
if nargin < 1, pattern = "regular"; end
pattern = validatestring(pattern,{'regular','perturbed'});
jsonFile = fullfile(scriptDir,['mars_' pattern '.json']);
if nargin < 2, prestressLevel = 1e7; end
if nargin < 3, axialStiffness = 1e7; end
S = jsondecode(fileread(jsonFile));
V = [S.vertices, zeros(size(S.vertices,1),1)];
% JSON uses zero-based node indices. MV signs follow the crease rows.
sidesIn = S.sides + 1;
creasesIn = S.creases + 1;
mvIn = S.MV(:);
edges = [sidesIn; creasesIn];
nv = size(V,1);
assert(all(edges(:)>=1 & edges(:)<=nv) && all(edges(:,1)~=edges(:,2)));
assert(numel(mvIn)==size(creasesIn,1) && all(abs(mvIn)==1));
[faces_v, faces_e, ~, ~, ~, ~, sides_idx, sides, creases_idx, creases] = FacesGeneration(V, edges);
neo = numel(sides_idx);
nei = numel(creases_idx);
assert(neo == size(sidesIn,1) && nei == size(creasesIn,1), 'Edge classification mismatch.');
% Map MV signs to FacesGeneration crease order (creases_idx indexes edges).
MVassign = pi*mvIn(creases_idx - size(sidesIn,1));
nf = numel(faces_v);

%% Panel units
members = zeros(0,2);
forceDensity = zeros(0,1);
unitInfo = struct('nodes',{},'members',{},'sigma',{},'centre',{},'convex',{}, ...
    'minEigOmega',{},'rankOmega',{},'conicRank',{},'superStable',{});
for f = 1:nf
    nodes = faces_v{f}(:)';
    P = V(nodes,1:2);
    n = numel(nodes);
    if n == 3
        mem = nodes([1 2; 2 3; 3 1]);
        sigma = zeros(3,1);
        unitInfo(f).superStable = true;
        unitInfo(f).centre = NaN;
    else
        hull = convhull(P(:,1),P(:,2));   % CCW, closed, collinear points removed
        hull = hull(1:end-1);
        ok = false;
        for h = 1:numel(hull)
            c = hull(h);
            nbA = hull(mod(h-2,numel(hull))+1);
            nbB = hull(mod(h,numel(hull))+1);
            others = setdiff(1:n, c);
            ang = atan2(P(others,2)-P(c,2), P(others,1)-P(c,1));
            refAng = atan2(P(nbB,2)-P(c,2), P(nbB,1)-P(c,1));
            rel = mod(ang - refAng, 2*pi);
            [~, ord] = sort(rel);
            others = others(ord);
            assert(others(1) == nbB && others(end) == nbA);
            loc = [repmat(c,n-1,1), others(:); others(1:end-1)', others(2:end)'; nbA nbB];
            [sigma, info] = unitSelfStress(P, loc);
            if info.superStable
                ok = true;
                break
            end
        end
        assert(ok, 'Face %d: no super-stable Gruenbaum unit found.', f);
        mem = nodes(loc);
        unitInfo(f).centre = nodes(c);
        unitInfo(f).minEigOmega = info.minEig;
        unitInfo(f).rankOmega = info.rankOmega;
        unitInfo(f).conicRank = info.conicRank;
        unitInfo(f).superStable = true;
    end
    unitInfo(f).nodes = nodes;
    unitInfo(f).members = mem;
    unitInfo(f).sigma = sigma;
    A = polyarea(P(:,1),P(:,2));
    hull = convhull(P(:,1),P(:,2));
    hullArea = polyarea(P(hull,1), P(hull,2));
    unitInfo(f).convex = abs(hullArea - A) < 1e-10*hullArea;
    lens = vecnorm(V(mem(:,1),:) - V(mem(:,2),:),2,2);
    q = prestressLevel*sigma./lens;            % force densities
    for k = 1:size(mem,1)
        key = sort(mem(k,:));
        idx = find(members(:,1)==key(1) & members(:,2)==key(2),1);
        if isempty(idx)
            members(end+1,:) = key; %#ok<AGROW>
            forceDensity(end+1,1) = q(k); %#ok<AGROW>
        else
            forceDensity(idx) = forceDensity(idx) + q(k);
        end
    end
end
nm = size(members,1);
C = sparse([1:nm, 1:nm], [members(:,1); members(:,2)], [ones(nm,1); -ones(nm,1)], nm, nv);
C = full(C);
k0 = axialStiffness*ones(nm,1);
l = vecnorm(C*V,2,2);
invL0 = forceDensity./k0 + 1./l;
assert(all(invL0 > 0), 'Prestress level gives non-positive rest lengths.');
L0_1 = diag(invL0);
assert(norm(C'*(forceDensity.*(C*V)),inf) < 1e-6*prestressLevel, 'Global self-equilibrium failed.');

%% Crease rotation node quadruples
iRotation = zeros(nei,4);
for i = 1:nei
    e = creases_idx(i);
    a = edges(e,1); b = edges(e,2);
    fs = find(cellfun(@(x) any(x==e), faces_e));
    assert(numel(fs)==2);
    pick = zeros(1,2);
    for s = 1:2
        cyc = faces_v{fs(s)}(:)';
        pos = find(cyc==a);
        if cyc(mod(pos,numel(cyc))+1) == b, p = a; r = b; else, p = b; r = a; end
        % face interior lies to the left of p->r; take the farthest node there
        d = V(r,1:2)-V(p,1:2);
        w = V(cyc,1:2)-V(p,1:2);
        crossv = d(1)*w(:,2) - d(2)*w(:,1);
        [mx, j] = max(crossv);
        assert(mx > 1e-6*norm(d)^2);
        pick(s) = cyc(j);
    end
    i1 = pick(1); i4 = pick(2);
    r12 = V(i1,:)-V(a,:); r32 = V(b,:)-V(a,:);
    if cross(r32,r12)*[0;0;1] > 0
        iRotation(i,:) = [i1 a b i4];
    else
        iRotation(i,:) = [i1 b a i4];
    end
end
rot0 = RotationAngle(nei,iRotation,V(:,1),V(:,2),V(:,3));
assert(norm(rot0,inf) < 1e-12);

M = struct('vertices',V,'edges',edges,'faces_v',{faces_v},'faces_e',{faces_e}, ...
    'sides',sides,'creases',creases,'sides_idx',sides_idx,'creases_idx',creases_idx, ...
    'nv',nv,'nei',nei,'neo',neo,'members',members,'C',C,'k0',k0,'L0_1',L0_1, ...
    'forceDensity',forceDensity,'iRotation',iRotation,'MVassign',MVassign, ...
    'unitInfo',unitInfo,'prestressLevel',prestressLevel);
end

function [sigma, info] = unitSelfStress(P, loc)
n = size(P,1); m = size(loc,1);
d = P(loc(:,1),:) - P(loc(:,2),:);
l = vecnorm(d,2,2);
u = d./l;
A = zeros(2*n, m);                           % planar equilibrium matrix (force basis)
for k = 1:m
    A(loc(k,1),k) = u(k,1);  A(loc(k,2),k) = -u(k,1);
    A(n+loc(k,1),k) = u(k,2); A(n+loc(k,2),k) = -u(k,2);
end
N = null(A, 1e-10);
info.nSelfStress = size(N,2);
info.superStable = false; info.minEig = NaN; info.rankOmega = NaN; info.conicRank = NaN;
sigma = [];
if size(N,2) ~= 1, return; end
sigma = N(:,1)/norm(N(:,1));
q = sigma./l;
Cl = zeros(m,n);
for k = 1:m, Cl(k,loc(k,1)) = 1; Cl(k,loc(k,2)) = -1; end
Om = Cl'*diag(q)*Cl;
if trace(Om) < 0, sigma = -sigma; Om = -Om; end
ev = eig((Om+Om')/2);
info.minEig = min(ev)/max(abs(ev));
info.rankOmega = sum(ev > 1e-9*max(abs(ev)));
conic = [d(:,1).^2, 2*d(:,1).*d(:,2), d(:,2).^2];
info.conicRank = rank(conic, 1e-9*max(abs(conic(:))));
info.superStable = info.minEig > -1e-10 && info.rankOmega == n-3 && info.conicRank == 3;
end
