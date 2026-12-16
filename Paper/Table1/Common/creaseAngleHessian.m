function H = creaseAngleHessian(xyz, rotationNodes)
%CREASEANGLEHESSIAN Differentiate the signed crease gradient analytically.
% The local coordinate order is [x(nodes); y(nodes); z(nodes)].

p = xyz(rotationNodes,:).';
a = p(:,1)-p(:,2);
edge = p(:,3)-p(:,2);
b = p(:,3)-p(:,4);
m = cross(edge,a);
n = cross(edge,b);
edgeLengthSquared = dot(edge,edge);
edgeLength = sqrt(edgeLengthSquared);
mSquared = dot(m,m);
nSquared = dot(n,n);

% Differentiate the local edge vectors and the two normal vectors.
da = kron(eye(3),[1 -1 0 0]);
de = kron(eye(3),[0 -1 1 0]);
db = kron(eye(3),[0 0 1 -1]);
nLocalDofs = size(da,2);
edgeColumns = repmat(edge,1,nLocalDofs);
dm = cross(de,repmat(a,1,nLocalDofs),1)+cross(edgeColumns,da,1);
dn = cross(de,repmat(b,1,nLocalDofs),1)+cross(edgeColumns,db,1);
dEdgeLength = edge.'*de/edgeLength;

% Differentiate the end-face terms in TransformationD2R.
g1 = (edgeLength/mSquared)*m;
g4 = (edgeLength/nSquared)*n;
dg1 = (edgeLength/mSquared)*dm + ...
    m*(dEdgeLength-(2*edgeLength/mSquared)*(m.'*dm))/mSquared;
dg4 = (edgeLength/nSquared)*dn + ...
    n*(dEdgeLength-(2*edgeLength/nSquared)*(n.'*dn))/nSquared;

% Differentiate the projections that distribute rotations to hinge nodes.
aFraction = dot(a,edge)/edgeLengthSquared;
bFraction = dot(b,edge)/edgeLengthSquared;
dEdgeLengthSquared = 2*(edge.'*de);
daFraction = (edge.'*da+a.'*de-aFraction*dEdgeLengthSquared)/edgeLengthSquared;
dbFraction = (edge.'*db+b.'*de-bFraction*dEdgeLengthSquared)/edgeLengthSquared;
dg2 = (aFraction-1)*dg1-bFraction*dg4+g1*daFraction-g4*dbFraction;
dg3 = (bFraction-1)*dg4-aFraction*dg1+g4*dbFraction-g1*daFraction;

% Pack gradient derivatives in the same block ordering as the global Jacobian.
H = zeros(nLocalDofs);
H(1:4:end,:) = dg1;
H(2:4:end,:) = dg2;
H(3:4:end,:) = dg3;
H(4:4:end,:) = dg4;
H = (H+H.')/2;
end
