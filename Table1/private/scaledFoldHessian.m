function H = scaledFoldHessian(u,dual,xyz,freeDofs,fixed,C,invL0,EA, ...
    iRotation,control,Asym,mvSigns,lambdaHat)
%SCALEDFOLDHESSIAN Include material, geometric, regularization and angular curvature.

xyz = xyz+reshape(fixed,size(xyz));
xyz(freeDofs) = xyz(freeDofs)+u;
nv = size(xyz,1);
K = tangentStiff(xyz(:,1),xyz(:,2),xyz(:,3),C,invL0,EA,[]);
nControl = numel(control);
weights = accumarray(control(:),dual.eqnonlin(1:nControl),[size(iRotation,1) 1]);
if ~isempty(Asym)
    weights = weights+Asym'*dual.eqnonlin(nControl+1:end);
end
if ~isempty(mvSigns)
    weights = weights-mvSigns(:).*dual.ineqnonlin;
end
active = find(weights);
entriesPerCrease = 144;
rows = zeros(entriesPerCrease*numel(active),1);
cols = rows;
values = rows;
for i = 1:numel(active)
    crease = active(i);
    nodes = iRotation(crease,:);
    dofs = reshape(nodes(:)+(0:2)*nv,[],1);
    block = weights(crease)*creaseAngleHessian(xyz,nodes);
    index = (i-1)*entriesPerCrease+(1:entriesPerCrease);
    rows(index) = repmat(dofs,12,1);
    cols(index) = repelem(dofs,12,1);
    values(index) = block(:);
end
K = K+sparse(rows,cols,values,3*nv,3*nv);
H = K(freeDofs,freeDofs)+2*lambdaHat*speye(numel(freeDofs));
H = (H+H')/2;
end
