function [x, y, z, it, resid, hist] = ff_corrector(x, y, z, nv, nf, k0, C, Tf, L0_1, maxstep, nei, iRotation, iconR, maxIter, forceTol)
if nargin<15, forceTol = 1e-3; end
% Form-finding corrector of the previous method (Form_finding_c), with an iteration counter.
nodeSequence = Tf*(1:3*nv)'; freeSequence = nodeSequence(nf+1:end);
it = 0; hist = [];
while true
    [K, ~, ~, ft] = tangentStiff(x, y, z, C, L0_1, k0, Tf);
    Pk = -ft(nf+1:3*nv);
    resid = norm(Pk,inf); hist(end+1,:) = [resid, 0];
    if resid < forceTol || it >= maxIter, break; end
    J = TransformationD2R(nei,nv,iRotation,x,y,z);
    du = [K(freeSequence,freeSequence); 100*J(iconR,freeSequence)] \ [Pk; zeros(numel(iconR),1)];
    hist(end,2) = norm(du);
    if norm(du) >= maxstep, du = du*maxstep/norm(du); end
    d = zeros(3*nv,1); d(nodeSequence) = [zeros(nf,1); du];
    x = real(x + d(1:nv)); y = real(y + d(nv+1:2*nv)); z = real(z + d(2*nv+1:end));
    it = it + 1;
end
end
