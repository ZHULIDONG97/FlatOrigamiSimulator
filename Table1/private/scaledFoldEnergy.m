function [f,g] = scaledFoldEnergy(u,current,initial,freeDofs,fixed,C, ...
    bar0,length0,EA,stress,force0,lambdaHat)
%SCALEDFOLDENERGY Include all fixed and free displacements in the total energy increment.

displacement = current-initial+reshape(fixed,size(current));
displacement(freeDofs) = displacement(freeDofs)+u;
[f,fullGradient] = miuraDeltaEnergy(displacement(:),(1:numel(displacement))', ...
    C,bar0,length0,EA,stress,force0);
f = f+lambdaHat*dot(u,u);
if nargout>1
    g = fullGradient(freeDofs)+2*lambdaHat*u;
end
end
