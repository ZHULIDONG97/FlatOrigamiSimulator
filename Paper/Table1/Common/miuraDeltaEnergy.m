function [deltaU,gradient] = miuraDeltaEnergy(du, freeDofs, C, bar0, length0, EA, stress, force0)
%MIURADELTAENERGY Evaluate the energy increment relative to the flat state.

displacement = zeros(size(C,2),3);
displacement(freeDofs) = du;
deltaBar = C*displacement;
bar = bar0+deltaBar;
length = sqrt(sum(bar.^2,2));
deltaLength = sum(deltaBar.*(2*bar0+deltaBar),2)./(length+length0);

% Expand the geometric contribution around the assembled coordinates.
deltaForce = stress*displacement;
materialWeight = EA./length0;
deltaU = sum(displacement.*(force0+0.5*deltaForce),'all') + ...
    0.5*sum(materialWeight.*deltaLength.^2);
if nargout > 1
    totalForce = force0+deltaForce+C'*((materialWeight.*deltaLength./length).*bar);
    gradient = totalForce(freeDofs);
end
end
