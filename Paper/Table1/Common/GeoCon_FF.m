function [c, ceq, cgrad, ceqgrad] = GeoCon_FF(du, x, y, z, iconR, nei, ...
    iRotation, dk, Tf, nv, rotangleHistory, Asym, bsym, targetangle, nfix, varargin)
%GEOCON_FF Evaluate crease targets and optional inequality constraints.
% Optional input: mountain-valley sign vector.

d = Tf' * [dk; du];
x = x + d(1:nv);
y = y + d(nv+1:2*nv);
z = z + d(2*nv+1:3*nv);

rotangle = RotationAngle_unwrap(nei, iRotation, x, y, z, rotangleHistory);

% Assemble only crease derivatives used by active equality and sign constraints.
activeRows = iconR(:);
if ~isempty(Asym)
    activeRows = [activeRows; find(any(Asym ~= 0,1)).'];
end
if isscalar(varargin) && numel(varargin{1}) == nei
    activeRows = [activeRows; find(varargin{1}(:) ~= 0)];
end
J = TransformationD2R(nei,nv,iRotation,x,y,z,unique(activeRows));

ceq1 = rotangle(iconR) - targetangle;
if isempty(Asym)
    ceq2 = [];
else
    ceq2 = Asym*rotangle - bsym;
end
ceq = [ceq1; ceq2];

Jt = J*Tf';
Jfree = Jt(:,nfix+1:3*nv);
ceqgrad1 = (Jt(iconR,nfix+1:3*nv))';
if isempty(Asym)
    ceqgrad2 = [];
else
    AsymJt = Asym*Jt;
    ceqgrad2 = (AsymJt(:,nfix+1:3*nv))';
end
ceqgrad = [ceqgrad1, ceqgrad2];

if isempty(varargin)
    c = [];
    cgrad = [];
elseif isscalar(varargin)
    [c, cgrad] = MVSignConstraint(rotangle, Jfree, varargin{1});
else
    error('GeoCon_FF:InvalidOptionalInputs', ...
        'Use no optional input or one mountain-valley sign vector.');
end
end
