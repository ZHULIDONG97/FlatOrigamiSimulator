function [f, grad] = Strainenergy(du, x, y, z, C, k0, L0_1, dk, nv, Tf, ...
    nfix, lambda, useAbsoluteRestLengths)
%STRAINENERGY Evaluate member strain energy and displacement regularization.

if nargin < 13
    useAbsoluteRestLengths = false;
end

d = Tf' * [dk; du];
x = x + d(1:nv);
y = y + d(nv+1:2*nv);
z = z + d(2*nv+1:3*nv);

u = C*x;
v = C*y;
w = C*z;
l = (u.^2 + v.^2 + w.^2).^0.5;
inv_l = 1./l;
inv_l0 = diag(L0_1);

if useAbsoluteRestLengths
    inv_l0_abs = max(abs(inv_l0), eps);
    l0_abs = 1./inv_l0_abs;
    q = k0 .* inv_l0_abs .* (l - l0_abs) ./ l;
    en = 0.5*sum(k0 .* inv_l0_abs .* (l - l0_abs).^2);
else
    q = k0 .* (inv_l0 - inv_l);
    l0 = 1./inv_l0;
    en = 0.5*sum(k0 .* inv_l0 .* (l - l0).^2);
end

E = C'*diag(q)*C;
ft = Tf * [E*x; E*y; E*z];

f = en + lambda*norm(du)^2;
grad = ft(nfix+1:3*nv) + 2*lambda*du;
end
