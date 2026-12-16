function [K, l, q, ft] = tangentStiff(x, y, z, C, L0_1, k0, T)
%TANGENTSTIFF Assemble the material and geometric tangent stiffness.

Ct = C';
u = C*x;
v = C*y;
w = C*z;
l = (u.^2 + v.^2 + w.^2).^0.5;
if any(l <= eps)
    error('tangentStiff:ZeroLengthMember', 'The model contains a zero-length member.');
end

inv_l = 1./l;
inv_l0 = diag(L0_1);
q = k0 .* (inv_l0 - inv_l);
temp_u = u ./ l;
temp_v = v ./ l;
temp_w = w ./ l;

D = [Ct .* temp_u'; Ct .* temp_v'; Ct .* temp_w'];
KE = (D .* (k0.*inv_l)') * D';
E = Ct * (q .* C);
K = KE;
for coordinate = 0:2
    indices = coordinate*numel(x) + (1:numel(x));
    K(indices, indices) = K(indices, indices) + E;
end

if nargout > 3
    ft = T * [E*x; E*y; E*z];
end
end
