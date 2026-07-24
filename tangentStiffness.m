function [K, l, q, ft] = tangentStiffness(x, y, z, C, L0_1, k0, T)
%TANGENTSTIFFNESS Assemble tangent stiffness and internal nodal force.
% The vectorized column scaling avoids constructing large diagonal matrices.

k0 = k0(:);
Ct = C';
u = C*x;
v = C*y;
w = C*z;
l = sqrt(u.^2 + v.^2 + w.^2);
invL = 1./l;
invL0 = diag(L0_1);
q = k0.*(invL0 - invL);

% Assemble the material stiffness by scaling member columns directly.
D = [Ct.*(u.*invL)'; Ct.*(v.*invL)'; Ct.*(w.*invL)'];
materialWeight = k0.*invL;
KE = (D.*materialWeight')*D';

% Add geometric stiffness and transform the internal nodal force.
E = Ct*(C.*q);
KG = kron(eye(3), E);
K = KE + KG;
ft = T*[E*x; E*y; E*z];
end
