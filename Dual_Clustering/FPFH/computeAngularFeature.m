function [alpha, phi, theta] = computeAngularFeature(p1, n1, p2, n2)
% 参考 PCL/Open3D 的公式

dp = p2 - p1;
dp_norm = norm(dp);

if dp_norm < 1e-8
    alpha = 0; phi = 0; theta = 0;
    return;
end

u = n1;
v = cross(dp, u);
v = v / norm(v);
w = cross(u, v);

alpha = dot(v, n2);
phi   = dot(u, dp / dp_norm);
theta = atan2(dot(w, n2), dot(u, n2));
end
