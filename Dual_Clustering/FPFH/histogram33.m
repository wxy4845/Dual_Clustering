function h = histogram33(alpha, phi, theta)
% 11 个 bins × 3 = 33
edges = linspace(-1, 1, 12);

h = zeros(1, 33);

% alpha, phi ∈ [-1,1]
[~, a_bin] = histc(alpha, edges);
[~, p_bin] = histc(phi,   edges);

% theta ∈ [-pi, pi] → 归一化到 [-1,1]
theta_n = theta / pi;
[~, t_bin] = histc(theta_n, edges);

% 防止 bin=0 的情况
a_bin = max(a_bin,1);
p_bin = max(p_bin,1);
t_bin = max(t_bin,1);

% Indexing
h(a_bin) = h(a_bin) + 1;
h(11 + p_bin) = h(11 + p_bin) + 1;
h(22 + t_bin) = h(22 + t_bin) + 1;
end
