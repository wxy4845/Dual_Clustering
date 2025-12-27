function fpfh = computeFPFH(keypoints,points,key_normals, normals, radius)
% points : Nx3 点云
% normals: Nx3 法向量（已归一化）
% radius : 邻域半径
% fpfh   : Nx33 FPFH 特征（每行一个点的描述符）

N = size(keypoints, 1);
fpfh = zeros(N, 33);

% 构建 KDTree
Mdl = KDTreeSearcher(points);
Mdl2=KDTreeSearcher(keypoints);

% SPFH feature for each point (33 dims)
SPFH = zeros(N, 33);

for i = 1:N
    % 搜索邻域点
    idx = rangesearch(Mdl, keypoints(i,:), radius);
    idx = idx{1}';
    
    if isempty(idx)
        continue;
    end

    spfh_hist = zeros(1, 33);
    
    for j = 1:length(idx)
        if norm(keypoints(i,:)-points(idx(j),:))<1e-8
            continue;
        end
        % Compute angular features (alpha, phi, theta)
        [alpha, phi, theta] = computeAngularFeature( ...
            keypoints(i,:), key_normals(i,:), ...
            points(idx(j),:), normals(idx(j),:) );
        
        % 将角度分桶
        h = histogram33(alpha, phi, theta);
        
        spfh_hist = spfh_hist + h;
    end
    
    % 归一化
    spfh_hist = spfh_hist / max(1, sum(spfh_hist));
    SPFH(i,:) = spfh_hist;
end

%% ------ FPFH 聚合 ------
for i = 1:N
    idx = rangesearch(Mdl2, keypoints(i,:), radius);
    idx = idx{1}';
   
    if isempty(idx)
        fpfh(i,:) = SPFH(i,:);
        continue;
    end
    j_idx=[];
    for j=1:length(idx)       
        if norm(keypoints(i,:)-keypoints(idx(j),:))<1e-8
            j_idx=[j_idx,j];
        end
    end
    idx(j_idx)=[];
    weights = 1 ./ vecnorm(keypoints(idx,:) - keypoints(i,:), 2, 2);

    fpfh(i,:) = SPFH(i,:) + sum(SPFH(idx,:) .* weights, 1) / sum(weights);
end

end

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

%{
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
%}
function h = histogram33(alpha, phi, theta)

edges = linspace(-1,1,12);
h = zeros(1,33);

a_bin = discretize(alpha, edges);
p_bin = discretize(phi, edges);
t_bin = discretize(theta/pi, edges);

a_bin = max(a_bin,1);
p_bin = max(p_bin,1);
t_bin = max(t_bin,1);

h(a_bin)          = h(a_bin)          + 1;
h(11 + p_bin)     = h(11 + p_bin)     + 1;
h(22 + t_bin)     = h(22 + t_bin)     + 1;

% normalization (important)
h = h / (sum(h) + eps);

end
