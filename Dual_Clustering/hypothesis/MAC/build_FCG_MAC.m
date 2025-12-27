function FCG = build_FCG_MAC(filtered_S, srcSeed, tarSeed, inlier_th, weight_th)

if nargin < 5
    weight_th = 0.99; % MAC 使用 0.99 将弱边去掉
end

N = size(filtered_S, 1);

% 取出对应的点坐标
src_idx = filtered_S(:,1);
tgt_idx = filtered_S(:,2);

% 自动处理 Nx3 或 3xN 格式
if size(srcSeed,1)==3
    src_pts = srcSeed(:, src_idx)';   % N×3
else
    src_pts = srcSeed(src_idx, :);    % N×3
end

if size(tarSeed,1)==3
    tgt_pts = tarSeed(:, tgt_idx)';   % N×3
else
    tgt_pts = tarSeed(tgt_idx, :);    % N×3
end

% ------- 计算 NxN 欧式距离矩阵 -------
src_dist = squareform(pdist(src_pts));   % 距离矩阵 N×N
tgt_dist = squareform(pdist(tgt_pts));   % 距离矩阵 N×N

% ------- 计算 cross distance -------
cross_dis = abs(src_dist - tgt_dist);

% ------- 计算 FCG 权重矩阵 -------
FCG = max(0, 1 - (cross_dis.^2) / (inlier_th^2));

% ------- 仅保留强一致性 -------
FCG(FCG < weight_th) = 0;

% 对角线为0
FCG(1:N+1:end) = 0;

end
