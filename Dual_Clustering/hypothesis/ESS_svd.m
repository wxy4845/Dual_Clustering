function [T,R,t,filtered_S]=ESS_svd(srcSeed, tarSeed,matches_ini)
% 假设 scores_norm 已由你的谱匹配得到，范围 [0,1]
    %[w_raw,filtered_S]= ESS_Outlier_go(srcSeed, tarSeed, matches_ini,overlap);  % N×1
    [w_raw,filtered_S]= ESS_Outlier_go(srcSeed, tarSeed, matches_ini); 
% 1) 平滑 / 强化（可调）
    p = 1.0;                  % p>1 放大高分，p<1 平滑
    w = w_raw .^ p;

% 2) 保证非零，避免完全被丢弃（数值稳定）
    min_w = 1e-6;
    w = max(w, min_w);

% 3) 归一化（可选）
    %w = w / sum(w);

% 4) 可选阈值化（剔除低可信的匹配）
%{
    th = 0.01;  % 阈值，根据情况调整
    keep = w >= th;
    if sum(keep) < 3
    % 如果阈值太高导致点太少，放宽阈值
        keep = true(size(w));
    % 或者采用 top-K 保留
    end
    w = w(keep);
    x_keep = x(:, keep);
    y_keep = y(:, keep);
%}
% 5) 加权 SVD 求旋转
    x=srcSeed(filtered_S(:,1),:);
    y=tarSeed(filtered_S(:,2),:);
    [ R, t ] = weighted_svd_rotation(y', x', w'); %x,y为3行N列
    T = [R, t; 0,0,0,1];
% 在计算后，检查 H 的条件数
%{
    H = (y - mean(y,2)) .* w' * (x - mean(x,2))';
    if rcond(H) < 1e-12
        warning('H is ill-conditioned; result may be unstable.');
    end
%}
end


function [R, t] = weighted_svd_rotation(x, y, w)
% weighted_svd_rotation
% 求解带权刚体变换 R, t，使得 x ≈ R y + t
%
% 输入：
%   x: 3×N 被配准点
%   y: 3×N 待变换点
%   w: 1×N 或 N×1 的权重向量（非负）
%
% 输出：
%   R: 3×3 旋转矩阵
%   t: 3×1 平移向量
%
% 算法：Weighted Kabsch / Weighted SVD

if size(x,1)~=3 || size(y,1)~=3
    error('x, y must be 3xN');
end
if length(w) ~= size(x,2)
    error('w must have length N');
end

w = w(:)';  % 确保是 1×N 行向量
w = w / sum(w);  % 归一化（可选，但更稳定）

% ========= 1. 加权质心 =========
cx = x * w';   % 3×N  * N×1 = 3×1
cy = y * w';

% ========= 2. 去中心化 =========
X = x - cx;      % 3×N
Y = y - cy;

% 按权重缩放 Y（等价于后面乘 diag(w)）
Yw = Y .* w;    % 每列乘权重

% ========= 3. 加权协方差矩阵 H =========
H = Yw * X';    % 3×3 矩阵

% ========= 4. SVD 求旋转 =========
[U, ~, V] = svd(H);

R = V * U';

% ========= 5. 保证 det(R) = +1 =========
if det(R) < 0
    V(:,3) = -V(:,3);
    R = V * U';
end

% ========= 6. 平移 =========
t = cx - R * cy;

end
%{
function [res_scores,filtered_S] = ESS_Outlier_go(srcSeed, tarSeed, matches_ini,overlap)
    % 参数说明：
    % srcSeed, tarSeed: 源和目标点云关键点坐标 (Nx3)
    % matches_ini: 初始匹配点对索引矩阵 (nx2)
    % srcDesp, tarDesp: 源和目标点云描述符矩阵 (dxN)
    % overlap: 筛选保留的匹配比例 (0 < overlap <= 1)
  
    %% 计算每个对应点对的ω值
    n = size(matches_ini, 1);
    num_keep = round(overlap * n); % 保留的匹配数量
    %% 构建收益矩阵D_p（只有刚性距离的）
    D_p = zeros(n, n);
    for k = 1:n
        for m = 1:n
            if k == m
                D_p(k, m) = 0; % 对角线设为0
                continue;
            end
            a_i = srcSeed(matches_ini(k, 1), :);
            a_l = srcSeed(matches_ini(m, 1), :);
            b_j = tarSeed(matches_ini(k, 2), :);
            b_h = tarSeed(matches_ini(m, 2), :);
            
            d_A = norm(a_i - a_l);
            d_B = norm(b_j - b_h);
            ratio = min(d_A, d_B) / max(d_A, d_B);
            exp_term = exp(-abs(d_A - d_B));
            omega_geom = ratio * exp_term;
            
            %omega_decc = omega(k) * omega(m);
            %D_p(k, m) = omega_decc * omega_geom;
            D_p(k, m) = omega_geom;
        end
    end
    

       %% 基于主特征向量的筛选
        [eig_vec, ~] = eigs(D_p, 1); % 获取主特征向量
        scores = abs(eig_vec);
        scores_norm = normalizeMinMax(scores);
        [~, indices] = sort(scores_norm, 'descend');
        res_scores=scores_norm(indices(1:num_keep));
        filtered_S = matches_ini(indices(1:num_keep), :);

end
%}
