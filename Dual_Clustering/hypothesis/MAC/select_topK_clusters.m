function [T_top, idx_top, Err_top,top_clusters] = select_topK_clusters(labels, T_means_find, idx_means, Err_ou, K)
% 从聚类标签 labels 中选出最大的前 K 个簇
% 并返回对应的 T_means_find / idx_means / Err_ou 子集

if nargin < 5
    K = 5; 
end

% 只统计有效标签（>=0）
valid_labels = labels(labels >= 0);
all_clusters = unique(valid_labels);

% 统计每个簇的大小
cluster_sizes = zeros(length(all_clusters),1);
for i = 1:length(all_clusters)
    cluster_sizes(i) = sum(valid_labels == all_clusters(i));
end

% 按簇大小降序排列
[~, order] = sort(cluster_sizes, 'descend');

% 取前 K 个簇
K = min(K, length(all_clusters));
top_clusters = all_clusters(order(1:K));

% 提取结果
T_top   = T_means_find(top_clusters);
idx_top = idx_means(top_clusters);
Err_top = Err_ou(top_clusters);

end
