function [avgSpacing] = computeMeshResolutionKNN(pts)
% computePointCloudResolution - 计算点云的平均点间距（分辨率）
%
% 输入:
%   pts - Nx3 点云数据
%
% 输出:
%   avgSpacing  - 点云整体平均点间距（resolution）
%   spacingList - 每个点到最近邻的距离（N x 1）

    % K 最近邻搜索，找最近的一个邻居（不包括自身）
    k = 2;  % 第1个最近的是自己，第2个才是最近邻
    
    % 使用knnsearch找最近邻
    [~, dists] = knnsearch(pts, pts, 'K', k);
    
    % 获取第2列（第2个邻居）的距离
    nearestNeighborDistances = dists(:, 2);
    
    % 平均距离作为点云分辨率
    avgSpacing = mean(nearestNeighborDistances);
    
    % 返回详细列表
    spacingList = nearestNeighborDistances;
    
end
