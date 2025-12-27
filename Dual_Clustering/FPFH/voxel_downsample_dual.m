function [centroid_points, nearest_points] = voxel_downsample_dual(ptCloud, voxel_size)
    % 获取点云坐标
    points = ptCloud.Location;
    
    % 计算每个点所属的体素索引
    voxel_indices = floor(points / voxel_size);
    
    % 获取唯一体素索引和分组信息
    [unique_voxels, ~, voxel_group] = unique(voxel_indices, 'rows', 'stable');
    num_voxels = size(unique_voxels, 1);
    
    % 预分配输出矩阵
    centroid_points = zeros(num_voxels, 3);
    nearest_points = zeros(num_voxels, 3);
    
    % 处理每个体素
    for i = 1:num_voxels
        % 获取当前体素内的所有点
        mask = (voxel_group == i);
        voxel_points = points(mask, :);
        
        % 计算体素质心（可能不是原始点）
        centroid = mean(voxel_points, 1);
        centroid_points(i, :) = centroid;
        
        % 找到距离质心最近的实际点
        distances = vecnorm(voxel_points - centroid, 2, 2);
        [~, min_idx] = min(distances);
        nearest_points(i, :) = voxel_points(min_idx, :);
        
  
    end
end