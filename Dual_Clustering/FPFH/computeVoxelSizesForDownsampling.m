function voxelSizes = computeVoxelSizesForDownsampling(pts)
%COMPUTEVOXELSIZESFORDOWNSAMPLING 为下采样计算体素网格边长
%
% 输入:
%   avgSpacing - 点云的平均点间距
%
% 输出:
%   voxelSizes - 一个数组，表示从 avgSpacing 的 1 倍到 10 倍的体素大小
    [avgSpacing] = computeMeshResolutionKNN(pts);
    
    if ~isscalar(avgSpacing) || avgSpacing <= 0
        error('avgSpacing 必须是一个正数');
    end

    % 建议的下采样尺度比例，从 1 到 10 倍
    downsampleScales = 1.0:1.0:15.0;

    % 实际体素大小
    voxelSizes = avgSpacing * downsampleScales;
end
