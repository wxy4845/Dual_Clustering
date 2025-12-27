function normals = computeNormal(pts, keypoints, idx,nl_method,radius)
% computeNormal - 计算多个关键点的法向量，并进行符号消歧
%
% 输入：
%   pts       - N×3 矩阵，点云数据
%   keypoints - M×3 矩阵，关键点
%   idx       - M×1 细胞数组，每个 cell 存储邻域点索引
%   radius    - 当前搜索半径
% 输出：
%   normals - M×3 矩阵，每行对应一个关键点的法向量

    numKeypoints = size(keypoints, 1);  % 关键点数量
    normals = zeros(numKeypoints, 3);  % 预分配法向量存储矩阵

    for i = 1:numKeypoints
        % 取出邻域索引
        neighborIdx = idx{i};

        % 如果邻域点太少，则跳过
        if numel(neighborIdx) < 3
            continue;  % 需要至少 3 个点才能计算法向量
        end

        % 取出邻域点
        neighborPts = pts(neighborIdx, :);

        % 计算法向量
        % 计算邻域点质心
        %centroid = mean(neighborPts, 1);
        centroid=keypoints(i,:);
        % 计算协方差矩阵
        C = matrixCompute(neighborPts',centroid',nl_method,radius);
        [U,~,~] = svd(C);

        % 计算特征值和特征向量
        normal = U(:, 3);% 取最小特征值的索引,对应特征向量即为法向量
        

        %消歧
        dotSum = sum((neighborPts - keypoints(i,:)) * normal);
        if dotSum < 0
            normal = -normal;
        end
%{
        % 进行符号消歧，使法向量方向与关键点指向质心的方向一致
        % 计算关键点到质心的向量
        v = keypoints(i, :) - centroid;
        if dot(v, normal) < 0
            normal = -normal;
        end
%}
        % 存储法向量
        normals(i, :) = normal';
    end
end