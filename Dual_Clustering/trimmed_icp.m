function [transformed_srcData,T] = trimmed_icp(srcData, tarData, overlap,mr)
% TRIMMED_ICP 使用trimmed ICP算法计算从源点云到目标点云的刚体变换矩阵
% 输入:
%   srcData - 源点云(3×N矩阵)
%   tarData - 目标点云(3×N矩阵)
%   overlap - 估计的重叠率(0-1之间的值)
% 输出:
%   T - 4×4刚体变换矩阵，将srcData变换到tarData的坐标系
%   rmsE - 每次迭代的RMS误差数组

params.algorithm = 'kdtree';
params.trees = 8;
params.checks = 64;

%% trimmed-icp part
%--------------------------------------------------------------------------
[index, dist] = flann_search(srcData, tarData, 1, params);
[dist, ind] = sort(dist);
ovNum = ceil(overlap*length(dist));
tmp = mean(sum((srcData(:, index(ind(1:ovNum))) - tarData(:, ind(1:ovNum))).^2));
rmsE(1) = sqrt(tmp);

match_srcData = srcData(:, index(ind(1:ovNum)));
match_tarData = tarData(:, ind(1:ovNum));

maxIter = 1000; 
dE = inf; 
iter = 1; 
errThr = 1e-10; 
rmseThr = 1e-8;

% 初始化变换矩阵为单位矩阵
T = eye(4);

while (dE > errThr && iter < maxIter && (isempty(rmsE) || rmsE(iter) > rmseThr))
    % 估计当前匹配点对之间的变换
    [delta_T, ~] = estimateRigidTransform(match_tarData, match_srcData);
    
    % 更新累积变换
    T = delta_T * T;
    
    % 应用当前累积变换到源点云
    tarEst = T * [srcData; ones(1, length(srcData))];
    tarEst = tarEst(1:3, :);      

    iter = iter + 1;

    [index, dist] = flann_search(tarEst, tarData, 1, params);
    [~, ind] = sort(dist);
    
    % 计算新的误差
    tmp = sum(sum((tarEst(:, index(:, ind(1:ovNum))) - tarData(:, ind(1:ovNum))).^2));
    %tmp =Huber(tarEst(:,index(ind(1:ovNum))),tarData(:,ind(1:ovNum)),5*mr);
    rmsE(iter) = sqrt(tmp);
    
    % 选取匹配点
    match_srcData = tarEst(:, index(:, ind(1:ovNum)));
    match_tarData = tarData(:, ind(1:ovNum));
    
    % 计算误差变化量
    if iter > 1
        dE = abs(rmsE(iter - 1) - rmsE(iter));
    end
    
    % 终止检查
    if dE <= errThr
        disp(['算法收敛（误差变化 dE = ' num2str(dE) ' <= ' num2str(errThr) '）']);
        break;
    elseif iter >= maxIter
        disp(['达到最大迭代次数（iter = ' num2str(iter) '）']);
        break;
    elseif rmsE(iter) <= rmseThr
        disp(['达到 RMSE 误差阈值（rmsE(iter) = ' num2str(rmsE(iter)) ' <= ' num2str(rmseThr) '）']);
        break;
    end
    
end
transformed_srcData = T * [srcData; ones(1, size(srcData, 2))];
transformed_srcData = transformed_srcData(1:3, :);
end
