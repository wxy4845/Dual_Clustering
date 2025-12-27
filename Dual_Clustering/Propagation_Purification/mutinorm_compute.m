function [srcNorm, src_treat] = mutinorm_compute(tarData, tarSeed, mr, nl_method)
% 多尺度法向量计算主函数
% 输入:
%   srcData - 源点云(3×N)
%   srcSeed - 种子点(3×M)
%   mr      - 点云分辨率
%   nl_method- 法向量计算方法 ('none','gaussian','inverse')
% 输出:
%   srcNorm - 法向量结果
%   src_treat - 特征值变化量

% 参数默认值处理
if nargin < 4
    nl_method = 'gaussian'; % 默认高斯权重
end

%% 多尺度法向量估计
srcIdx = rangesearch(tarData', tarSeed', 5*3*mr);
M = length(tarSeed);
idx = num2cell((1:M)');

% 第一层粗估计
[s, n] = cellfun(@(x,y) svdCov(x, y, tarData, tarSeed, nl_method, 5*3*mr),...
    srcIdx, idx, 'UniformOutput', false);
n = cell2mat(n);
s = cell2mat(s);

% 逐步细化估计
for k = 4:-1:1
    radius = k*3*mr;
    srcIdx = rangesearch(tarData', tarSeed', radius);
    [sk, nk] = cellfun(@(x,y) svdCov(x, y, tarData, tarSeed, nl_method, radius),...
        srcIdx, idx, 'UniformOutput', false);
    
    n = [n cell2mat(nk)];
    s = [s cell2mat(sk)];
end
n = mat2cell(n,3*ones(M,1),5);
%s = mat2cell(s,3*ones(M,1),5);
s = s';
ds = diff(s);
src_treat = reshape(ds,3*4,[]);
srcNorm = cellfun(@(x)reshape(x,[],1),n','uni',false);
%src_treat = cellfun(@(x)reshape(x,[],1),s','uni',false);
srcNorm = cell2mat(srcNorm);
%src_treat = cell2mat(src_treat);

end
%{
function [srcNorm,src_treat]=mutinorm_compute(srcData,srcSeed,mr)
srcIdx = rangesearch(srcData', srcSeed', 5*3*mr);
M=length(srcSeed);
idx = num2cell((1:M)');
[s, n] = cellfun(@(x, y) svdCov(x, y, srcData, srcSeed), srcIdx, idx, 'UniformOutput', false);
n = cell2mat(n);
s = cell2mat(s);

% 使用逐步减小的半径重复估计法线
for k = 4:-1:2
    srcIdx = rangesearch(srcData', srcSeed', k*3*mr);
    [sk, nk] = cellfun(@(x, y) svdCov(x, y, srcData, srcSeed), srcIdx, idx, 'UniformOutput', false);
    n = [n cell2mat(nk)];
    s = [s cell2mat(sk)];
end

% 复制最后一列法线估计作为初始值
n = [n, n(:, end)];
s = [s, s(:, end)];
% 使用最小半径进行最终法线估计
srcIdx = rangesearch(srcData', srcSeed', 3*mr);
numSeeds = length(srcSeed); % 获取种子点数量

% 遍历所有种子点进行最终验证
for i = 1:numSeeds
    % 提取当前种子点的邻居点
    currentNeighbors = srcData(:, srcIdx{i});
    
    % 计算协方差矩阵（使用自定义矩阵计算函数）
    if ~isempty(srcIdx{i})
        C = matrixCompute(currentNeighbors, srcSeed(:, i));
    else
        C = [];
    end
    
    % 当协方差矩阵有效时进行SVD分解
    if ~isempty(C)
        [U, S, ~] = svdCov(C);
        S = diag(S)/sum(diag(S));
        
        % 提取最小特征值对应特征向量并调整方向
        minEigenVec = U(:, 3);
        vailds=S;
        dotSum = sum((currentNeighbors - srcSeed(:, i)) ,2)'* minEigenVec;
        if dotSum < 0
            validNormal = -minEigenVec;
        else
            validNormal = minEigenVec;
        end
        
        % 替换所有历史估计中的无效值（此处示例替换最终列）
        % 根据实际存储结构调整索引，此处假设最后一列存储最新估计
        n((i-1)*3+1:(i*3), end) = validNormal;
        %s((i-1)*3+1:(i-1)*3+3, end) = vailds;
    end
end
n = mat2cell(n,3*ones(M,1),5);
%s = mat2cell(s,3*ones(M,1),5);
s = s';
ds = diff(s);
src_treat = reshape(ds,3*4,[]);
srcNorm = cellfun(@(x)reshape(x,[],1),n','uni',false);
%src_treat = cellfun(@(x)reshape(x,[],1),s','uni',false);
srcNorm = cell2mat(srcNorm);
%src_treat = cell2mat(src_treat);
end
%}