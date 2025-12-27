%% ========== 封装后的描述符匹配函数 ==========
function [matches_ini,srcIdx] = descriptorMatching(srcDesp, tarDesp, dis, params)
    % 输入:
    %   srcDesp/tarDesp: 源/目标描述符矩阵 (每列为一个关键点的描述符)
    %   dis: 匹配方法 (0=kdtree, 1=欧式线性搜索, 2=卡方线性搜索)
    %   params: flann_search参数（仅dis=0时需要）
    % 输出:
    %   matches_ini: 初始匹配矩阵 [src_idx, tar_idx]
    
    switch dis
        case 0
            %% 方法0: kdtree搜索 (FLANN)
            params.algorithm = 'kdtree';
            params.trees = 8;
            params.checks = 64;
            [srcIdx, ~] = flann_search(srcDesp, tarDesp, 1, params);
            matches_ini = [srcIdx', (1:length(srcIdx))'];
            
        case 1
            %% 方法1: 欧式距离线性搜索
            % 转置为行向量（每行为一个描述符）
            srcDesp = srcDesp';
            tarDesp = tarDesp';
            % 计算全矩阵距离并找最近邻
            distances = pdist2(srcDesp, tarDesp, 'euclidean');
            [~, srcIdx] = min(distances, [], 1);
            matches_ini = [srcIdx', (1:length(srcIdx))'];
            
        case 2
            %% 方法2: 卡方距离线性搜索
            % 转置为行向量（适配chiSquareMatch输入）
            [srcIdx, kf_dist] = chiSquareMatch(srcDesp', tarDesp');
            matches_ini = [srcIdx, (1:length(srcIdx))'];
            
        otherwise
            error('dis参数无效，可选值: 0,1,2');
    end
end


