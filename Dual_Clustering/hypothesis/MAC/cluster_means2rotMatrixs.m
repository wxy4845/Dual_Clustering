%%用于将得到的聚类结果转化为旋转矩阵
%unique_labels 所有标签    1，2，3。。。
%labels        与tform相对应的标签结果  
%cluster_means 聚类结果  一个N行1列的cell数组，存储无平移信息的旋转矩阵
%tform         聚合过程得到的变换假设
%{
function [T_means_find]=cluster_means2rotMatrixs(unique_labels,labels,cluster_means,tform)
    T_means_find=cell(length(unique_labels),1);
    for p=1:length(unique_labels)
        idx_meansNeibor=find(labels==p);
        v=[];
        for i=1:length(idx_meansNeibor)
            if ~isempty(tform{idx_meansNeibor(i)})
                v=[v,tform{idx_meansNeibor(i)}(1:3,4)];
                v_res=mean(v, 2);
            else
                v_res=[0,0,0]';
            end
        end
        T_means_find{p}=[cluster_means{p},v_res;0,0,0,1];
    end
end
%}
%{
function [T_means_find,idx_means]=cluster_means2rotMatrixs(unique_labels,labels,min_err,tform)
T_means_find=cell(length(unique_labels),1);
idx_means=zeros(length(unique_labels),1);
    for p=1:length(unique_labels)
        idx_meansNeibor=find(labels==p);
        %min_err=err_v(:,4);
        [~,idx]=min(min_err(idx_meansNeibor));
        min_idx=idx_meansNeibor(idx);
        T_means_find{p}=tform{min_idx};
        idx_means(p)=min_idx;
    end
end
%}
%{
function [T_means_find,idx_means,Err_ou]=cluster_means2rotMatrixs(unique_labels,labels,tform,srcSeed,tarSeed,overlap)
T_means_find=cell(length(unique_labels),1);
idx_means=zeros(length(unique_labels),1);
params.algorithm = 'kdtree';
params.trees = 8;
params.checks = 64;
ovNum = ceil(overlap*length(srcSeed)); 
Err_ou=cell(length(unique_labels),1);
  for p=1:length(unique_labels)
        idx_meansNeibor=find(labels==p);
        Err_ou{p}=Inf(length(idx_meansNeibor),1);
        for m=1:length(idx_meansNeibor)
            t=tform{idx_meansNeibor(m)};
            if isempty(t)
                continue;
            end
            tarEst = t*[srcSeed;ones(1,length(srcSeed))];
            tarEst = tarEst(1:3,:);
            [index,dist_t] = flann_search(tarEst,tarSeed,1,params);
            [~,ind] = sort(dist_t);     
            Err_ou{p}(m) = sum(sum((tarEst(:,index(ind(1:ovNum)))-tarSeed(:,ind(1:ovNum))).^2));
        end
        
        [~,idx]=min(Err_ou{p});
        min_idx=idx_meansNeibor(idx);
        T_means_find{p}=tform{min_idx};
        idx_means(p)=min_idx;
  end
end
%}
function [T_means_find,idx_means,Err_ou] = cluster_means2rotMatrixs(unique_labels,labels,tform,srcSeed,tarSeed,overlap)

    % ---------- FLANN 参数 ----------
    params.algorithm = 'kdtree';
    params.trees = 8;
    params.checks = 64;
    N = length(tform);
    ovNum = ceil(overlap*length(tarSeed));

    % --------------------------------------------------------------
    % Step 1: 判断 labels 是否全部为 -1（DBSCAN 未找到簇）
    % --------------------------------------------------------------
    if all(labels == -1)
        fprintf('[INFO] DBSCAN 未找到任何簇，labels 全为 -1。\n');
        fprintf('[INFO] 启动 fallback：从全部 tform 中选择误差最小的变换。\n');
        [T_means_find,idx_means,Err_ou] = fallback_best_transform(tform,srcSeed,tarSeed,ovNum,params);
        return;
    end

    % --------------------------------------------------------------
    % Step 2: 检查 labels≥0 的簇是否对应有效的 tform
    % --------------------------------------------------------------
    valid_cluster_exists = false;

    for p = 1:length(unique_labels)
        if unique_labels(p) < 0, continue; end   % 忽略噪声标签 -1

        idx_meansNeibor = find(labels == unique_labels(p));
        % 如果该簇至少有一个非空变换，则认为是有效簇
        for m = idx_meansNeibor(:)'
            if ~isempty(tform{m})
                valid_cluster_exists = true;
                break;
            end
        end
        if valid_cluster_exists
            break;
        end
    end

    % 若没有任何簇包含有效变换 → fallback
    if ~valid_cluster_exists
        fprintf('[INFO] DBSCAN 聚类标签存在，但所有簇对应的 tform 都为空。\n');
        fprintf('[INFO] 启动 fallback：从全部 tform 中选择误差最小的变换。\n');
        [T_means_find,idx_means,Err_ou] = fallback_best_transform(tform,srcSeed,tarSeed,ovNum,params);
        return;
    end

    % --------------------------------------------------------------
    % Step 3: 正常模式（至少一个簇有有效变换）
    % --------------------------------------------------------------
    T_means_find = cell(length(unique_labels),1);
    idx_means    = zeros(length(unique_labels),1);
    Err_ou       = cell(length(unique_labels),1);

    for p = 1:length(unique_labels)

        if unique_labels(p) < 0
            T_means_find{p} = [];
            idx_means(p) = -1;
            Err_ou{p} = [];
            continue;
        end

        idx_meansNeibor = find(labels == unique_labels(p));
        Err_ou{p} = inf(length(idx_meansNeibor),1);

        for m = 1:length(idx_meansNeibor)
            t = tform{idx_meansNeibor(m)};
            if isempty(t)
                continue;
            end

            tarEst = t*[srcSeed; ones(1,length(srcSeed))];
            tarEst = tarEst(1:3,:);

            [index,dist_t] = flann_search(tarEst, tarSeed, 1, params);
            [~,ind] = sort(dist_t);

            Err_ou{p}(m) = sum(sum( tarEst(:,index(ind(1:ovNum))) - tarSeed(:,ind(1:ovNum)) ).^2);
        end

        [~,idx] = min(Err_ou{p});
        min_idx = idx_meansNeibor(idx);

        T_means_find{p} = tform{min_idx};
        idx_means(p) = min_idx;
        
        
    end

end


% ==================================================================
% 辅助函数：全局 fallback，返回误差最小的一个假设变换
% ==================================================================
function [T_means_find,idx_means,Err_ou] = fallback_best_transform(tform,srcSeed,tarSeed,ovNum,params)

    N = length(tform);
    Err_all = inf(N,1);

    for i = 1:N
        T = tform{i};
        if isempty(T)
            continue;
        end

        tarEst = T*[srcSeed; ones(1,length(srcSeed))];
        tarEst = tarEst(1:3,:);

        [index,dist_t] = flann_search(tarEst, tarSeed, 1, params);
        [~,ind] = sort(dist_t);

        Err_all(i) = sum(sum( tarEst(:,index(ind(1:ovNum))) - tarSeed(:,ind(1:ovNum)) ).^2);
    end

    [~,best_idx] = min(Err_all);

    T_means_find = { tform{best_idx} };
    idx_means = best_idx;
    Err_ou = { Err_all(best_idx) };
end
