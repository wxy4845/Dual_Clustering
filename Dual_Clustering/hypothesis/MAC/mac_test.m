%%需要的参数：tarSeed的重叠率overlap，mr，params
% 1) 构建一阶图
function [T_method,T_method_err]=mac_test(matches_ini, srcSeed, tarSeed,mr,params,overlap,method)
FCG = build_FCG_MAC(matches_ini, srcSeed, tarSeed, 5*mr,0.95);
%FCG,SCG,cliques,clique_w,selected_cliques,tform,stats_cell,clique_num,idx_min_array,
% 2) 二阶图
SCG = build_SCG_MAC(FCG);
%可视化一阶图二阶图
%visualize_FCG_SCG(FCG, SCG, matches_ini);

% 3) 最大团搜索
cliques = BK_pivot_all_cliques(SCG > 0);

% 4) 每个 clique 计算权重
clique_w = compute_clique_weights(cliques, SCG);

% 5) Node-guided Selection
N = size(matches_ini,1); 
selected_cliques = node_guided_select(cliques, clique_w, N);
    
disp("selected_cliques 数量 = " + length(selected_cliques));

T_method_err=zeros(1,3);
T_method=cell(1,3);
if isempty(selected_cliques)
    T_method=[];
    T_method_err=[];
else
% 6) 计算每个最大团的假设变换
    tform=cell(length(selected_cliques),1);
    stats_cell=cell(length(selected_cliques),1);
    clique_num=zeros(length(selected_cliques),1);
    for i=1:length(selected_cliques)
        clique_inds=selected_cliques{i};
        [T, stats,num] = estimate_transform_from_clique(params,ceil(overlap*length(tarSeed)),mr,clique_inds, matches_ini, srcSeed, tarSeed,method);
        tform{i}=T;
        stats_cell{i}=stats;
        clique_num(i)=num;
    end

    switch method
        case 'loc'
    % 7) 计算误差最小的最大团
        idx_min_array=zeros(length(selected_cliques),3);%第一列是rmse，第二列是mae，第三列是huber
        for i=1:length(selected_cliques)
            idx_min_array(i,1)=stats_cell{i}.rmse;
            idx_min_array(i,2)=stats_cell{i}.mae;
            idx_min_array(i,3)=stats_cell{i}.huber;

        end
        %%计算当前最大团范围内对应关系的假设变换的误差
         [T_method_err(1,1),rmse_idx]=min(idx_min_array(:,1));   
         [T_method_err(1,2),mae_idx]=min(idx_min_array(:,2)); 
         [T_method_err(1,3),huber_idx]=min(idx_min_array(:,3));  
         T_method{1}=tform{rmse_idx}; 
         T_method{2}=tform{mae_idx};
         T_method{3}=tform{huber_idx};

        case 'all'
        idx_min_array=zeros(length(selected_cliques),2);%第一列是rmse，第二列是mae，第三列是huber
        for i=1:length(selected_cliques)
            idx_min_array(i,1)=stats_cell{i}.Err_ou;
            idx_min_array(i,2)=stats_cell{i}.Err_Huber;
        end
         %计算全局范围下假设变换的误差
         [T_method_err(1,1),Err_ou_idx]=min(idx_min_array(:,1));   
         [T_method_err(1,2),Err_Huber_idx]=min(idx_min_array(:,2)); 
         T_method{1}=tform{Err_ou_idx}; 
         T_method{2}=tform{Err_Huber_idx};
    end


     %{
     tarEst = T*[srcData;ones(1,length(srcData))];
     tarEst = tarEst(1:3,:);
     figure;
     pcshow(tarData','g');
     hold on;
     %pcshow(trans_p,'r');
     pcshow(tarEst','r');
    %}
end

