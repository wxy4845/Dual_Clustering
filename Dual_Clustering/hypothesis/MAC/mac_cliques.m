function [cliques,selected_cliques,best_clique] = mac_cliques(matches_ini, srcSeed, tarSeed,grid,ratio)
FCG = build_FCG_MAC(matches_ini, srcSeed, tarSeed,grid,ratio);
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


if ~isempty(selected_cliques)
    sizes = cellfun(@length, selected_cliques);
    [v, idx] = max(sizes);
    if v<3
        best_clique=[];
    else
        best_clique = selected_cliques{idx};  
    end% 只输出这个团
else
    best_clique=[];
end

end