function selected_cliques = node_guided_select(cliques, clique_w, N_nodes)
% N_nodes: 总节点数（对应 filtered_S 的数量）
% 输出: selected_cliques = unique set of cliques after node-guided selection

% 每个节点选择一个最好的 clique
best_clique_for_node = zeros(N_nodes,1);
best_weight = zeros(N_nodes,1);

for cid = 1:length(cliques)
    C = cliques{cid};
    w = clique_w(cid);

    for v = C
        if w > best_weight(v)
            best_weight(v) = w;
            best_clique_for_node(v) = cid;
        end
    end
end

selected_ids = unique(best_clique_for_node(best_clique_for_node > 0));
selected_cliques = cliques(selected_ids);

end

