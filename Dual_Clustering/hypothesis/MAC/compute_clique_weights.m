function clique_w = compute_clique_weights(cliques, SCG)

numC = length(cliques);
clique_w = zeros(numC,1);

for k = 1:numC
    C = cliques{k};
    subgraph = SCG(C, C);
    clique_w(k) = sum(subgraph(:));   % sum of all edges
end

end
