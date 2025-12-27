function cliques = BK_pivot_all_cliques(adj)
% adj: NxN adjacency matrix (logical or weight>0)

N = size(adj,1);
% Convert to logical adjacency
G = adj > 0;

% Precompute neighbors list
neighbors = cell(N,1);
for i = 1:N
    neighbors{i} = find(G(i,:));
end

R = [];
P = 1:N;
X = [];

cliques = {};
cliques = BK_pivot_recursive(R, P, X, neighbors, cliques);

end
function cliques = BK_pivot_recursive(R, P, X, neighbors, cliques)

if isempty(P) && isempty(X)
    % Found maximal clique
    cliques{end+1} = R;
    return;
end

% --- Choose pivot u from P ¡È X ---
PX = [P, X];
max_intersection = -inf;
pivot = PX(1);

for u = PX
    inter = length(intersect(P, neighbors{u}));
    if inter > max_intersection
        max_intersection = inter;
        pivot = u;
    end
end

% P \ N(u)
piv_neighbors = neighbors{pivot};
PNu = setdiff(P, piv_neighbors);   % iterate these only

for v = PNu
    Nv = neighbors{v};

    % R ¡È {v}
    R_new = [R, v];

    % P ¡É N(v)
    P_new = intersect(P, Nv);

    % X ¡É N(v)
    X_new = intersect(X, Nv);

    % Recursive call
    cliques = BK_pivot_recursive(R_new, P_new, X_new, neighbors, cliques);

    % Move v from P to X
    P = setdiff(P, v);
    X = [X, v];
end

end
