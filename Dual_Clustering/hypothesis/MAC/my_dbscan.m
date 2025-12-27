function labels = my_dbscan(D, eps, minPts)
% D: NxN distance matrix（弧度或任意距离）
% eps: radius
% minPts: minimum neighbors
%
% output:
%   labels: Nx1 cluster ids, -1 = noise

N = size(D,1);
labels = -1 * ones(N,1);   % -1 means noise
visited = false(N,1);
clusterId = 0;

for i = 1:N
    if visited(i)
        continue;
    end
    
    visited(i) = true;
    
    % neighbors of i
    neighbors = find(D(i,:) <= eps).';
    
    if numel(neighbors) < minPts
        % mark as noise (stay -1)
        continue;
    end
    
    % start a new cluster
    clusterId = clusterId + 1;
    labels(i) = clusterId;
    
    % expand cluster
    seedSet = neighbors;
    idx = 1;
    while idx <= numel(seedSet)
        j = seedSet(idx);
        
        if ~visited(j)
            visited(j) = true;
            j_neighbors = find(D(j,:) <= eps).';
            if numel(j_neighbors) >= minPts
                seedSet = unique([seedSet; j_neighbors(:)]);
            end
        end
        
        if labels(j) == -1
            labels(j) = clusterId;
        end
        
        idx = idx + 1;
    end
end

end
