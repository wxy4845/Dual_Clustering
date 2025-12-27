function [T_means_find,idx_means,Err_ou,T_top, idx_top, Err_top,T]=tform_cluster(tform,angle,num,srcSeed,tarSeed,overlap,srcData,tarData)
RotMs=cell(length(tform),1);
for i=1:length(tform)
    if ~isempty(tform{i})
        RotMs{i}=tform{i}(1:3,1:3);
    else
        RotMs{i}=tform{i}; 
    end
end
N = numel(RotMs);
Q = zeros(N,4);
for i=1:N
    if isempty(RotMs{i})
        Q(i,:)=[1,0,0,0];
    else
        Q(i,:) = rotm2quat(RotMs{i}); % MATLAB uses [w x y z] or [w x y z]? actually rotm2quat returns [w x y z]
    % be careful: rotm2quat returns 1x4 with scalar first
    end
end
for i=1:N
    if Q(i,1) < 0
        Q(i,:) = -Q(i,:);
    end
end
D = zeros(N,N);
for i=1:N
    for j=i+1:N
        dotp = abs(dot(Q(i,:), Q(j,:))); % abs to handle antipodal
        dotp = min(max(dotp,-1),1);
        ang = 2 * acos(dotp); % radians
        D(i,j) = ang; D(j,i) = ang;
    end
end

% DBSCAN (Matlab has dbscan in Statistics Toolbox)
tic;
eps_rad = deg2rad(angle); % e.g. 6 degrees
labels = my_dbscan(D, eps_rad,num);
% For each cluster compute mean rotation (Karcher)
unique_labels = unique(labels(labels>=0));
%{
cluster_means = cell(numel(unique_labels),1);
for k=1:numel(unique_labels)
    idx = find(labels==unique_labels(k));
    Rs = cat(3, RotMs{idx});
    if isempty(Rs)
       cluster_means{k}=eye(3) ;
       continue;
    end
    cluster_means{k} = mean_rotation_so3(Rs);
end

[~, score, ~] = pca(Q);
% score 为降成 3 维后的点
Q3 = score(:, 1:3);
figure;
scatter3(Q3(:,1), Q3(:,2), Q3(:,3), 25, labels, 'filled');
xlabel('PC1'); ylabel('PC2'); zlabel('PC3');
title('Quaternion PCA Visualization of Rotations');
grid on; axis equal; hold on;
%}
[T_means_find,idx_means,Err_ou]=cluster_means2rotMatrixs(unique_labels,labels,tform,srcSeed,tarSeed,overlap);
[T_top, idx_top, Err_top,all_clusters] = select_topK_clusters(labels, T_means_find, idx_means, Err_ou, 5);
time=toc;
disp("time:"+time);
cluster_means = cell(numel(all_clusters),1);
figure;
[~, score, ~] = pca(Q);
Q3 = score(:, 1:3);
scatter3(Q3(:,1), Q3(:,2), Q3(:,3), 10,[0.7 0.7 0.8], 'filled');
grid on; axis equal; hold on;
for k=1:numel(all_clusters)
    idx = find(labels==all_clusters(k));
    Rs = cat(3, RotMs{idx});
    Q3_c = score(idx, 1:3);
    scatter3(Q3_c(:,1), Q3_c(:,2), Q3_c(:,3), 30, 'p', 'filled');
    xlabel('PC1'); ylabel('PC2'); zlabel('PC3');
    title('Quaternion PCA Visualization of Rotations');
    if isempty(Rs)
       cluster_means{k}=eye(3) ;
       continue;
    end
    cluster_means{k} = mean_rotation_so3(Rs);
end
T=show_cluster_means(T_top,srcData,tarData);

end



% 画各 cluster 的中心
%{
for k = unique(labels)'
    if k < 0, continue; end
    C = Q3(labels==k,:);
    mu = mean(C,1);
    scatter3(mu(1),mu(2),mu(3),120,'kp','filled');
end
%}
