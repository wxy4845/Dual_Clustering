function [T_means_find,idx_means,Err_ou,T_top, idx_top, Err_top,T_final]=Dual_Clustering(filename1,filename2,overlap,angle,num,scale,trans)
params.algorithm = 'kdtree';
params.trees = 8;
params.checks = 64;                
srcCloud=pcread(filename1);
tarCloud=pcread(filename2);
srcData = srcCloud.Location';
tarData = tarCloud.Location';

switch scale
    case 'big'
    %% first downsampling
    voxelSizes_s = computeVoxelSizesForDownsampling(srcData');
    voxelSizes_t = computeVoxelSizesForDownsampling(tarData');
    voxelSizes=(voxelSizes_s+voxelSizes_t)/2;
    mr=voxelSizes(1);
    Rho=5*mr;
    srcCloudDown = pcdownsample(srcCloud, 'gridAverage', double(Rho));
    tarCloudDown = pcdownsample(tarCloud, 'gridAverage', double(Rho));
    srcData = srcCloudDown.Location';
    tarData = tarCloudDown.Location';
    %% second downsampling
    voxelSizes_s = computeVoxelSizesForDownsampling(srcData');
    voxelSizes_t = computeVoxelSizesForDownsampling(tarData');
    voxelSizes=(voxelSizes_s+voxelSizes_t)/2;
    mr1=voxelSizes(1);
    [~, srcSeed] = voxel_downsample_dual(pointCloud(srcData'), double(5*mr1));
    [~, tarSeed] = voxel_downsample_dual(pointCloud(tarData'), double(5*mr1));
    gridStep=5*mr1;
    nl_method='none';
    case 'small'
    voxelSizes_s = computeVoxelSizesForDownsampling(srcData');
    voxelSizes_t = computeVoxelSizesForDownsampling(tarData');
    voxelSizes=(voxelSizes_s+voxelSizes_t)/2;
    mr1=voxelSizes(1);
    [~, srcSeed] = voxel_downsample_dual(pointCloud(srcData'), double(5*mr1));
    [~, tarSeed] = voxel_downsample_dual(pointCloud(tarData'), double(5*mr1));
    gridStep=5*mr1;
    nl_method='gaussian';
end
%% compute descriptors and keypoints
srcSeed=srcSeed';
tarSeed=tarSeed';
[srcNorm,~]=mutinorm_compute(srcData,srcSeed,mr1,'gaussian');
[tarNorm,~]=mutinorm_compute(tarData,tarSeed,mr1,'gaussian');
fprintf('srcNorm and tarNorm.\n');
rad=7;
radius=7*mr1;
%源点云的描述符计算
srckeypoints=srcSeed';
srcpoints=srcData';
Mdl = KDTreeSearcher(srcpoints);
[srcall_idx_neighbors, ~] = rangesearch(Mdl, srcpoints,rad * mr1);
normals_src = computeNormal(srcpoints, srcpoints, srcall_idx_neighbors,nl_method,rad*mr1);
[srckey_idx_neighbors, ~] = rangesearch(Mdl, srckeypoints, rad* mr1);
keynormals_src = computeNormal(srcpoints, srckeypoints, srckey_idx_neighbors,nl_method,rad*mr1);
src_fpfh = computeFPFH(srckeypoints,srcpoints,keynormals_src, normals_src, radius);
%目标点云的描述符计算
tarkeypoints=tarSeed';
tarpoints=tarData';
Mdl2 = KDTreeSearcher(tarpoints);
[tarall_idx_neighbors, ~] = rangesearch(Mdl2, tarpoints, rad * mr1);
normals_tar = computeNormal(tarpoints, tarpoints, tarall_idx_neighbors,nl_method,rad*mr1);
[tarkey_idx_neighbors, ~] = rangesearch(Mdl2, tarkeypoints, rad * mr1);
keynormals_tar = computeNormal(tarpoints, tarkeypoints, tarkey_idx_neighbors,nl_method,rad*mr1);
tar_fpfh = computeFPFH(tarkeypoints,tarpoints,keynormals_tar, normals_tar, radius);
srcDesp=src_fpfh';
tarDesp=tar_fpfh';
%}
[matches_ini,~] = descriptorMatching(srcDesp, tarDesp, 1,params);
[filtered_S] = ESS_dual_method(srcSeed', tarSeed',matches_ini,'sort',0.5);
dist = vecnorm(src_fpfh(filtered_S(:,1),:) - tar_fpfh(filtered_S(:,2),:), 2, 2);
distThr = max(dist);   

%% 聚合过程
M = size(srcSeed,2);
N=length(filtered_S); 
tform = cell(1,N); 
thetaThr =8; %角度阈值
matches_cell=cell(length(filtered_S),1);
filtered_S_2=cell(length(filtered_S),1);
for n = 1:N       %筛选长度
    seed = srcSeed(:,filtered_S(n,1));
    seedNorm = srcNorm(:,filtered_S(n,1));
    %seed = srcSeed(:,seedIdx(1,n));
    %seedNorm = srcNorm(:,seedIdx(1,n));
    % source point cloud
    d = bsxfun(@minus,srcSeed,seed);  %源点云的点间长度
    d = sqrt(sum(d.^2,1)); % distance
    inProd = bsxfun(@times,srcNorm,seedNorm);
    inProd = inProd(1:3:end,:) + inProd(2:3:end,:) + inProd(3:3:end,:);
    theta = real(acosd(inProd));  % inner product

    % target point cloud
    r = bsxfun(@minus,tarSeed,tarSeed(:,filtered_S(n,2)));
    %r = bsxfun(@minus,tarSeed,tarSeed(:,n));
    r = sqrt(sum(r.^2,1)); % 目标点云的点间长度
    inProd = bsxfun(@times,tarNorm,tarNorm(:,filtered_S(n,2)));
    %inProd = bsxfun(@times,tarNorm,tarNorm(:,n));
    inProd = inProd(1:3:end,:) + inProd(2:3:end,:) + inProd(3:3:end,:);
    alpha = real(acosd(inProd));  % inner product   

    IDX = rangesearch(r',d',gridStep/2,'distance','cityblock');%结果与源点云长度对齐
    
    %matches = [seedIdx(n) n];
    matches=filtered_S(n,:);     %[src,tar]
    for m = [1:filtered_S(n,1)-1  filtered_S(n,1)+1:M] %M是srcSeed的长度       
        idx = IDX{m};%find(abs(r-d(m))<gridStep/2);%idx就是那个环儿在srcData的索引
        if(isempty(idx))
            continue;
        end
        dTheta = bsxfun(@minus,alpha(:,idx),theta(:,m));
        dTheta = abs(dTheta);
        Tab = dTheta<thetaThr;
        Tab = sum(Tab,1);
        if(all(Tab<size(theta,1)))
            continue;
        end
        sim = mean(dTheta,1);
        sim(Tab<size(theta,1)) = inf;
        [minSim,ol] = min(sim);
        R = vecnorm(srcDesp(:,m)-tarDesp(:,idx(ol)));%计算两个描述符之间的欧式距离
        if(minSim<thetaThr && R<=distThr)
            matches = [matches; m idx(ol)];
        end
    end
        matches_cell{n}=matches;
        [filtered_S_2{n}]=ESS_dual_method(srcSeed',tarSeed',matches,'weight',0.5);
end


%% ESS_svd方法
switch trans
    case 'Ess_svd'
    F=length(matches_cell);
    filtered_S_cell=cell(F,1);
    tic;
    for k=1:F
        %matches=matches_cell{k};
        matches=filtered_S_2{k};
        if(size(matches,1)>10)
            [T,~,~,filtered_S_cell{k}]=ESS_svd(srcSeed', tarSeed',matches);
            tform{k}=T;
        end
    end
    time=toc;
    disp("所用时间为："+time);

    case 'mac'
    %使用mac
    tic;
    for i=1:length(matches_cell)
        disp("开始 " + i);
        matches=filtered_S_2{i};
        [~,~,best_clique] = mac_cliques(matches,srcSeed, tarSeed,5*mr1,0.97);
        if ~isempty(best_clique)
            matches_i=matches(best_clique,:);
            match_srcSeed=srcSeed(:,matches_i(:,1));
            match_tarSeed=tarSeed(:,matches_i(:,2));
            [T, ~] = estimateRigidTransform(match_tarSeed, match_srcSeed);
            tform{i} = T;
        end
    end
    time=toc;
    disp("所用时间为："+time);
end

% 进行聚类并使用trimmed_icp进行微调
[T_means_find,idx_means,Err_ou,T_top, idx_top, Err_top,T_selected]=tform_cluster(tform,angle,num,srcSeed,tarSeed,overlap,srcData,tarData);
tarEst = T_selected*[srcSeed;ones(1,length(srcSeed))];
tarEst = tarEst(1:3,:);
[~,T_sec] = trimmed_icp(tarEst, tarSeed, overlap,mr1);
T_final=T_sec*T_selected;


% 配准结果可视化
figure;
srcCloud=pcread(filename1);
tarCloud=pcread(filename2);
srcData = srcCloud.Location';
tarData = tarCloud.Location';
tarEst = T_final*[srcData;ones(1,length(srcData))];
tarEst = tarEst(1:3,:);
pcshow(tarEst','r');
hold on;
pcshow(tarData','g');
hold on;
axis off;
grid off;
end





%}
