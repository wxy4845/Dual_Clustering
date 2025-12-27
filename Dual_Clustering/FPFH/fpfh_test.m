filename1='chicken_view1.ply';
filename2='chicken_view5.ply';
filename1='bun090.ply';
filename2='bun180.ply';
filename1='happyBackRight_0.ply';
filename2='happyBackRight_48.ply';
filename1='parasaurolophus_view1.ply';
filename2='parasaurolophus_view3.ply';
filename1='cloud_bin_10.ply';
filename2='cloud_bin_11.ply';
params.algorithm = 'kdtree';
params.trees = 8;
params.checks = 64;                
srcCloud=pcread(filename1);
srcData = srcCloud.Location';
tarCloud=pcread(filename2);
tarData = tarCloud.Location';
voxelSizes_s = computeVoxelSizesForDownsampling(srcData');
voxelSizes_t = computeVoxelSizesForDownsampling(tarData');
voxelSizes=(voxelSizes_s+voxelSizes_t)/2;
mr=voxelSizes(1);
overlap=0.51;
Rho=5*mr;
gridStep=5*mr;
nl_method='none';
method=0;
dis=2;

%% compute descriptors and keypoints
[~, srcSeed] = voxel_downsample_dual(srcCloud, double(Rho));
[~, tarSeed] = voxel_downsample_dual(tarCloud, double(Rho));
srcSeed=srcSeed';
tarSeed=tarSeed';
%局部几何描述符计算
[srcDesp,tarDesp,srcNorm,tarNorm,srcSeed,tarSeed]=eigreg_Des(srcCloud,tarCloud,srcData,tarData,gridStep,Rho);

[srcNorm,~]=mutinorm_compute(srcData,srcSeed,mr,'gaussian');
[tarNorm,~]=mutinorm_compute(tarData,tarSeed,mr,'gaussian');
fprintf('srcNorm and tarNorm.\n');
rad=7;
radius=7*mr;
%源点云的描述符计算
srckeypoints=srcSeed';
srcpoints=srcData';
Mdl = KDTreeSearcher(srcpoints);
[srcall_idx_neighbors, ~] = rangesearch(Mdl, srcpoints,rad * mr);
normals_src = computeNormal(srcpoints, srcpoints, srcall_idx_neighbors,nl_method,rad*mr);
[srckey_idx_neighbors, ~] = rangesearch(Mdl, srckeypoints, rad* mr);
keynormals_src = computeNormal(srcpoints, srckeypoints, srckey_idx_neighbors,nl_method,rad*mr);
src_fpfh = computeFPFH(srckeypoints,srcpoints,keynormals_src, normals_src, radius);
%目标点云的描述符计算
tarkeypoints=tarSeed';
tarpoints=tarData';
Mdl2 = KDTreeSearcher(tarpoints);
[tarall_idx_neighbors, ~] = rangesearch(Mdl2, tarpoints, rad * mr);
normals_tar = computeNormal(tarpoints, tarpoints, tarall_idx_neighbors,nl_method,rad*mr);
[tarkey_idx_neighbors, ~] = rangesearch(Mdl2, tarkeypoints, rad * mr);
keynormals_tar = computeNormal(tarpoints, tarkeypoints, tarkey_idx_neighbors,nl_method,rad*mr);
tar_fpfh = computeFPFH(tarkeypoints,tarpoints,keynormals_tar, normals_tar, radius);
srcDesp=src_fpfh';
tarDesp=tar_fpfh';
[matches_ini,srcIdx] = descriptorMatching(srcDesp, tarDesp, 1,params);
%srcDesp=src_fpfh';
%tarDesp=tar_fpfh';
%% Consensus Set Filtering Model
%{
[idx, dist] = knnsearch(srcDesp',tarDesp', 'K', 2);%idx中第一列是tarSeed索引
ratio = dist(:,1) ./ dist(:,2);
mask = ratio < 0.85;
filtered_S = [idx(mask,1),find(mask)];%第一列是源点云
tarIDX=zeros(size(size(tarDesp,2),1));
for i=1:size(tarDesp,2)
    tarIDX(i,1)=i;
end
matches_ini=[idx(:,1),tarIDX];
%}

[filtered_S] = ESS_dual_method(srcSeed', tarSeed',matches_ini,'sort',0.5);
%{
%局部几何描述符
dist = vecnorm(srcDesp(:,filtered_S(:,1)) - tarDesp(:,filtered_S(:,2)), 2, 2);
distThr = max(dist);  
%}
%filtered_S=matches_ini;
dist = vecnorm(src_fpfh(filtered_S(:,1),:) - tar_fpfh(filtered_S(:,2),:), 2, 2);
%dist = vecnorm(src_fpfh(matches_ini (:,1),:) - tar_fpfh(matches_ini (:,2),:), 2, 2);
distThr = max(dist);   

%% 聚合过程
M = size(srcSeed,2);
%D = size(tarSeed,2);
N=length(filtered_S);
%seedIdx = srcidx_t2s; 
seedIdx = srcIdx; 
Err_Huber = inf(N,1);
Err_ou = inf(N,1);
Err_trun = inf(N,1);
tform = cell(1,N); 
ovNum = ceil(overlap*N); 
%distThr = 2; %描述符欧式距离阈值
%distThr = 8;%卡方距离阈值
thetaThr =8; %角度阈值
threshold = 2*mr;%对应传播得到的匹配点对的筛选所用阈值,ransac之后两点之间的距离阈值设置
corr_num=zeros(length(filtered_S),1);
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
        %[~, R] = chiSquareMatch(srcDesp(:,m)', tarDesp(:,idx(ol))');
        if(minSim<thetaThr && R<=distThr)
            matches = [matches; m idx(ol)];
        end
    end
        matches_cell{n}=matches;
       % [~,filtered_S_2{n}] = ESS_Outlier_go(srcSeed', tarSeed', matches,0.5);
        [filtered_S_2{n}]=ESS_dual_method(srcSeed',tarSeed',matches,'weight',0.5);
end
%% 直接svd
tic;
%tform_before= cell(1,length(filtered_S_2)); 
%tform_after= cell(1,length(filtered_S_2)); 
for i=1:length(filtered_S_2)
    if size(matches_cell{i},1)>2
            matches_i=filtered_S_2{i};
            %matches_i=matches_cell{i};
            match_srcSeed=srcSeed(:,matches_i(:,1));
            match_tarSeed=tarSeed(:,matches_i(:,2));
            if length(matches_i)<3
                continue;
            end
            [T, Eps] = estimateRigidTransform(match_tarSeed, match_srcSeed);
            tform{i} = T;
            %tform_before{i}=T;
            %tform_after{i}=T;
            disp("计算"+i);
    end
end
time=toc;
%visualize_residuals(tform_before, tform_after, T,srcSeed);
disp("所用时间为："+time);
%% 使用ransan方法 
%{
tic;
for n=1:length(matches_cell)
    %matches=matches_cell{n};
    matches=filtered_S_2{n};
    if(size(matches,1)>10)
        match_srcSeed = srcSeed(:,matches(:,1));
        match_tarSeed = tarSeed(:,matches(:,2));
        CS = ransac(double(match_srcSeed),double(match_tarSeed),threshold);%   
        corr_num(n,1)=sum(CS);
        if(sum(CS)<3)
            corr_num(n,1)=0;
            continue;
        end
        
        match_srcSeed = match_srcSeed(:,CS);
        match_tarSeed = match_tarSeed(:,CS);
        [T, Eps] = estimateRigidTransform(match_tarSeed, match_srcSeed);
        tarEst = T*[srcSeed;ones(1,M)];
        tarEst = tarEst(1:3,:);
        tform{n} = T;
    end
end
time=toc;
disp("所用时间为："+time);

%}     

%% 使用FGR
%{filtered_S
T=eye(4);
[T_final, ~] = fast_global_registration(srcSeed', tarSeed',matches_ini,T);
[T,R,t,filtered_S]=ESS_svd(srcSeed', tarSeed',matches_ini );
[T_final, ~] = fast_global_registration(srcSeed', tarSeed',filtered_S,T);
%tarEst = transform_points(srcSeed', T_final);
figure;
%tarEst = T*[srcSeed;ones(1,length(srcSeed))];
%tarEst = tarEst(1:3,:);
pcshow(srcSeed','b');
%pcshow(tarEst','r');
hold on;
pcshow(tarSeed','g');


%}

%% 使用二次ESS方法
F=length(matches_cell);
filtered_S_cell=cell(F,1);
tic;
for k=1:F
    %matches=matches_cell{k};
    matches=filtered_S_2{k};
    if(size(matches,1)>10)
        [T,R,t,filtered_S_cell{k}]=ESS_svd(srcSeed', tarSeed',matches);
        %{
        points_transformed = transform_points(srcSeed', T);
        [~,T_sec] = trimmed_icp(points_transformed', tarSeed, overlap);
        tform{k}=T_sec*T;
        %}
        tform{k}=T;
    end
end
time=toc;
disp("所用时间为："+time);
%% mac_test

%第一列是rmse，第二列是mae，第三列是huber,第四列是Err_ou,第五列是Err_Huber
%err_v=zeros(length(matches_cell),5);
%tform_Err=cell(length(matches_cell),5);
tform = cell(1,length(matches_cell)); 
tic;
for i=1:length(matches_cell)
    disp("开始 " + i);
    matches=filtered_S_2{i};
    [~,~,best_clique] = mac_cliques(matches,srcSeed, tarSeed,mr);
    if ~isempty(best_clique)
        matches_i=matches(best_clique,:);
        match_srcSeed=srcSeed(:,matches_i(:,1));
        match_tarSeed=tarSeed(:,matches_i(:,2));
        [T, Eps] = estimateRigidTransform(match_tarSeed, match_srcSeed);
        tform{i} = T;
    end
%{
    [T_method,T_method_err]=mac_test(matches, srcSeed, tarSeed,mr,params,overlap,'loc');
        for j=1:2
            if ~isempty(T_method)
                tform_Err{i,j} = T_method{1,j};
                err_v(i,j)=T_method_err(1,j);
            else
                tform_Err{i,j} = [];
                err_v(i,j) = Inf;
            end
       end
%}
end
time=toc;
disp("所用时间为："+time);

for i=1:length(tform_Err)
    tform{i}=tform_Err{i,1};
end
%}
[~,k]=min(err_v(:,2));

%% 计算tform对应的全局欧式误差
N=length(tform);
err_cell=Inf(N,4);
tic;
    for n=1:N
        T=tform{n};
        if isempty(T)
            continue;
        else
            tarEst = T*[srcSeed;ones(1,M)];
            tarEst = tarEst(1:3,:);
            [index,dist_t] = flann_search(tarEst,tarSeed,1,params);
            [~,ind] = sort(dist_t);     
            %Err_ou(n) = sum(sum((tarEst(:,index(ind(1:ovNum)))-tarSeed(:,ind(1:ovNum))).^2));
            res = sqrt(sum(tarEst(:,index(ind(1:ovNum)))-tarSeed(:,ind(1:ovNum))).^2);  % K x 1
            err_cell(n,1) = sqrt(mean(res.^2));
            err_cell(n,2) = mean(abs(res));
            err_cell(n,3)=Huber(tarEst(:,index(ind(1:ovNum))),tarSeed(:,ind(1:ovNum)),5*mr);
            [~,err_cell(n,4),~,~]=true_matchesfind(filtered_S_2{n},T,6,srcSeed,tarSeed,5*mr);                             
        end
    end
T_cell=cell(1,4);
[~,idx_1]=min(err_cell(:,1));
T_cell{1}=tform{idx_1};
[~,idx_2]=min(err_cell(:,2));
T_cell{2}=tform{idx_2};
[~,idx_3]=min(err_cell(:,3));
T_cell{3}=tform{idx_3};
for i=1:N
    if err_cell(i,4)==Inf
       err_cell(i,4)=0;
    end
end
[~,idx_4]=max(err_cell(:,4));
T_cell{4}=tform{idx_4};
time=toc;
disp(time);
  %}      
%% 变换可视化
T=tform{622};
figure;
tarEst = T*[srcData;ones(1,length(srcData))];
tarEst = tarEst(1:3,:);
[a,b,o_i] = compute_pointcloud_overlap(tarEst', tarData', 2*mr);
min(a,b);
%pcshow(points_transformed,'r');
%pcshow(srcData','g');
hold on;
pcshow(o_i,'b');
pcshow(tarEst','r');
hold on;
pcshow(tarData','g');
axis off;
grid off;

tarEst = T_big_15*[srcSeed;ones(1,length(srcSeed))];
tarEst = tarEst(1:3,:);
srcSeed=tarEst;
tarEst = T_big_15*[srcData;ones(1,length(srcData))];
tarEst = tarEst(1:3,:);
srcData=tarEst;

figure;
pcshow(srcData');
hold on;
pcshow(tarData');
hold on;
axis off;
grid off;

figure;
tarEst = T*[srcData;ones(1,length(srcData))];
tarEst = tarEst(1:3,:);
pcshow(tarEst','r');
hold on;
pcshow(tarData','g');
hold on;
axis off;
grid off;
%visualizeMatches(srcSeed(:,m_ini(:,1)),tarSeed(:,m_ini(:,2)),[0.925, 0.906, 0.078]);
hold on;
%visualizeMatches(srcSeed(:,m_s(:,1)),tarSeed(:,m_s(:,2)),'b');

visualizeMatches(srcSeed(:,m_s(best_clique,1)),tarSeed(:,m_s(best_clique,2)),'g');
axis off;
grid off;

tform_after=cell(1,length(filtered_S_2));
tform_before=cell(1,length(filtered_S_2));
F=length(matches_cell);
for i=1:length(filtered_S_2)
    if size(filtered_S_2{i},1)>2
            matches_i=filtered_S_2{i};
            match_srcSeed=srcSeed(:,matches_i(:,1));
            match_tarSeed=tarSeed(:,matches_i(:,2));
            [T, Eps] = estimateRigidTransform(match_tarSeed, match_srcSeed);
            tform_after{i} = T;
            disp("计算"+i);
    end
end
for i=1:length(filtered_S_2)
    if size(matches_cell{i},1)>2
            matches_i=matches_cell{i};
            match_srcSeed=srcSeed(:,matches_i(:,1));
            match_tarSeed=tarSeed(:,matches_i(:,2));
            [T, Eps] = estimateRigidTransform(match_tarSeed, match_srcSeed);
            tform_before{i} = T;
            disp("计算"+i);
    end
end
