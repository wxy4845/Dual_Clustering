function num=DataSet_num(filename1,filename2,T,x)
%filename1='chicken_view1.ply';
%filename2='chicken_view5.ply';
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
Rho=x*mr;
disp("点云间距为："+mr);
%{
srcCloudDown = pcdownsample(srcCloud, 'gridAverage', double(Rho));
tarCloudDown = pcdownsample(tarCloud, 'gridAverage', double(Rho));
srcSeed=srcCloudDown.Location;
tarSeed=tarCloudDown.Location;
%}
[~, srcSeed] = voxel_downsample_dual(srcCloud, double(Rho));
[~, tarSeed] = voxel_downsample_dual(tarCloud, double(Rho));
srcSeed=srcSeed';
tarSeed=tarSeed';
num=zeros(2,3);
[tar_src_idx, over_num] = overtarseed(tarSeed, srcSeed, 3*mr, T);
i=1;
for nl_method=["gaussian","none"]
    matches_ini=fpfh_nlmethod(nl_method,srcSeed,tarSeed,srcData,tarData,mr,params);
    j=1;
    for thr=5:2:9        
        [valid_ini,num_ini,ratio_ini,recall]=true_matchesfind(matches_ini,T,over_num,srcSeed,tarSeed,thr*mr);
        num(i,j)=num_ini;
        j=j+1;
    end
    i=i+1;
end
end
    
function [matches_ini]=fpfh_nlmethod(nl_method,srcSeed,tarSeed,srcData,tarData,mr,params)
    radius=7*mr;
    %源点云的描述符计算
    srckeypoints=srcSeed';
    srcpoints=srcData';
    Mdl = KDTreeSearcher(srcpoints);
    [srcall_idx_neighbors, ~] = rangesearch(Mdl, srcpoints, 7 * mr);
    normals_src = computeNormal(srcpoints, srcpoints, srcall_idx_neighbors,nl_method,7*mr);
    [srckey_idx_neighbors, ~] = rangesearch(Mdl, srckeypoints, 7 * mr);
    keynormals_src = computeNormal(srcpoints, srckeypoints, srckey_idx_neighbors,nl_method,7*mr);
    src_fpfh = computeFPFH(srckeypoints,srcpoints,keynormals_src, normals_src, radius);
    %目标点云的描述符计算
    tarkeypoints=tarSeed';
    tarpoints=tarData';
    Mdl2 = KDTreeSearcher(tarpoints);
    [tarall_idx_neighbors, ~] = rangesearch(Mdl2, tarpoints, 7 * mr);
    normals_tar = computeNormal(tarpoints, tarpoints, tarall_idx_neighbors,nl_method,7*mr);
    [tarkey_idx_neighbors, ~] = rangesearch(Mdl2, tarkeypoints, 7 * mr);
    keynormals_tar = computeNormal(tarpoints, tarkeypoints, tarkey_idx_neighbors,nl_method,7*mr);
    tar_fpfh = computeFPFH(tarkeypoints,tarpoints,keynormals_tar, normals_tar, radius);
    [matches_ini,~] = descriptorMatching(src_fpfh', tar_fpfh', 0, params);
end