function allClouds=incremental_registration(folder, folder_trans, overlap, angle,num,scale,trans)

    if ~exist(folder_trans, 'dir')
        mkdir(folder_trans);
    end

    % 读取文件列表
      
    files = dir(fullfile(folder, '*.ply'));  % 也可以改成 *.ply / *.mat
    assert(numel(files) >= 2, '点云数量至少为 2');

    % 第一个点云作为初始模型
    refFile = fullfile(folder, files(1).name);
    refCloud = pcread(refFile);

    % 保存第一个点云
    pcwrite(refCloud, fullfile(folder_trans, files(1).name));

    % 用于最终可视化
    allClouds = {};
    refCloud = pcdownsample(refCloud, 'gridAverage', double(0.015));
    allClouds{1} = refCloud;

    for i = 2:numel(files)

        fprintf('Registering %s -> %s\n', files(i-1).name, files(i).name);

        srcFile = fullfile(folder, files(i).name); 
        tarFile = fullfile(folder_trans, files(i-1).name);   

        % === 调用你的核心算法 ===
        [~,~,~,~,~,~,T] = Dual_Clustering(srcFile, tarFile, overlap, angle, num,scale,trans);

        % 读取点云
        srcCloud = pcread(srcFile);

        % 对源点云做变换
        srcCloudTrans = pctransform(srcCloud, affine3d(T'));
        %outName = sprintf('cloud_bin_%d.ply', i-1);
        outName = sprintf(files(i).name);
        outPath = fullfile(folder_trans, outName);
        pcwrite(srcCloudTrans, outPath);
 
        % 更新
        srcCloudDown_trans = pcdownsample(srcCloudTrans, 'gridAverage', double(0.015));
        allClouds{i} = srcCloudDown_trans;
        

    end

    % === 可视化 ===
    visualize_pointclouds(allClouds);

end
function visualize_pointclouds(clouds)

    figure; hold on; axis off; grid off;
    title('Incremental Point Cloud Reconstruction');

    colors = lines(numel(clouds));  % 自动生成区分度高的颜色

    for i = 1:numel(clouds)
        if isempty(clouds{i}), continue; end
        pcshow(clouds{i}.Location, colors(i,:));
    end

end
