%% Small-scale Point Cloud Registration
overlap=0.25;
angle=6;
num=3;
scale='small'; %This variable is used to identify whether the registration object is a large-scale point cloud or a small-scale point cloud, with only two optional parameter values: small and big.
trans='mac';%This variable is used to identify whether the registration method is a 'mac' or a 'Ess_svd';
[T_means_find,idx_means,Err_ou,T_top, idx_top, Err_top,T_final]=Dual_Clustering(filename1,filename2,overlap,angle,num,scale,trans);


%% Large-scale Point Cloud Reconstruction
folder='..\Dual_Clustering\big_Dataset\folder';
folder_trans='..\Dual_Clustering\big_Dataset\folder_trans';
overlap=0.5;
angle=6;
num=3;
scale='big';
trans='mac';
allClouds=incremental_registration(folder, folder_trans, overlap, angle,num,scale,trans);