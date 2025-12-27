function [T, stats,num] = estimate_transform_from_clique(params,ovNum,mr,clique_inds, filtered_S, srcSeed, tarSeed,method,varargin)
% estimate_transform_from_clique Estimate rigid transform (4x4) from a clique
%
% Usage:
%   [T, stats] = estimate_transform_from_clique(clique_inds, filtered_S, srcSeed, tarSeed)
%   [T, stats] = estimate_transform_from_clique(..., 'Weights', w, 'Method','weighted')
%
% Inputs:
%   clique_inds : indices into filtered_S (vector)
%   filtered_S  : Nx2 array of correspondences (srcIdx, tgtIdx)
%   srcSeed, tarSeed : source and target coordinates (M x 3 or 3 x M)
%
% Name-Value:
%   'Weights' : vector same length as clique_inds (optional)
%   'Method'  : 'equal' (default) or 'weighted'
%   'ReturnPerPoint' : true/false (default false) -> return per-point residuals
%
% Outputs:
%   T: 4x4 transformation matrix (target = T * [src;1])
%   stats: struct with fields:
%       .R, .t      : rotation (3x3) and translation (3x1)
%       .rmse       : root mean square error over clique points (m)
%       .mae        : mean absolute error (m)
%       .inliers    : logical mask of clique points that are within threshold (if given)
%       .residuals  : per-point L2 residuals (optional)
%
% Example:
%   [T, s] = estimate_transform_from_clique(clique, filtered_S, srcSeed, tarSeed);

% parse
p = inputParser;
addParameter(p,'Weights',[],@(x) isempty(x) || isnumeric(x));
addParameter(p,'Method','equal',@(x) ismember(x,{'equal','weighted'}));
addParameter(p,'ReturnPerPoint',false,@islogical);
parse(p,varargin{:});
opts = p.Results;

% extract point coordinates for clique
src_idx = filtered_S(clique_inds,1);
tgt_idx = filtered_S(clique_inds,2);
num=length(clique_inds);
if size(srcSeed,1)==3
    src_pts = srcSeed(:, src_idx)';  % Kx3
else
    src_pts = srcSeed(src_idx, :);
end
if size(tarSeed,1)==3
    tgt_pts = tarSeed(:, tgt_idx)';  % Kx3
else
    tgt_pts = tarSeed(tgt_idx, :);
end

K = size(src_pts,1);
if K < 3
    error('Need at least 3 non-collinear points to estimate rigid transform.');
end

% default weights
if isempty(opts.Weights)
    w = ones(K,1);
else
    w = opts.Weights(:);
    if numel(w) ~= K
        error('Weights length must equal number of clique points');
    end
end

% normalize weights if weighted
if strcmp(opts.Method,'weighted')
    w = w / (sum(w) + eps);
else
    w = ones(K,1) / K;
end

% weighted centroids
centroid_src = sum(src_pts .* w,1);
centroid_tgt = sum(tgt_pts .* w,1);

% demean
A = (src_pts - centroid_src)';  % 3 x K
B = (tgt_pts - centroid_tgt)';  % 3 x K

% weighted covariance
W = diag(w);
H = A * W * B';

% SVD
[U,S,V] = svd(H);
R = V*U';
if det(R) < 0
    % fix reflection
    V(:,end) = -V(:,end);
    R = V*U';
end
t = centroid_tgt' - R * centroid_src';

% assemble transform
T = eye(4);
T(1:3,1:3) = R;
T(1:3,4) = t;
switch method
    case 'loc'
% residuals & stats
    srcT = (R * src_pts' + t);   % 3 x K
    res = sqrt(sum((srcT' - tgt_pts).^2,2));  % K x 1
    rmse = sqrt(mean(res.^2));
    mae = mean(abs(res));
    huber=Huber(srcT',tgt_pts,3*mr);
    stats.rmse = rmse; stats.mae = mae;
    stats.residuals = res;
    stats.huber=huber;

    case 'all'
    tarEst = T*[srcSeed;ones(1,length(srcSeed))];
    tarEst = tarEst(1:3,:);
    [index,dist_t] = flann_search(tarEst,tarSeed,1,params);
    [~,ind] = sort(dist_t);  
    Err_ou = sum(sum((tarEst(:,index(ind(1:ovNum)))-tarSeed(:,ind(1:ovNum))).^2));
    Err_Huber=Huber(tarEst(:,index(ind(1:ovNum))),tarSeed(:,ind(1:ovNum)),5*mr);
    stats.Err_ou=Err_ou;
    stats.Err_Huber=Err_Huber;
end
%}
stats.R = R; stats.t = t;


if opts.ReturnPerPoint, stats.residuals = res; end

end
