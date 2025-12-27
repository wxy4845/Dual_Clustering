function [filtered_S]=ESS_dual_method(srcSeed, tarSeed,matches_ini,method,thr)
    n = size(matches_ini, 1);
    %% 构建收益矩阵D_p（只有刚性距离的）
    D_p = zeros(n, n);
    for k = 1:n
        for m = 1:n
            if k == m
                D_p(k, m) = 0; % 对角线设为0
                continue;
            end
            a_i = srcSeed(matches_ini(k, 1), :);
            a_l = srcSeed(matches_ini(m, 1), :);
            b_j = tarSeed(matches_ini(k, 2), :);
            b_h = tarSeed(matches_ini(m, 2), :);
            
            d_A = norm(a_i - a_l);
            d_B = norm(b_j - b_h);
            ratio = min(d_A, d_B) / max(d_A, d_B);
            %ratio = sqrt(ratio);
            exp_term = exp(-abs(d_A - d_B));
            omega_geom = ratio * exp_term;
            
            %omega_decc = omega(k) * omega(m);
            %D_p(k, m) = omega_decc * omega_geom;
            D_p(k, m) = omega_geom;
        end
    end
    

       %% 基于主特征向量的筛选
        [eig_vec, ~] = eigs(D_p, 1); % 获取主特征向量
        scores = abs(eig_vec);
        scores_norm = normalizeMinMax(scores);
        switch method
            case 'sort'
            %disp("固定数量方式");
            [~,idx_scores]=sort(scores_norm,'descend');
            indices=idx_scores(1:ceil(length(scores_norm)*thr));
            filtered_S = matches_ini(indices, :);

            case 'weight'
            %disp("权重阈值方式");    
            indices=scores_norm>=thr;
            filtered_S = matches_ini(indices, :);
        end
end