function [num,ratio,filtered_S]=filtered_S_SCG(matches_ini,SCG,T_r,mr,srcSeed,tarSeed,method,thr)
 SCG = double(SCG);
 [eig_vec, ~] = eigs(SCG, 1); % 获取主特征向量
 scores = abs(eig_vec);
 scores_norm = normalizeMinMax(scores);
 [~,true_num,~]=true_matchesfind(matches_ini,T_r,mr,srcSeed,tarSeed);
 disp("matches_ini中的正确匹配数为"+true_num);
 switch method
        case 'sort'
        disp("固定数量方式");
        [~,idx_scores]=sort(scores_norm,'descend');
        indices=idx_scores(1:ceil(length(scores_norm)*thr));
        filtered_S = matches_ini(indices, :);
        
        case 'weight'
        disp("权重阈值方式");    
        indices=scores_norm>=thr;
        filtered_S = matches_ini(indices, :);
 end

[~,num,ratio]=true_matchesfind(filtered_S,T_r,mr,srcSeed,tarSeed);
disp("filtered_S中的正确匹配数为"+num);
ratio_t=num/true_num;
disp("正确保留率为"+ratio_t);
end

