function SCG = build_SCG_MAC(FCG)

% 二阶兼容图
SCG = FCG .* (FCG * FCG);

% 对角线置 0（自己与自己不需要边）
N = size(FCG,1);
SCG(1:N+1:end) = 0;

end
