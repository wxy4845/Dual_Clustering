function Err= Huber(tarEst,tarSeed,delta)% 定义误差范围
e=sum((tarEst-tarSeed).^2);
e=sqrt(e);

% 计算Huber误差
E = zeros(size(e));
for i = 1:length(e)
    if abs(e(i)) <= delta
        E(i) = 0.5 * e(i)^2;
    else
        E(i) = delta * (abs(e(i)) - 0.5 * delta);
    end
end
Err=sum(E);
%{
% 绘制Huber误差函数曲线
figure;
plot(e, E, 'b', 'LineWidth', 2);
xlabel('Error e');
ylabel('Huber Loss E(e)');
title('Huber Loss Function');
grid on;
hold on;

% 标注区分点
plot([delta], [0.5*delta^2], 'ro', 'MarkerFaceColor', 'r');
legend('Huber Loss', 'Transition Points');

hold off;
%}
end
