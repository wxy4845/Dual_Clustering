%{
function show_cluster_means(T_means_find,srcData,tarData)
    for i=1:length(T_means_find)
        if isempty(T_means_find{i})
            continue;
        else
        points_transformed = transform_points(srcData', T_means_find{i});
        figure;
        pcshow(tarData','g');
        hold on;
        %pcshow(trans_p,'r');
        pcshow(points_transformed,'r');
        axis off;
        grid off;
        end
    end
end
%}
%{
function show_cluster_means(T_means_find, srcData, tarData)

for i = 1:length(T_means_find)

    if isempty(T_means_find{i})
        continue;
    end

    T_cur = T_means_find{i};

    % --- 变换源点云 ---
    points_transformed = transform_points(srcData', T_cur);

    % --- 新建 figure ---
    fig = figure( ...
        'Name', sprintf('Hypothesis Transform #%d', i), ...
        'NumberTitle','off');

    % --- 显示点云 ---
    pcshow(tarData','g');
    hold on;
    pcshow(points_transformed,'r');
    axis off;
    grid off;
    title(sprintf('T_{top} #%d', i));

    % --- 添加按钮 ---
    uicontrol( ...
        'Style','pushbutton', ...
        'String','Select This Transform', ...
        'Units','normalized', ...
        'Position',[0.35 0.02 0.3 0.06], ...
        'FontSize',10, ...
        'Callback', @(src,evt)select_T_callback(T_cur, i) );

end

end

function select_T_callback(T_selected, idx)

assignin('base', 'T_selected', T_selected);

fprintf('>> Transform T_top{%d} has been assigned to variable T in workspace.\n', idx);

end

%}

function T_selected = show_cluster_means(T_top, srcData, tarData)

K = numel(T_top);
K_show = min(K,5);

T_selected = [];  % 初始化

fig = figure( ...
    'Name','Select Transformation Hypothesis', ...
    'NumberTitle','off', ...
    'Units','normalized', ...
    'Position',[0.1 0.2 0.8 0.6]);

for i = 1:K_show

    subplot(1, K_show, i);

    if isempty(T_top{i})
        title(sprintf('T_{top} #%d (empty)', i));
        axis off;
        continue;
    end

    pts_trans = transform_points(srcData', T_top{i});

    pcshow(tarData','g'); hold on;
    pcshow(pts_trans,'r');
    axis off;
    title(sprintf('T_{top} #%d', i));

    % --- 按钮 ---
    btn_w = 0.12;
    btn_h = 0.08;
    btn_x = (i-1)/K_show + 0.5/K_show - btn_w/2;
    btn_y = 0.02;

    uicontrol( ...
        'Style','pushbutton', ...
        'String', sprintf('Select #%d', i), ...
        'Units','normalized', ...
        'Position',[btn_x btn_y btn_w btn_h], ...
        'FontSize',10, ...
        'Callback', @(src,evt)on_select(i));
end

uiwait(fig);   % 阻塞
%close(fig);

    function on_select(idx)
        T_selected = T_top{idx};  % ? 写入函数输出变量
        uiresume(fig);
    end
end

%{
function select_T_and_resume(T_selected, fig, idx)

assignin('base', 'T_selected', T_selected);
fprintf('>> Selected T_top{%d} assigned to workspace variable T_selected.\n', idx);

uiresume(fig);
close(fig);

end
%}
