% % % 定义x的范围
% % x = linspace(-3, 3, 1000);
% % 
% % % 参数k的取值范围：0.5到5，步长0.1
% % k_values = 0.5:0.1:5;
% % 
% % % 初始化图形窗口
% % figure;
% % h_plot = plot(x, exp(-k_values(1)*x.^2)); % 初始k=0.5的高斯函数
% % axis([-3 3 0 1.2]); % 固定坐标轴范围
% % xlabel('x');
% % ylabel('y');
% % title('动态高斯函数：y = e^{-kx^2}');
% % 
% % % 保存为GIF文件
% % filename = 'gaussian_animation.gif';
% % 
% % for k = k_values
% %     y = exp(-k*x.^2); % 计算当前k值对应的y
% %     set(h_plot, 'YData', y); % 更新曲线数据
% %     title(['k = ', num2str(k, '%.1f')]); % 更新标题
% %     
% %     % 捕获当前帧并保存为GIF
% %     frame = getframe(gcf);
% %     im = frame2im(frame);
% %     [imind, cm] = rgb2ind(im, 256);
% %     if k == k_values(1)
% %         imwrite(imind, cm, filename, 'gif', 'Loopcount', inf, 'DelayTime', 0.05);
% %     else
% %         imwrite(imind, cm, filename, 'gif', 'WriteMode', 'append', 'DelayTime', 0.05);
% %     end
% %     
% %     drawnow; % 实时更新图形
% % end
% function interactive_plot()
%     % 定义x的范围
%     x = linspace(-3, 3, 1000);
%     
%     % 创建图形窗口
%     fig = figure;
%     ax = axes('Parent', fig);
%     
%     % 初始参数k
%     k = 0.5;
%     
%     % 初始绘制函数
%     y = exp(-k * x.^2);
%     h_plot = plot(ax, x, y);
%     axis(ax, [-3 3 0 1.2]);
%     xlabel('x');
%     ylabel('y');
%     title(['k = ', num2str(k, '%.1f')]);
%     
%     % 创建滑块控件
%     slider = uicontrol('Parent', fig, 'Style', 'slider', ...
%         'Position', [100 20 300 20], ...
%         'Min', 0.5, 'Max', 5, 'Value', k, ...
%         'SliderStep', [0.1/(5-0.5) 0.2/(5-0.5)]); % 步长0.1和0.2
%     
%     % 定义滑块回调函数
%     addlistener(slider, 'ContinuousValueChange', @(src, event) updatePlot(src, x, h_plot));
% end
% 
% function updatePlot(slider, x, h_plot)
%     % 获取当前k值
%     k = slider.Value;
%     
%     % 更新函数数据
%     y = exp(-k * x.^2);
%     set(h_plot, 'YData', y);
%     
%     % 更新标题
%     title(['k = ', num2str(k, '%.1f')]);
%     
%     % 强制实时刷新图形
%     drawnow;
% end


function interactive_plot()
    % 定义x的范围
    x = linspace(-3, 3, 1000);
    
    % 创建图形窗口并设置大小
    fig = figure('Position', [100, 100, 600, 500], 'Color', [0.95 0.95 0.95]);
    ax = axes('Parent', fig, 'Position', [0.13 0.3 0.8 0.6]); % 调整坐标系位置
    
    % 初始参数k
    k = 0.5;
    
    % 初始绘制函数
    y = exp(-k * x.^2);
    h_plot = plot(ax, x, y, 'LineWidth', 2, 'Color', [0.2 0.5 0.9]);
    axis(ax, [-3 3 0 1.2]);
    xlabel('x', 'FontSize', 11, 'FontWeight', 'bold');
    ylabel('y', 'FontSize', 11, 'FontWeight', 'bold');
    title(['动态高斯函数: $y = e^{-kx^2}$ (k = ', num2str(k, '%.1f'), ')'], ...
          'Interpreter', 'latex', 'FontSize', 12);
    grid on;
    
    % 创建滑块控件（居中在正下方）
    slider_width = 400; % 滑块宽度
    slider_pos = [(600-slider_width)/2, 50, slider_width, 20]; % 居中计算
    slider = uicontrol('Parent', fig, 'Style', 'slider', ...
        'Position', slider_pos, ...
        'Min', 0.5, 'Max', 5, 'Value', k, ...
        'SliderStep', [0.1/(5-0.5) 0.2/(5-0.5)], ...
        'BackgroundColor', [0.9 0.9 0.9], ...
        'ForegroundColor', [0.3 0.6 1]); % 滑块颜色
    
    % 创建标签和数值显示
    uicontrol('Parent', fig, 'Style', 'text', ...
        'Position', [slider_pos(1)-60, slider_pos(2)+25, 50, 20], ...
        'String', 'K值:', ...
        'BackgroundColor', [0.95 0.95 0.95], ...
        'FontSize', 10, 'FontWeight', 'bold', ...
        'HorizontalAlignment', 'right');
    
    txt_k = uicontrol('Parent', fig, 'Style', 'text', ...
        'Position', [slider_pos(1)+slider_width+10, slider_pos(2), 60, 20], ...
        'String', num2str(k, '%.1f'), ...
        'BackgroundColor', [0.95 0.95 0.95], ...
        'FontSize', 10, 'FontWeight', 'bold');
    
    % 回调函数
    addlistener(slider, 'ContinuousValueChange', ...
        @(src, event) updatePlot(src, x, h_plot, txt_k));
end

function updatePlot(slider, x, h_plot, txt_k)
    % 获取当前k值
    k = slider.Value;
    
    % 更新函数数据
    y = exp(-k * x.^2);
    set(h_plot, 'YData', y);
    
    % 更新标题和数值显示
    title(['动态高斯函数: $y = e^{-kx^2}$ (k = ', num2str(k, '%.1f'), ')'], ...
          'Interpreter', 'latex');
    set(txt_k, 'String', num2str(k, '%.1f'));
    
    drawnow;
end