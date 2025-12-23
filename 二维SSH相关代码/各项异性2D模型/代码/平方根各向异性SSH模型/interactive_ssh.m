function interactive_ssh()
    clc;
    clear;

    % 初始参数设置
    aerfa = 1;
    initial_beta = 0.9;  % 初始beta值
    w_y = 0.1;           % y方向内单元跃迁
    w_x = aerfa * w_y;    % x方向内单元跃迁
    Nk = 200;             % 路径点数

    % 生成固定k路径（Γ-X-M-Γ）
    k_points = [0,0; pi,0; pi,pi; 0,0];
    [kx, ky] = generate_k_path(k_points, Nk);

    % 创建图形界面
    fig = figure('Position', [100, 100, 800, 650], 'Color', [0.98 0.98 0.98]);
    ax = axes('Parent', fig, 'Position', [0.12 0.35 0.8 0.55]);
    
    % 初始化能带图
    [plot_handles, legend_labels] = initialize_plot(ax, initial_beta, w_x, w_y, kx, ky, Nk);
    
    % 创建滑块控件
    [slider, txt_beta] = create_slider(fig, initial_beta);
    
    % 回调函数
    addlistener(slider, 'ContinuousValueChange', @(src,~) update_plot(src, ax, plot_handles, txt_beta, w_x, w_y, kx, ky));

    % 辅助函数：生成k路径
    function [kx, ky] = generate_k_path(k_points, Nk)
        kx = [];
        ky = [];
        for i = 1:size(k_points,1)-1
            kx = [kx, linspace(k_points(i,1), k_points(i+1,1), Nk)];
            ky = [ky, linspace(k_points(i,2), k_points(i+1,2), Nk)];
        end
    end

    % 辅助函数：初始化绘图
    function [plot_handles, labels] = initialize_plot(ax, beta, w_x, w_y, kx, ky, Nk)
        [v_x, v_y] = update_parameters(beta, w_x, w_y);
        E = compute_bands(w_x, w_y, v_x, v_y, kx, ky);
        
        colors = lines(4);  % 使用4种不同颜色
        hold(ax, 'on');
        plot_handles = gobjects(4,1);
        for band = 1:4
            plot_handles(band) = plot(ax, E(band,:), 'LineWidth', 1.8,...
                'Color', colors(band,:));
        end
        hold(ax, 'off');
        
        % 设置图形属性
        xticks(ax, [0, Nk, 2*Nk, 3*Nk]);
        xticklabels(ax, {'\Gamma', 'X', 'M', '\Gamma'});
        xlabel(ax, 'Wavevector Path', 'FontSize', 12, 'FontWeight', 'bold');
        ylabel(ax, 'Energy', 'FontSize', 12, 'FontWeight', 'bold');
        title(ax, sprintf('β = %.2f', beta), 'FontSize', 14);
        grid(ax, 'on');
        legend(ax, {'Band 1','Band 2','Band 3','Band 4'},...
               'Location', 'northeast', 'FontSize', 10);
        labels = {'Band 1','Band 2','Band 3','Band 4'};
    end

    % 辅助函数：创建滑块
    function [slider, txt] = create_slider(fig, initial_beta)
        slider_width = 400;
        slider_pos = [(800-slider_width)/2, 60, slider_width, 25];
        slider = uicontrol(fig, 'Style', 'slider',...
            'Position', slider_pos,...
            'Min', 0, 'Max', 2, 'Value', initial_beta,...
            'SliderStep', [0.01 0.1],...
            'BackgroundColor', [0.95 0.95 0.95],...
            'ForegroundColor', [0.2 0.4 0.7]);
        
        % Beta值显示
        uicontrol(fig, 'Style','text', 'Position',[slider_pos(1)-50,95,40,20],...
            'String','β:', 'BackgroundColor',fig.Color,...
            'FontSize',11, 'FontWeight','bold');
        
        txt = uicontrol(fig, 'Style','text',...
            'Position',[slider_pos(1)+slider_width+10,60,60,25],...
            'String',num2str(initial_beta,'%.2f'),...
            'BackgroundColor',fig.Color,...
            'FontSize',10, 'FontWeight','bold');
    end

    % 辅助函数：更新参数
    function [v_x, v_y] = update_parameters(beta, w_x, w_y)
        v_x = beta * w_x;
        v_y = beta * w_y;
    end

    % 辅助函数：计算能带
    function E = compute_bands(w_x, w_y, v_x, v_y, kx, ky)
        num_points = length(kx);
        E = zeros(4, num_points);
        
        for idx = 1:num_points
            % 构造哈密顿量
            Q1 = w_x + v_x * exp(-1i*kx(idx));
            Q2 = w_y + v_y * exp(-1i*ky(idx));
            H = [0    Q1   Q2    0;
                 Q1'  0    0    Q2;
                 Q2'  0    0    Q1;
                 0    Q2'  Q1'  0];
            
            % 计算并排序特征值
            E(:,idx) = sort(real(eig(H)));
        end
    end

    % 回调函数：更新图形
    function update_plot(src, ax, plots, txt, w_x, w_y, kx, ky)
        new_beta = src.Value;
        [v_x, v_y] = update_parameters(new_beta, w_x, w_y);
        E = compute_bands(w_x, w_y, v_x, v_y, kx, ky);
        
        % 更新能带曲线
        for band = 1:4
            set(plots(band), 'YData', E(band,:));
        end
        
        % 更新标题和数值显示
        title(ax, sprintf('β = %.2f', new_beta));
        set(txt, 'String', num2str(new_beta,'%.2f'));
%         ylim([-6 6]);
        drawnow;
    end
end