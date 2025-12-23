% 参数设置
t1 = 1; % 强跃迁幅度
t2 = 0.5; % 弱跃迁幅度
kx = linspace(-pi, pi, 100); % kx 动量空间
ky = linspace(-pi, pi, 100); % ky 动量空间
[kkx, kky] = meshgrid(kx, ky); % 创建网格
n_k = numel(kkx); % k点数目

% 计算能带结构
E_plus = sqrt((t1 + 2*t2 * cos(kkx)).^2 + (2*t2 * sin(kky)).^2); % 正能带
E_minus = -sqrt((t1 + 2*t2 * cos(kkx)).^2 + (2*t2 * sin(kky)).^2); % 负能带

% 计算态密度 (DOS)
energy_range = linspace(-3, 3, 500); % 能量范围
DOS = zeros(1, length(energy_range)); % 初始化态密度

% 计算每个能量点的态密度
for i = 1:length(energy_range)
    delta_plus = abs(E_plus - energy_range(i));
    delta_minus = abs(E_minus - energy_range(i));
    
    % 使用高斯平滑来近似态密度
    width = 0.05;
    DOS(i) = sum(exp(-delta_plus.^2 / (2*width^2))) / (2*pi)^2 + ...
             sum(exp(-delta_minus.^2 / (2*width^2))) / (2*pi)^2;
end

% 绘制态密度
figure;
plot(energy_range, DOS, 'LineWidth', 2);
xlabel('Energy (E)');
ylabel('Density of States (DOS)');
title('Density of States for the 2D SSH Model');
grid on;
