% 参数设置
L = 20; % 系统大小
t1 = 1; % 强跃迁
t2 = 0.5; % 弱跃迁
E = linspace(-3, 3, 500); % 能量范围

% 创建二维格子并构造哈密顿量矩阵 H
H = zeros(L, L); % 初始化哈密顿量矩阵

% 填充哈密顿量矩阵
for i = 1:L-1
    H(i, i+1) = -t1; % t1 跃迁
    H(i+1, i) = -t1; % t1 跃迁
end
for i = 2:L-1
    H(i, i+1) = -t2; % t2 跃迁
    H(i+1, i) = -t2; % t2 跃迁
end

% 计算格林函数
LDOS = zeros(L, length(E)); % 初始化LDOS矩阵

for i = 1:length(E)
    G = inv(E(i) * eye(L) - H); % 计算Green函数 G(E)
    
    % 计算局部态密度
    for n = 1:L
        LDOS(n, i) = -imag(G(n, n)) / pi; % 取Green函数的虚部
    end
end

% 绘制局部态密度
figure;
plot(E, LDOS(L/2, :), 'LineWidth', 2); % 绘制中心点的LDOS
xlabel('Energy (E)');
ylabel('Local Density of States (LDOS)');
title('Local Density of States for the 2D SSH Model at Center Site');
grid on;
