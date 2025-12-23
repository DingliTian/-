clc 
clear
% 参数设置
aerfa=5;
berta=4;


w_y = 0.1;         % y方向的内单元跃迁
w_x = aerfa*w_y;   % x方向的内单元跃迁

v_x = berta*w_x;     % x方向的跨单元跃迁
v_y = berta*w_y;     % y方向的跨单元跃迁

Nk = 200;          % 每段路径的点数

% 特殊点定义：Γ, X, M, Y, Γ
k_points = [
    0, 0;          % Γ点 (0, 0)
    pi, 0;         % X点 (π, 0)
    pi, pi;        % M点 (π, π)
    0, pi;         % Y点 (0, π)
    0, 0           % 返回Γ点 (0, 0)
];
% % 特殊点定义：Γ, X, M, Γ
% k_points = [
%     0, 0;          % Γ点 (0, 0)
%     pi, 0;         % X点 (π, 0)
%     pi, pi;        % M点 (π, π)
%     0, 0           % 返回Γ点 (0, 0)
% ];

% 生成k路径
kx = [];
ky = [];
for i = 1:size(k_points, 1) - 1     %size(A,1)——返回A矩阵的'行'数
    kx = [kx, linspace(k_points(i, 1), k_points(i+1, 1), Nk)];
    ky = [ky, linspace(k_points(i, 2), k_points(i+1, 2), Nk)];
end

% 计算能带
num_bands = 4;  % 2D SSH模型有4条能带
E = zeros(num_bands, length(kx));  % 存储能量
H1=zeros(4);
for idx = 1:length(kx)
    % 当前的k点
    kx_val = kx(idx);
    ky_val = ky(idx);
    
    %% 
    % 构造哈密顿量H(kx, ky)
    Q1=w_x + v_x * exp(-1i * kx_val);
    Q2=w_y + v_y * exp(-1i * ky_val);
    

    H = [0,   Q1,  Q2,  0;
         Q1', 0,   0,   Q2;
         Q2', 0,   0,   Q1;
         0,   Q2', Q1', 0];

%     H1(1,3)=Q1;
%     H1(1,4)=Q2;
%     H1(2,3)=Q2;
%     H1(2,4)=Q1';
%% 
% Q1=w_x + v_x * exp(1i * kx_val);
% Q2=w_y + v_y * exp(1i * ky_val);
% Q3=w_x + v_x * exp(-1i * ky_val);
% Q4=w_y + v_y * exp(-1i * kx_val);
% 
% H1(1,3)=Q1;
% H1(1,4)=Q2;
% H1(2,3)=Q3;
% H1(2,4)=Q4;
% 
% H=H1+H1';


    
    % 计算特征值（能量）
    E(:, idx) = eig(H);
end

% 绘制能带图
figure;
hold on;

% 绘制每条能带
for band = 1:num_bands
    plot(E(band, :), 'LineWidth', 1.5);
end

% 设置x轴的特殊点标记
%特殊点定义：Γ, X, M, Y, Γ
xticks([0, Nk, 2*Nk, 3*Nk, 4*Nk]);
xticklabels({'\Gamma', 'X', 'M', 'Y', '\Gamma'});

% % 设置x轴的特殊点标记
% %特殊点定义：Γ, X, M, Γ
% xticks([0, Nk, 2*Nk, 3*Nk]);
% xticklabels({'\Gamma', 'X', 'M','\Gamma'});


% 图形属性设置
% xlabel('Wavevector Path');
ylabel('Energy');
title('2D SSH Model: Bulk Bands');
grid on;
legend('s', 'px', 'py', 'dxy');
set(gca, 'FontSize', 12);

hold off;