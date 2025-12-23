clc;
clear;

%正方形一条边上所具有的原胞个数
N=4;
%总原胞个数
M=6+4*(N-2);
% M=2*N+2*(N-2);

H=zeros(2*M);


% Cax=4.7e-9;
% Cay=Cax;
% Cbx=33e-9;
% Cby=100e-9;

aerfa=5;    %胞内跃迁比
berta=4;    %胞间跃迁比

Cay=1e-9;
Cax=aerfa*Cay;
Cbx=berta*Cax;
Cby=berta*Cay;



%基础矩阵
h01=diag([Cax,Cbx,Cax]);

h02=diag([Cay,Cby,Cay]);
h03=diag([Cay,Cby]);

%补充矩阵
h1=diag([Cbx,Cax]);
h2=diag([Cby,Cay]);
h3=diag([Cay,Cby]);

H1=h01;
H2=h02;
H3=h03;

for i=1:N-2
    H1=blkdiag(H1,h1);
    H2=blkdiag(H2,h2);
    H3=blkdiag(H3,h3);
end

H0=blkdiag(H1,H2,H1,H3);

H01=diag(diag(H0),1);
H01(1,2*M)=Cay;

H=H01+H01';

[V,D]=eig(H);

E=diag(D);
X=1:2*M;


figure(1)
hold on

for i = 1:2*M  
    if i >= M-1 && i <= M+2
        scatter(i, E(i), 'red', 'filled');
    elseif (i >= 1 && i < floor(M/2))||(i>((3*M+2)/2)&&i<=2*M)
        scatter(i, E(i), 'blue', 'filled'); %标记y方向边缘态
    elseif (i >= floor(M/2) && i <= M-2)||(i>M+2&&i<=((3*M+2)/2))
        scatter(i, E(i), 'green', 'filled');%标记x方向边缘态
    else
        scatter(i, E(i), 'black', 'filled');
    end
    hold on; % 保持图形叠加
end


V_GUANCE(1,:)=V(:,9);%9 17 21

%绘制实空间系统图
%定义正方形的边界   %绘制四条边的顺序，上，右，下，左，顺时针排点
n = 2*N; % 每条边上的点数
x1 = linspace(-1, 1, n); % 上边x坐标    %同时设置了x坐标的范围是[-1,1]，在-1到1之间分n个点
y1 = ones(1, n); % 上边y坐标

y2 = linspace(1-2/(n-1), -1+2/(n-1), n-2); % 右边的y坐标
x2 = ones(1, n-2); % 右边x坐标

x3 = linspace(1, -1, n);%下边的x坐标
y3 = -ones(1, n); % 下边y坐标

y4 = linspace(-1+2/(n-1), 1-2/(n-1), n-2); % 左边的y坐标
x4 = -ones(1, n-2); % 左边x坐标


% 合并坐标
x = [x1 x2 x3 x4];
y = [y1 y2 y3 y4];



figure(2)
% 绘制散点图
scatter(x, y, 100, V_GUANCE.*conj(V_GUANCE), 'filled', 'MarkerEdgeColor', 'k');
colormap(flipud(gray));  % 将颜色映射设置为灰度

colorbar;
% 调整图像
axis equal;
title('原始态')
xlim([-1.2 1.2]);
ylim([-1.2 1.2]);
ax = gca;
ax.XColor = 'none';
ax.YColor = 'none';
box on;

figure(3)
% 绘制散点图
scatter(x, y, 100, (V_GUANCE.^2)./max(V_GUANCE.^2), 'filled', 'MarkerEdgeColor', 'k');
colormap(flipud(gray));  % 将颜色映射设置为灰度

colorbar;
% 调整图像
axis equal;
title('原始态平方')
xlim([-1.2 1.2]);
ylim([-1.2 1.2]);
ax = gca;
ax.XColor = 'none';
ax.YColor = 'none';
box on;

figure(4)
% 绘制散点图
scatter(x, y, 100, abs(V_GUANCE), 'filled');
colormap(gray);  % 将颜色映射设置为灰度
colorbar;
% 调整图像
axis equal;
title('原始态绝对值')
xlim([-1.2 1.2]);
ylim([-1.2 1.2]);
ax = gca;
ax.XColor = 'none';
ax.YColor = 'none';
box on;

colorbar;
% 调整图像
axis equal;
xlim([-1.2 1.2]);
ylim([-1.2 1.2]);
ax = gca;
ax.XColor = 'none';
ax.YColor = 'none';
box on;