clc
clear
W2=[1 2 1 2 1 2 1 2 1 2 1 2];
x_range = 1 : 4;       % x轴：从左到右（1, 2, 3, 4）
y_range = 4 : -1 : 1;  % y轴：从上到下（4, 3, 2, 1）

[x, y] = meshgrid(x_range, y_range);
x = x(:);
y = y(:);

rect=[2,4,1,3];
mask = ~(x == rect(1) & x == rect(2) & y == rect(3) & y == rect(4));

x_missing = x(mask);
y_missing = y(mask);
figure;
scatter(x_missing, y_missing, 100, 'filled','MarkerEdgeColor', 'k');
N=4;
M=N;
W2=[1 2 1 2 1 2 1 2 1 2 1 2];

% 生成完整网格
x_range = 1 : 2*N;       % x轴：从左到右（1, 2, ..., 2N）
y_range = 2*M : -1 : 1;  % y轴：从上到下（2M, 2M-1, ..., 1）




% 定义要删除的点 (x, y)
remove_points = [2, 3; 4, 3; 2, 1; 4, 1];

% 构建逻辑掩码
mask = true(size(x));
for i = 1:size(remove_points, 1)
    mask = mask & ~(x == remove_points(i, 1) & y == remove_points(i, 2));
end

% 筛选保留的点
x_kept = x(mask);
y_kept = y(mask);

[x, y] = meshgrid(x_range, y_range);
x = x(:);
y = y(:);

% 绘制点阵
figure;
scatter(x_kept, y_kept, 100,W2, 'filled','MarkerEdgeColor', 'k');
axis([0.5 4.5 0.5 4.5]);
xticks(1:4);
yticks(1:4);
colorbar;