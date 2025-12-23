% 拓扑角态只出现在完全的开放边界条件下出现
clc;
clear;

% 参数设置
aerfa = 1;    % 非对称性C2——2DSSH模型参数
berta = 7;

wy = 1;        % wi胞内跃迁强度
wx = aerfa * wy;

vx = berta * wx; % yi胞间跃迁强度
vy = 3 * berta * wy;

N = 10;       % x方向上的原胞个数
M = 10;       % y方向上的原胞个数

state = 4;    % 原胞内所包含的原子个数的控制参量

T0 = [0, wx, wy, 0; wx, 0, 0, wy; wy, 0, 0, wx; 0, wy, wx, 0];

Tx = zeros(state);
Tx(1, 2) = vx;
Tx(3, 4) = vx;

Ty = zeros(state);
Ty(1, 3) = vy;
Ty(2, 4) = vy;

H00 = kron(eye(N), T0) + kron(diag(ones(1, N-1), 1), Tx) + kron(diag(ones(1, N-1), -1), Tx');
H01 = kron(eye(N), Ty);
H = kron(eye(M), H00) + kron(diag(ones(1, M-1), 1), H01) + kron(diag(ones(1, M-1), -1), H01');

[W, E] = eig(H);

% 从"n_E_SSH2D_non_isotropic"函数中挑选要显示的态
W2 = W(:, 310);

% 将 W2 转换为适合绘制的格式
jiaostate = abs(W2).^2;  % 使用概率密度作为颜色值

% 生成网格
[x, y] = meshgrid(1:2*N, 1:2*M);
x = x(:);
y = y(:);

% 绘制散点图
figure;
scatter(x, y, 50, jiaostate, 'filled');  % 50 是绘制格点的大小
colorbar;  % 显示颜色条
colormap(gray);  % 将颜色映射设置为灰度

% 设置坐标轴范围和纵横比
axis equal;
axis off;