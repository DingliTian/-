clc; clear; close all;

% 参数设置
w = 1; % 参数 w
v = 2; % 参数 v
Nx = 100; % kx 方向上的点数
Ny = 100; % ky 方向上的点数
kx = linspace(-pi, pi, Nx); % kx 取值范围
ky = linspace(-pi, pi, Ny); % ky 取值范围
dkx = kx(2) - kx(1); % kx 的步长
dky = ky(2) - ky(1); % ky 的步长
P = 0; % 初始化积分结果

% 计算 Berry 连接并积分
for i = 1:Nx
    for j = 1:Ny
        % 计算哈密顿量 H(kx, ky)
        H = Hamiltonian(kx(i), ky(j), w, v);
        
        % 计算本征向量
        [eigenvectors, ~] = eig(H);
        
        % 计算 Berry 连接 A(kx, ky)
        A = BerryConnection(eigenvectors, kx, ky, i, j, Nx, Ny, w, v);
        
        % 计算 Tr[A(kx, ky)] 并累加到积分结果
        P = P + trace(A) * dkx * dky;
    end
end

% 归一化
P = P / (2 * pi);
disp(['P = ', num2str(P)]);

%% 定义哈密顿量函数
function H = Hamiltonian(kx, ky, w, v)
    H = zeros(4, 4);
    
    t_x = w + v * exp(-1i * kx);
    t_y = w + v * exp(-1i * ky);

    H(1, 2) = t_x;
    H(2, 1) = conj(t_x);
    H(3, 4) = t_x;
    H(4, 3) = conj(t_x);
    
    H(1, 3) = t_y;
    H(3, 1) = conj(t_y);
    H(2, 4) = t_y;
    H(4, 2) = conj(t_y);
end

%% 计算 Berry 连接函数
function A = BerryConnection(eigenvectors, kx, ky, i, j, Nx, Ny, w, v)
    A = zeros(4, 4);
    
    % kx 方向的邻近点
    if i < Nx
        H_next_x = Hamiltonian(kx(i+1), ky(j), w, v);
    else
        H_next_x = Hamiltonian(kx(1), ky(j), w, v);
    end
    [eigenvectors_next_x, ~] = eig(H_next_x);
    
    % ky 方向的邻近点
    if j < Ny
        H_next_y = Hamiltonian(kx(i), ky(j+1), w, v);
    else
        H_next_y = Hamiltonian(kx(i), ky(1), w, v);
    end
    [eigenvectors_next_y, ~] = eig(H_next_y);
    
    % 计算 Berry 连接
    for n = 1:4
        for m = 1:4
            A(n, m) = 1i * (dot(eigenvectors(:, n), (eigenvectors_next_x(:, m) - eigenvectors(:, m)) / (kx(2) - kx(1))) ...
                           + dot(eigenvectors(:, n), (eigenvectors_next_y(:, m) - eigenvectors(:, m)) / (ky(2) - ky(1))));
        end
    end
end
