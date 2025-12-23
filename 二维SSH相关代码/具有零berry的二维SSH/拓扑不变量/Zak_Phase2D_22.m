clc; clear; close all;

% SSH模型参数
w = 1; % Intracellular hopping
v = 0.5; % Intercellular hopping

% kx, ky 网格
Nk = 100; % 增加网格数提高精度
kx = linspace(-pi, pi, Nk);
ky = linspace(-pi, pi, Nk);
[Ky, Kx] = meshgrid(ky, kx);

% 计算 Wilson loop 方法的 2D Zak 相位
Zak_x = Compute_Zak_Phase(kx, ky, w, v, 'x');
Zak_y = Compute_Zak_Phase(kx, ky, w, v, 'y');

% 结果离散化，确保为 0 或 π
Zak_x = mod(round(Zak_x / pi), 2) * pi;
Zak_y = mod(round(Zak_y / pi), 2) * pi;

% 输出结果
fprintf('2D Zak Phase: (%.1f, %.1f) (in units of π)\n', Zak_x / pi, Zak_y / pi);

%% 计算 SSH 哈密顿量
function H = SSH_Hamiltonian(k, w, v)
    kx = k(1);
    ky = k(2);
    H = [0, w + v * exp(-1i * kx), w + v * exp(-1i * ky), 0;
         w + v * exp(1i * kx), 0, 0, w + v * exp(-1i * ky);
         w + v * exp(1i * ky), 0, 0, w + v * exp(-1i * kx);
         0, w + v * exp(1i * ky), w + v * exp(1i * kx), 0];
end

%% 计算 Wilson loop 方法的 2D Zak 相位
function Zak = Compute_Zak_Phase(kx, ky, w, v, direction)
    Nk = length(kx); % 取网格大小
    Wilson = eye(2); % 初始化 Wilson loop 矩阵 (2×2)
    
    for i = 1:Nk-1
        for j = 1:Nk
            if strcmp(direction, 'x')
                k1 = [kx(i), ky(j)];
                k2 = [kx(i+1), ky(j)];
            else
                k1 = [kx(j), ky(i)];
                k2 = [kx(j), ky(i+1)];
            end

            % 计算两个动量点的本征态
            H1 = SSH_Hamiltonian(k1, w, v);
            H2 = SSH_Hamiltonian(k2, w, v);
            [V1, ~] = eig(H1);
            [V2, ~] = eig(H2);
            
            u1 = V1(:, 1:2); % 取前两个占据态
            u2 = V2(:, 1:2);
            
            % 计算贝利相位矩阵元
            M = u1' * u2;

            % 使用 QR 分解进行幺正化，避免数值误差
            [Q, ~] = qr(M);
            M = Q;

            % 更新 Wilson loop 矩阵
            Wilson = Wilson * M;
        end
    end
    
    % 计算 Wilson loop 的本征值
    Zak = angle(det(Wilson)) / 2; % 取 Wilson loop 的本征相位
end