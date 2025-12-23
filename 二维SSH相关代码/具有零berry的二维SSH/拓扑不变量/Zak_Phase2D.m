clc; clear; close all;

% SSH模型参数
w = 1.0; % Intracellular hopping
v = 2.0; % Intercellular hopping

% kx, ky 网格
Nk = 50; % 动量空间网格数
kx = linspace(-pi, pi, Nk);
ky = linspace(-pi, pi, Nk);
[Ky, Kx] = meshgrid(ky, kx);

% 计算贝利连接并求 2D Zak 相位
ZakPhase = 0;
for i = 1:Nk
    for j = 1:Nk
        k = [Kx(i, j), Ky(i, j)];
        H = SSH_Hamiltonian(k, w, v);
        [V, ~] = eig(H);
        u = V(:, 1:2); % 取占据态
        ZakPhase = ZakPhase + trace(BerryConnection(k, u, w, v));
    end
end

% 归一化计算 2D Zak 相位
ZakPhase = ZakPhase * (4 * pi^2 / Nk^2) / (2 * pi);
% ZakPhase = mod(ZakPhase, 1); % 计算模 1 以获得分数极化

% 输出结果
fprintf('2D Zak Phase: (%.3f, %.3f)\n', ZakPhase, ZakPhase);

%% SSH 哈密顿量
function H = SSH_Hamiltonian(k, w, v)
    kx = k(1);
    ky = k(2);
    H = [0, w + v * exp(-1i * kx), w + v * exp(-1i * ky), 0;
         w + v * exp(1i * kx), 0, 0, w + v * exp(-1i * ky);
         w + v * exp(1i * ky), 0, 0, w + v * exp(-1i * kx);
         0, w + v * exp(1i * ky), w + v * exp(1i * kx), 0];
end

%% 贝利连接计算
function A = BerryConnection(k, u, w, v)
    d_kx = 1e-3; % 微小扰动
    d_ky = 1e-3;
    
    kx = k(1);
    ky = k(2);
    
    % 计算相邻的本征态
    H1 = SSH_Hamiltonian([kx + d_kx, ky], w, v);
    [V1, ~] = eig(H1);
    u1 = V1(:, 1:2);
    
    H2 = SSH_Hamiltonian([kx, ky + d_ky], w, v);
    [V2, ~] = eig(H2);
    u2 = V2(:, 1:2);
    
    % 贝利连接计算
    A = imag(trace(log(u' * u1 * u' * u2)));
end
