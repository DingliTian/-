clc
clear
%% 参数设置
% ta = 1;     % 最近邻跃迁强度
% tb = 2;   % 次近邻跃迁强度
tx1=0.1;
ty1=tx1;
tx2=0.1;
ty2=0.1;
a = 1;      % 晶格常数
a1 = [a, 0]; % 基矢1
a2 = [0, a]; % 基矢2

%% 高对称点坐标 (正方晶格)
Gamma = [0, 0];
X = [pi/a, 0];
M = [pi/a, pi/a];

%% k空间路径生成 (M-Y-Γ-M)
k_points = 300; % 每段采样点数
% k_path = [
%     linspace2D(M, Y, k_points);    % M-Y
%     linspace2D(Y, Gamma, k_points);% Y-Γ
%     linspace2D(Gamma, M, k_points) % Γ-M
%     ];

k_path = [
    linspace2D(Gamma, X, k_points) % Γ-M
    linspace2D(X, M, k_points);    % M-Y
    linspace2D(M, Gamma, k_points);% Y-Γ
    ];

%% 哈密顿量构建与对角化
num_bands = 4;
eigenvalues = zeros(size(k_path,1), num_bands);     %用size不用length是因为是二维数组了

for ik = 1:size(k_path,1)
    k = k_path(ik,:);
    
%     % 计算相位因子
%     Q1 = ta + tb * exp(-1i*dot(k, a1));
%     Q2 = ta + tb * exp(-1i*dot(k, a1+a2));
%     Q3 = ta + tb * exp(-1i*dot(k, a2));
%     Q4 = Q3; 
%     Q5 = ta + tb * exp(-1i*dot(k, a2-a1));
%     Q6 = ta + tb * exp(1i*dot(k, a1));
%     
%     % 构建厄米矩阵
%     H = [0        Q1'      Q2'      Q3';
%          Q1       0        Q4'      Q5';
%          Q2       Q4       0        Q6';
%          Q3       Q5       Q6       0 ];

    % 计算相位因子
    Q1 = tx1 + tx2 * exp(-1i*dot(k, a1));
    Q2 = ty1 + ty2 * exp(-1i*dot(k, a1));

    
    % 构建厄米矩阵
    H = [0        0        Q1      Q2;
         0        0        Q2     0;
         Q1'      Q2'       0     0;
         Q2'      0      0       0 ];
    
%     eigvals = sort(real(eig(H)));
    eigvals = real(eig(H));
    eigenvalues(ik,:) = eigvals;
end

%% 能带可视化
% figure('Color','w','Position',[100 100 850,400])
hold on

% 绘制能带曲线
% colors = lines(num_bands);
for b = 1:num_bands
%     plot(eigenvalues(:,b), 'LineWidth',1.8, 'Color',colors(b,:))
    plot(eigenvalues(:,b))
end

% 路径标记设置
segments = [0, k_points, 2*k_points, 3*k_points];
xticks(segments)
% xticklabels({'M', 'Y', '\Gamma', 'M'})
xticklabels({'\Gamma', 'M', 'Y', '\Gamma'})
xlim([0 3*k_points])


% ylim([-3 6])
% % 图元美化
% ylabel('Energy (t)', 'FontSize',14)
% title('2D SSH Model Band Structure (M-Y-\Gamma-M Path)','FontSize',16)
% set(gca,'FontSize',12, 'LineWidth',1.2, 'XGrid','on')
% grid on
% box on

%% 辅助函数必须放在文件末尾
function points = linspace2D(start, end_, n)
    x = linspace(start(1), end_(1), n);
    y = linspace(start(2), end_(2), n);
    points = [x' y'];
end