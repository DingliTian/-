%拓扑角态只出现在完全的开放边界条件下出现，
clc;
clear;

% % 参数设置
% aerfa=4;
% berta=5;

% wy = 1.0;         % y方向的内单元跃迁
% wx = aerfa*wy;         % x方向的内单元跃迁
% 
% vx = berta*wx;     % x方向的跨单元跃迁
% vy = berta*wy;     % y方向的跨单元跃迁

aerfa=5;    %非对称性C2——2DSSH模型参数
berta=4;

wy=1;        %wi胞内跃迁强度
wx=aerfa*wy;

vx=berta*wx; %yi胞间跃迁强度
vy=berta*wy;

J=0;

N=10;       %x方向上的原胞个数
M=N;       %y方向上的原胞个数

state=4;    %原胞内所包含的原子个数的控制参量

T0=[0,wx,wy,0;
    wx,0,J,wy;
    wy,J,0,wx;
    0,wy,wx,0];
% 

Tx=zeros(state);
Tx(2,1)=vx;
Tx(4,3)=vx;

Ty=zeros(state);
Ty(1,3)=vy;
Ty(2,4)=vy;
% 
% Tx=zeros(state);
% Tx(2,1)=vx;
% Tx(4,3)=vx;
% 
% Ty=zeros(state);
% Ty(3,1)=vy;
% Ty(4,2)=vy;

H00=kron(eye(N),T0)+kron(diag(ones(1,N-1),1),Tx)+kron(diag(ones(1,N-1),-1),Tx');
H01=kron(eye(N),Ty);
H=kron(eye(M),H00)+kron(diag(ones(1,M-1),1),H01)+kron(diag(ones(1,M-1),-1),H01');

[W,E]=eig(H);

%从"n_E_SSH2D_non_isotropic"函数中挑选要显示的态
W2=W(:,203);


a=zeros(2,2);
jiaostate=[];
j=1;

while   j<=M          %给第j大层填入数值（一个大层由两个小层组成）。
    jj=1;
    jiaostate1=[];
    while  jj<=N      %给第j大层中的，第jj个大原胞填入数值。
        for ii=1:4      %填入矩阵a中
            a(ii)=W2(ii);
        end
        jiaostate1=[jiaostate1,a']; %将矩阵a从左到右排列，

        W2=W2(state+1:end);%
        jj=jj+1;
    end
    jiaostate=[jiaostate1;jiaostate];
    j=j+1;
end


% [x, y] = meshgrid(1:2*N, 1:2*M);
% 
% x = x(:);
% y = y(:);
% 
% figure;
% 
% scatter(x, y, 4*N*M, jiaostate, 'filled');  % 50是绘制格点的大小
% colorbar;  % Show color scale
% colormap(gray);  % 将颜色映射设置为灰度
% 
% % 设置坐标轴范围和纵横比
% axis equal;
% axis off;

imagesc(abs(jiaostate).^2);

colorbar
shading flat;

drawnow; % 更新图形显示
pause(0.3); % 暂停一小段时间，以便于看到图形