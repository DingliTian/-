%拓扑角态只出现在完全的开放边界条件下出现，
clc;
clear;

% 参数设置
aerfa=5;
berta=4;

wy = 1.0;         % y方向的内单元跃迁
wx = aerfa*wy;         % x方向的内单元跃迁

vx = berta*wx;     % x方向的跨单元跃迁
vy = berta*wy;     % y方向的跨单元跃迁

J=0;
N=10;       %x方向上的原胞个数
M=N;       %y方向上的原胞个数
state=4;    %原胞内所包含的原子个数的控制参量


% H=zeros(state*N*M,state*N*M);
%原胞内部跃迁
% for
%{
    1.原胞内的哈密顿量单元——T0
    2.X方向上的原胞和原胞之间的哈密顿量单元——Tx
    3.Y方向上的原胞和原胞之间的哈密顿量单元——Ty
%}
%通过张量积构造完整的哈密顿量
T0=[0,wx,wy,0;
    wx,0,J,wy;
    wy,J,0,wx;
    0,wy,wx,0];
% 角态位置 821,780 ,及就是零模态中开始和结尾得两个态
% Tx=zeros(state);
% Tx(1,2)=vx;
% Tx(3,4)=vx;
% 
% Ty=zeros(state);
% Ty(1,3)=vy;
% Ty(2,4)=vy;

Tx=zeros(state);
Tx(2,1)=vx;
Tx(4,3)=vx;

Ty=zeros(state);
Ty(3,1)=vy;
Ty(4,2)=vy;

H00=kron(eye(N),T0)+kron(diag(ones(1,N-1),1),Tx)+kron(diag(ones(1,N-1),-1),Tx');
H01=kron(eye(N),Ty);
H=kron(eye(M),H00)+kron(diag(ones(1,M-1),1),H01)+kron(diag(ones(1,M-1),-1),H01');

% E=zeros(4*N); %哈密顿量特征值矩阵
% W=zeros(4*N); %哈密顿量特征向量矩阵

[W,E]=eig(H);

%将特征值从对角矩阵E中提取出来，放入一个列向量E。

e=diag(E);
e1=sort(abs(e));

%寻找终端态
edgeStateIndices = find(abs(e) < 1e-9); % 寻找接近零能的本征值索引

edgeStates = W(:, edgeStateIndices); % 对应的终端态

% jiaostate=zeros(N*2,M*2);%按照原胞位置存储边缘态本征矢的值。


for i = 1 : length(edgeStateIndices)

    hold on
    
    %要随时调整
    subplot(length(edgeStateIndices)/2,length(edgeStateIndices)/2,i);

    W2=W(:,edgeStateIndices(i));

    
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
        jiaostate=[jiaostate;jiaostate1];
        j=j+1;
    end
    pcolor(abs(jiaostate).^2);

    colorbar
    shading flat;

    drawnow; % 更新图形显示
    pause(0.3); % 暂停一小段时间，以便于看到图形
end
