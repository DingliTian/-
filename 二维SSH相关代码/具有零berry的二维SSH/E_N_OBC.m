%拓扑角态只出现在完全的开放边界条件下出现，
clc;
clear;

w=1;        %胞内跃迁强度
v=5;        %胞间跃迁强度 % w/v=1/5时在，开放边界条件下可以看到明显的边缘态

% J=v/2;      %引进次临近耦合强度
J=0;

N=10;       %x方向上的原胞个数
M=N;       %y方向上的原胞个数

derta=1e-4; %电子密度分布时候引入得参数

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
% T0=[0,w,w,0;
%     w,0,0,w;
%     w,0,0,w;
%     0,w,w,0];

% %胞内双耦合
% T0=[0,w,w, J;
%     w,0,J,w;
%     w,J,0,w;
%     J,w,w,0];

% % 胞内单耦合
% T0=[0,w,w, J;
%     w,0,0,w;
%     w,0,0,w;
%     J,w,w,0];
% % 或
% T0=[derta,w,w,0;w,derta,0,w;w,0,-derta,w;0,w,w,-derta];
% T0=[0,w,0,w;
%     w,0,w,0;
%     0,w,0,w;
%     w,0,w,0];
% 
% Tx=zeros(state);
% Tx(1,2)=v;
% Tx(3,4)=v;
% 
% Ty=zeros(state);
% Ty(1,4)=v;
% Ty(2,3)=v;
%% 原子顺序定义为：  1 2     且坐标零点从左上角开始，x轴向右，y轴向下；
%                   3 4     此时在态分布填充时候用jiaostate=[jiaostate;jiaostate1];
T0=[0,w,w,0;
    w,0,J,w;
    w,J,0,w;
    0,w,w,0];

Tx=zeros(state);
Tx(2,1)=v;
Tx(4,3)=v;

Ty=zeros(state);
Ty(3,1)=v;
Ty(4,2)=v;

H00=kron(eye(N),T0)+kron(diag(ones(1,N-1),1),Tx)+kron(diag(ones(1,N-1),-1),Tx');
H01=kron(eye(N),Ty);
H=kron(eye(M),H00)+kron(diag(ones(1,M-1),1),H01)+kron(diag(ones(1,M-1),-1),H01');

% E=zeros(4*N); %哈密顿量特征值矩阵
% W=zeros(4*N); %哈密顿量特征向量矩阵

[W,E]=eig(H);

%将特征值从对角矩阵E中提取出来，放入一个列向量E。

e=diag(E);
e1=sort(abs(e));

% X=[1:4*N*N];  %或者写成——
X=1:1:4*N*N;
% subplot(3,3,5);
% subplot(1,1,1);
hold on
line([1,4*N*N],[0,0],'LineWidth',0.5,'linestyle','--','color','r');%零能量出画虚线
% for i=X
%     if e(i) < 1e-4
%        scatter(i,e(i)/v,'r');
%     end
%     scatter(i,e(i)/v);
% end

scatter(X,e);
xlabel('Lattice site');
ylabel('E');