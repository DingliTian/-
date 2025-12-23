%拓扑角态只出现在完全的开放边界条件下出现，
clc;clear;

N=6;       %x方向上的原胞个数
M=6;       %y方向上的原胞个数
k=1;

lamda=0.5;

w=k*(1+lamda);        %胞内跃迁强度
v=k*(1-lamda);        %胞间跃迁强度 % w/v=1/5时在，开放边界条件下可以看到明显的边缘态



% J=v;      %引进次临近耦合强度
J=v;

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



T0=[0,w,0,w;
    w,0,w,J;
    0,w,0,w;
    w,J,w,0];

Tx=zeros(state);
Tx(1,2)=v;
Tx(3,4)=v;

Ty=zeros(state);
Ty(1,4)=v;
Ty(3,2)=v;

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
figure(1)
hold on
line([1,4*N*N],[0,0],'LineWidth',0.5,'linestyle','--','color','r');%零能量出画虚线
for i=X
    if abs(e(i)) < 1e-15
       scatter(i,e(i),'red');
    else
       scatter(i,e(i),'black');
    end
end

% scatter(X,e);
xlabel('Lattice site');
ylabel('E');