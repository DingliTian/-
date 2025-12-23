%拓扑角态只出现在完全的开放边界条件下出现，
clc;clear;

N=4;       %x方向上的原胞个数
M=N;       %y方向上的原胞个数

t=1;            %分别在x，y方向与tx，ty参数交替出现(相当于胞间跃迁)
tx=0.5*t;         %x方向的跃迁参数(相当于胞内跃迁)
ty=0.5*t;         %y方向的跃迁参数(相当于胞内跃迁)

state=4;    %原胞内所包含的原子个数的控制参量

T0=[0, tx,0,ty;
    tx,0, t,0;
    0, t, 0,t;
    ty,0, t,0];

Tx=zeros(state);
Tx(2,1)=t;
Tx(3,4)=tx;

Ty=zeros(state);
Ty(1,4)=t;
Ty(2,3)=ty;

H00=kron(eye(N),T0)+kron(diag(ones(1,N-1),1),Tx)+kron(diag(ones(1,N-1),-1),Tx');
H01=kron(eye(N),Ty);
H=kron(eye(M),H00)+kron(diag(ones(1,M-1),1),H01)+kron(diag(ones(1,M-1),-1),H01');


[~,E]=eig(H);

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