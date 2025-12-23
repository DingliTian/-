%拓扑角态只出现在完全的开放边界条件下出现，
clc;clear;

N=6;       %x方向上的原胞个数
M=N;       %y方向上的原胞个数

k=1;

lambda=-0.5;

kB=k*(1-lambda);    %胞间
kA=k*(1+lambda);    %胞内



%引进次临近耦合强度
J=kB;
% J=0;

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

T0=[0,kA,0,kA;
    kA,0,kA,0;
    0,kA,0,kA;
   kA,0,kA,0];

Tx=zeros(state);
Tx(1,2)=kB;
Tx(3,4)=kB;

Ty=zeros(state);
Ty(1,4)=kB;
Ty(2,3)=kB;

H00=kron(eye(N),T0)+kron(diag(ones(1,N-1),1),Tx)+kron(diag(ones(1,N-1),-1),Tx');
H01=kron(eye(N),Ty);
H=kron(eye(M),H00)+kron(diag(ones(1,M-1),1),H01)+kron(diag(ones(1,M-1),-1),H01');

for ii=1:M-1
    for jj=1:N-1
        %从右上向左下耦合的胞间耦合
        H(8+4*(jj-1)+4*N*(ii-1),8+4*(jj-1)+4*N*(ii-1)+2+4*(N-2))=J;
        H(8+4*(jj-1)+4*N*(ii-1)+2+4*(N-2),8+4*(jj-1)+4*N*(ii-1))=J;
%         从左上向右下耦合的胞间耦合
        H(3+4*(jj-1)+4*N*(ii-1),3+4*(jj-1)+4*N*(ii-1)+2+4*N)=J;
        H(3+4*(jj-1)+4*N*(ii-1)+2+4*N,3+4*(jj-1)+4*N*(ii-1))=J;
    end
end

% E=zeros(4*N); %哈密顿量特征值矩阵


[~,E]=eig(H);

%将特征值从对角矩阵E中提取出来，放入一个列向量E。

e=diag(E);
% e1=sort(e);

% X=[1:4*N*N];  %或者写成——
X=1:1:4*N*N;
% subplot(3,3,5);
% subplot(1,1,1);

% for i=X
%     if e(i) < 1e-4
%        scatter(i,e(i)/v,'r');
%     end
%     scatter(i,e(i)/v);
% end
% figure(1)
% scatter(X,e1);
figure(2)
scatter(X,e);

hold on
line([1,4*N*N],[0,0],'LineWidth',0.5,'linestyle','--','color','r');%零能量出画虚线
xlabel('Lattice site');
ylabel('E');