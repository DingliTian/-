%二维SSH模型——完全开放边界条件下

N=8;
M=8;

%比例关系
t1=1/4;     %t=w/v t<(1/3)——拓扑；t>(1/3)——平凡
v=1;        %胞间跃迁强度
w=v*t1;     %胞内跃迁强度


%比例关系
t2=0;
J=v*t2;     %NNN

state=4;
T0=[0,w,w,0;w,0,J,w;w,J,0,w;0,w,w,0];
Tx=zeros(state);
Tx(2,1)=v;
Tx(4,3)=v;
Ty=zeros(state);
Ty(1,3)=v;
Ty(2,4)=v;

H00=kron(eye(N),T0)+kron(diag(ones(1,N-1),1),Tx)+kron(diag(ones(1,N-1),-1),Tx');
H01=kron(eye(N),Ty);

H=kron(eye(M),H00)+kron(diag(ones(1,M-1),1),H01)+kron(diag(ones(1,M-1),-1),H01');

[V,D]=eig(H);
Ei=diag(D);

% 绘制能量和格点的图像
X=[1:4*N*N];  %或者写成——X=1:1:4*N*N;

hold on 

line([1,4*N*N],[0,0],'LineWidth',1,'linestyle','--','color','r');%零能量出画虚线
scatter(X,Ei);

xlabel('Lattice site');
ylabel('E');
