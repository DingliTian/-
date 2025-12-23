%拓扑角态只出现在完全的开放边界条件下出现，
clc;clear;

aerfa=5;
berta=4;

%% 耦合参数
% aerfa=1;    %非对称性C2——2DSSH模型参数
% berta=7;

wy=1;        %wi胞内跃迁强度
wx=aerfa*wy;

vx=berta*wx; %yi胞间跃迁强度
vy=berta*wy;

J=0;
%% 模型大小

N=10;       %x方向上的原胞个数
M=N;       %y方向上的原胞个数
%% 主代码
state=4;    %原胞内所包含的原子个数的控制参量


T0=[0,wx,wy,0;
    wx,0,J,wy;
    wy,J,0,wx;
    0,wy,wx,0];

% 知乎给胞间跃迁的晶格矩阵

Tx=zeros(state);
Tx(2,1)=vx;
Tx(4,3)=vx;

Ty=zeros(state);
Ty(1,3)=vy;
Ty(2,4)=vy;
% %% 自己思考后认为的正确的！！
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



% H(1,4*N*M-2)=vx;
% H(3,4*N*M)=vx;
% H(1,4*N*M-1)=vy;
% H(2,4*N*M)=vy;
% 
% H(4*N*M-2,1)=vx;
% H(4*N*M,3)=vx;
% H(4*N*M-1,1)=vy;
% H(4*N*M,2)=vy;

% E=zeros(4*N); %哈密顿量特征值矩阵
% W=zeros(4*N); %哈密顿量特征向量矩阵

[W,E]=eig(H);

%将特征值从对角矩阵E中提取出来，放入一个列向量E。

e=diag(E);
e1=sort(abs(e));
%% 散点图绘制

figure
hold on
% X=[1:4*N*N];  %或者写成——
X=1:1:4*N*N;
% subplot(3,3,5);
subplot(1,1,1);
line([1,4*N*N],[0,0],'LineWidth',0.5,'linestyle','--','color','r');%零能量出画虚线
% for i=X
%     if e(i) < 1e-4
%        scatter(i,e(i)/v,'r');
%     end
%     scatter(i,e(i)/v);
% end
figure(1)
scatter(X,e);
xlabel('Lattice site');
ylabel('E');
ylim([min(e) max(e)])


% %寻找终端态
% edgeStateIndices = find(abs(e) < 1e-9); % 寻找接近零能的本征值索引
% 
% edgeStates = W(:, edgeStateIndices); % 对应的终端态
% 
% jiaostate=zeros(N*2,M*2);%按照原胞位置存储边缘态本征矢的值。
% 
% 
% %% 特殊态与系统晶格的一一对应
% 
% for k=1
% 
%     a=zeros(2,2);
%     jiaostate2=[];
%     jiaostate3=[];
%     
% %% 
%     
%     W2=W(:,202);
% 
%        n=1;
%     for i=1:2*N
%         for j=1:2*N
%     
%             jiaostate3(i,j)=W2(n);
%             n=n+1;
%     
%         end
%     end
% 
%     j=1;
% 
%     while   j<=M          %给第j大层填入数值（一个大层由两个小层组成）。
%         jj=1;
%         jiaostate1=[];
%         while  jj<=N      %给第j大层中的，第jj个大原胞填入数值。
%             for ii=1:4      %填入矩阵a中
%                 a(ii)=W2(ii);
%             end
%             jiaostate1=[jiaostate1,a']; %将矩阵a从左到右排列，
% 
%             W2=W2(state+1:end);%
%             jj=jj+1;
%         end
%         jiaostate2=[jiaostate2;jiaostate1];
%         j=j+1;
%     end
% 
%  
% 
%     figure(2)
%     pcolor(abs(jiaostate2).^2);
% 
%     colorbar
%     shading flat;
% 
%     figure(3)
%     pcolor(abs(jiaostate3).^2);
% 
%     colorbar
%     shading flat;
% 
%     drawnow; % 更新图形显示
%     pause(0.3); % 暂停一小段时间，以便于看到图形
% end