%拓扑角态只出现在完全的开放边界条件下出现，
clc;
clear;

N=4;       %x方向上的原胞个数
M=N;       %y方向上的原胞个数

t=2;            %分别在x，y方向与tx，ty参数交替出现(相当于胞间跃迁)
tx=0.2*t;         %x方向的跃迁参数(相当于胞内跃迁)
ty=0.8*t;         %y方向的跃迁参数(相当于胞内跃迁)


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



[W,E]=eig(H);

%将特征值从对角矩阵E中提取出来，放入一个列向量E。

e=diag(E);
e1=sort(abs(e));

%寻找终端态
edgeStateIndices = find(abs(e) < 1e-9); % 寻找接近零能的本征值索引

edgeStates = W(:, edgeStateIndices); % 对应的终端态

% jiaostate=zeros(N*2,M*2);%按照原胞位置存储边缘态本征矢的值。

for k=1

    a=zeros(2,2);
    jiaostate=[];
%% 给定要观察的态的位置
    W2=W(:,36);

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
%         jiaostate=[jiaostate;jiaostate1];
%         j=j+1;
%     end
%% 
    for j=1:M
        jiaostate1=[];
        for jj=1:N
    
            a=[W2(1) W2(2);
               W2(3) W2(4)];
    
            jiaostate1=[jiaostate1,a'];
            W2=W2(state+1:end);
        end
        
        jiaostate=[jiaostate;jiaostate1];
    end
    
    figure
    xlim([1 2*N]);
    ylim([1 2*N]);
    pcolor(abs(jiaostate).^2);
    colorbar
    shading flat;

%     drawnow; % 更新图形显示
% pause(0.3); % 暂停一小段时间，以便于看到图形
end