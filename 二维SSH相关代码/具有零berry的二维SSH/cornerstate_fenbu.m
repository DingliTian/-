%拓扑角态只出现在完全的开放边界条件下出现，
clc;
clear;

w=1;        %胞内跃迁强度
v=5;        %胞间跃迁强度


J=0;      %引进次临近耦合强度

N=10;       %x方向上的原胞个数
M=N;       %y方向上的原胞个数

% derta=1e-4; %电子密度分布时候引入得参数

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
% T0=[0,w,0,w;
%     w,0,w,0;
%     0,w,0,w;
%     w,0,w,0];

% T0=[derta,w,w,0;
%     w,derta,0,w;
%     w,0,-derta,w;
%     0,w,w,-derta];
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

% %将特征值从对角矩阵E中提取出来，放入一个列向量E。
% 
% e=diag(E);
% e1=sort(abs(e));
% %寻找终端态
% edgeStateIndices = find(abs(e) < 1e-9); % 寻找接近零能的本征值索引
% 
% edgeStates = W(:, edgeStateIndices); % 对应的终端态

% jiaostate=zeros(N*2,M*2);%按照原胞位置存储边缘态本征矢的值。


for k=1

    a=zeros(2,2);
    jiaostate=[];
%% 给定要观察的态的位置
    W2=W(:,190);

%第一版的位点填充代码
    j=1;
    while   j<=M          %给第j大层填入数值（一个大层由两个小层组成）。
        
        jiaostate1=[];
        jj=1;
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
%     jiaostate(2*N+1,:)=0;
%     jiaostate(:,2*M+1)=0;

% %第二版的位点填充代码
%     for j=1:M
%         jiaostate1=[];
%         for jj=1:N
%     
%             a=[W2(1) W2(2);
%                W2(3) W2(4)];
%     
%             jiaostate1=[jiaostate1,a];
%             W2=W2(state+1:end);
%         end
%         
%         jiaostate=[jiaostate1;jiaostate];
%     end

% % %不对应填充，按顺序诺列情况
%     n=1;
%     for i=1:2*N
%         for j=1:2*N
%     
%             jiaostate(i,j)=W2(n);
%             n=n+1;
%     
%         end
%     end
    figure(1)
    imagesc(abs(jiaostate).^2);     %imagesc(c)——将数组c中的数据显示为图像。
                                    % c是一个mxn的矩阵， 则绘制也会绘制出一个mxn的像素网络，
                                    % 每个像素点的颜色值对应 C 中的一个元素 
%     axis xy; % 避免Y轴反向
%     xlim([1 2*N]);
%     Y=2*N:-1:1;
%     ylim(Y);
    colorbar
    shading flat;

%     drawnow; % 更新图形显示
% pause(0.3); % 暂停一小段时间，以便于看到图形
end