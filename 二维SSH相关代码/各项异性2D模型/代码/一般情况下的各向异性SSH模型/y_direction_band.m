clc;
clear;


% 参数设置
aerfa=5;
berta=4;

w_y = 1.0;         % y方向的内单元跃迁
w_x = aerfa*w_y;         % x方向的内单元跃迁

v_x = berta*w_x;     % x方向的跨单元跃迁
v_y = berta*w_y;     % y方向的跨单元跃迁

h=zeros(4);
g=zeros(4);

N=40;    %总的原胞个数
E=zeros(4*N);

%y方向为周期边界条件  两种取值范围1、（-pi，pi）；2、（0，2pi）
% y=0:pi/200:2*pi; 
y=-pi:pi/200:pi;

for ii=1:length(y)        
    k=y(ii);    

    h(1,2)=w_x;
    h(1,4)=w_y++v_y*exp(-1i*k);
    h(2,3)=w_y++v_y*exp(-1i*k);
    h(4,3)=w_x;
    H=h+h';

    g(1,2)=v_x;
    g(4,3)=v_x;
    
    matrix = kron(eye(N),H) + kron(diag(ones(1,N-1),1),g) + kron(diag(ones(1,N-1),-1),g');

    %{
    边缘态矩阵的构造形式  https://zhuanlan.zhihu.com/p/122985998 

    K = kron(A,B) 返回矩阵 A 和 B 的 Kronecker 张量积。如果 A 是 m×n 矩阵，
    而 B 是 p×q 矩阵，则 kron(A,B) 是通过获取 A 元素与矩阵 B 元素之间的所有可能
    积而形成的一个 m*p×n*q 矩阵。

    diag(v,0)——对于向量v，生成一个以其元素输入到对角线的元素的对角阵；
    diag(v,1)——对于向量v，将其元素输入到对角线上方紧邻的对角位置；
    diag(v,-1)——对于向量v，将其元素输入到对角线下方紧邻的对角位置；

    ones(1, N-1)生成一个元素个数为N-1的行向量，向量元素全为1；
    eye(n)返回一个主对角线元素为 1 且其他位置元素为 0 的 n×n 单位矩阵；

    b = diag(A)——对于矩阵，将矩阵A的对角元素以向量b的形式输出；
    %}

    E(:,ii)=eig(matrix); 

end

% % 标出简并的边缘态。
% for i = 1:4*N
% 
%     if i == N || i == N+1
%         plot(y,E(i,:),'-r','LineWidth',3);
%     else  
%     if i == 3*N || i ==3*N+1
%         plot(x,E(i,:),'-r','LineWidth',3);
%          
%     else
% 
%         plot(x,E(i,:),'-k','LineWidth',1);
%         hold on;
% 
%     end
%     end
% end
% % 
%不标记边缘态，直接画出全部
plot(y,E,'k')