clc;
clear;


% 参数设置
w=1;            %baonei
v=3;            %baojian

J=1;

h=zeros(4);
g=zeros(4);

N=20;    %总的原胞个数
E=zeros(4*N);

%x方向为周期边界条件 两种取值范围1、（-pi，pi）；2、（0，2pi）

% x=0:pi/200:2*pi; 

x=-pi:pi/200:pi; 

for ii=1:length(x)        
    k=x(ii);    

    h(1,2)=w+v*exp(1i*k);
    h(1,4)=w;
    h(2,3)=w;
    h(4,3)=w+v*exp(1i*k);
    H=h+h';


    g(3,1)=J*exp(1i*k);
    g(3,2)=v;
    g(4,1)=v;
    g(4,3)=J*exp(-1i*k);

    matrix = kron(eye(N),H) + kron(diag(ones(1,N-1),1),g) + kron(diag(ones(1,N-1),-1),g');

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
plot(x,E,'k')