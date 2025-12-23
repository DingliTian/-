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

N=100;    %总的原胞个数
E=zeros(4*N);

%x方向为周期边界条件 两种取值范围1、（-pi，pi）；2、（0，2pi）

% x=0:pi/200:2*pi; 

x=-pi:pi/200:pi; 

for ii=1:length(x)        
    k=0;    

    h(1,2)=w_x+v_x*exp(-1i*k);
    h(1,4)=w_y;
    h(2,3)=w_y;
    h(4,3)=w_x+v_x*exp(-1i*k);
    H=h+h';

    g(1,2)=v_y;
    g(2,3)=v_y;
    
    matrix = kron(eye(N),H) + kron(diag(ones(1,N-1),1),g) + kron(diag(ones(1,N-1),-1),g');

%   E(:,ii)=eig(matrix); 
    [V,e]=eig(matrix);
    E(:,ii)=diag(e);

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
% plot(x,E,'k')

W2=V;

state=4;
a=zeros(2,2);
jiaostate=[];
j=1;

while   j<=N/2          %给第j大层填入数值（一个大层由两个小层组成）。
    jj=1;
    jiaostate1=[];
    while  jj<=N/2      %给第j大层中的，第jj个大原胞填入数值。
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
pcolor(abs(jiaostate).^2);

colorbar
shading flat;

drawnow; % 更新图形显示
pause(0.3); % 暂停一小段时间，以便于看到图形