clc 
clear
% 参数设置
aerfa=5;
berta=4;


w_y = 1;         % y方向的内单元跃迁
w_x = aerfa*w_y;   % x方向的内单元跃迁

% v_x = berta*w_x;     % x方向的跨单元跃迁
v_x = berta*w_x;     % x方向的跨单元跃迁
v_y = berta*w_y;     % y方向的跨单元跃迁


N=4;
M=N;

state=12;

T0=zeros(12);
T0(1,2)=w_x;
T0(2,3)=T0(1,2);
T0(7,8)=T0(1,2);
T0(8,9)=T0(1,2);

T0(1,5)=w_y;
T0(5,7)=T0(1,5);
T0(3,6)=T0(1,5);
T0(6,9)=T0(1,5);

T0(3,4)=v_x;
T0(9,10)=v_x;

T0(7,11)=v_y;
T0(9,12)=v_y;

Tx=zeros(12);
Tx(4,1)=v_x;
Tx(10,7)=v_x;

Ty=zeros(12);
Ty(11,1)=v_y;
Ty(12,3)=v_y;

H00=kron(eye(N),T0)+kron(diag(ones(1,N-1),1),Tx);
H01=kron(eye(N),Ty);
H02=kron(eye(M),H00)+kron(diag(ones(1,M-1),1),H01);
H=H02+H02';

[~,E]=eig(H);

figure(1);
X = 1 :1: 12*N*M;
scatter(X, diag(E));