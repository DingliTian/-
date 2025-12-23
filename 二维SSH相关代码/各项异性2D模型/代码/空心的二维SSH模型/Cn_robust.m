clc;
clear;

%正方形一条边上所具有的原胞个数
N=5;
%总原胞个数
M=6+4*(N-2);

% M=2*N+2*(N-2);
% H01=zeros(2*M);


Cax=4.7e-9;
Cay=Cax;
Cbx=33e-9;
Cby=100e-9;

L=10e-6;

Cn=0:100e-9/200:100e-9;

%基础矩阵
h01=diag([Cax,Cbx,Cax]);

h02=diag([Cay,Cby,Cay]);
h03=diag([Cay,Cby]);

%补充矩阵
h1=diag([Cax,Cbx]);
h2=diag([Cay,Cby]);

H1=h01;
H2=h02;
H3=h03;

for i=1:N-2
    H1=blkdiag(H1,h1);
    H2=blkdiag(H2,h2);
    H3=blkdiag(H3,h2);
end

H0=blkdiag(H1,H2,H1,H3);

H01=diag(diag(H0),1);

H01(1,2*M)=Cay;

w0=1/sqrt((Cax+Cay+Cbx+Cby)*L);
for i=1:length(Cn)
    C=Cn(i);

    H01(1,2)=H01(1,2)+C;

    H01(2*N-1,2*N)=H01(2*N-1,2*N)+C;
    H01(2*N-1+5,2*N+5)=H01(2*N-1+5,2*N+5)+C;
    H01(2*N-1+2*5,2*N+2*5)=H01(2*N-1+2*5,2*N+2*5)+C;
    H01(1,2*M)=H01(1,2*M)+C;

    H01(2*N,2*N+1)=H01(2*N,2*N+1)+C;
    H01(2*N+5,2*N+1+5)=H01(2*N+5,2*N+1+5)+C;
    H01(2*N+2*5,2*N+1+2*5)=H01(2*N+2*5,2*N+1+2*5)+C;

    H=H01+H01';
     
    Jn=((Cax+Cay+Cbx+Cby)-1/(L*(w0)^2))*eye(2*M)+H;
    [~,D]=eig(Jn);
    Ei(:,i)=diag(D);

end
    figure(1)
    hold on
    plot(Cn,Ei);