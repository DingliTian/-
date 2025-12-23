%% 哈密顿量
clc;clear;
syms tx ty t kx ky

% s0=[1 0;0 1];
% s1=[0 1;1 0];
H=[0,tx + t*exp(-1i*kx),t + ty*exp(-1i*ky),0;tx + t*exp(1i*kx),0,0,ty + t*exp(-1i*ky);ty + t*exp(1i*ky),0,0,t + tx*exp(-1i*kx);0,ty + t*exp(1i*ky),t + tx*exp(-1i*kx),0];

hamiltonian=str2func(['@(tx,ty,t,kx,ky)' vectorize(H)]);
%% 数值求解贝里曲率和陈数
% 一般来说MATLAB计算得到的本征值直接从小到大排序，非常方便
% 但是有时候矩阵是厄米的，MATLAB求解本征值等却出现了很小的虚部，这时我们取实部然后排序

% 撒点数
num=100;
% kx范围
% [a1,b1]=deal(-4*sqrt(3)*pi/9,2*sqrt(3)*pi/9);
[n1,m1]=deal(-pi,pi);
% ky范围
% [a2,b2]=deal(-2*pi/3,2*pi/3);
[n2,m2]=deal(-pi,pi);

% 左闭右开,所以要取不到b1,所以写成b1-(b1-a1)/num
kx=linspace(n1,m1-(m1-n1)/num,num);
ky=linspace(n2,m2-(m2-n2)/num,num);

% 本征值为数
E1=zeros(num);
E2=zeros(num);

% 本征态为2*1的列矩阵
%为什么是四维矩阵？

vecs1=zeros(2,1,num,num);
vecs2=zeros(2,1,num,num);

Berry_curvature=zeros(num);
Chern_number0=zeros(num);

% 哈密顿量偏移大小，对矩阵求导时的变化量dk
delta=exp(-6);

% 定义函数
%将部分参数赋值
H=@(x,y) hamiltonian(1,1,2,x,y);

%分别计算dx和dy的哈密顿求导
H_delta_kx=@(x,y) (hamiltonian(1,1,2,x+delta,y)-hamiltonian(1,1,2,x,y))./delta;
H_delta_ky=@(x,y) (hamiltonian(1,1,2,x,y+delta)-hamiltonian(1,1,2,x,y))./delta;



for jj=1:num
    for ii=1:num
        [vecs,vals]=eig(H(kx(ii),ky(jj)));
        % 取实部排序
        [E,I]=sort(real(diag(vals)));
        E1(ii,jj)=E(1);
        E2(ii,jj)=E(2);
        E3(ii,jj)=E(3);
        E4(ii,jj)=E(4);

        % 对矩阵的列做同样的排序
        vecs=vecs(:,I);
        % 避免很小的虚部影响
        Berry_curvature1(ii,jj)=real(1j*((vecs(:,1)'*H_delta_kx(kx(ii),ky(jj))*vecs(:,2))*(vecs(:,2)'*H_delta_ky(kx(ii),ky(jj))*vecs(:,1))- ...
            (vecs(:,1)'*H_delta_ky(kx(ii),ky(jj))*vecs(:,2))*(vecs(:,2)'*H_delta_kx(kx(ii),ky(jj))*vecs(:,1)))/(E(1)-E(2))^2);

        Berry_curvature2(ii,jj)=real(1j*((vecs(:,1)'*H_delta_kx(kx(ii),ky(jj))*vecs(:,3))*(vecs(:,3)'*H_delta_ky(kx(ii),ky(jj))*vecs(:,1))- ...
            (vecs(:,1)'*H_delta_ky(kx(ii),ky(jj))*vecs(:,3))*(vecs(:,3)'*H_delta_kx(kx(ii),ky(jj))*vecs(:,1)))/(E(1)-E(3))^2);

        Berry_curvature3(ii,jj)=real(1j*((vecs(:,1)'*H_delta_kx(kx(ii),ky(jj))*vecs(:,4))*(vecs(:,4)'*H_delta_ky(kx(ii),ky(jj))*vecs(:,1))- ...
            (vecs(:,1)'*H_delta_ky(kx(ii),ky(jj))*vecs(:,4))*(vecs(:,4)'*H_delta_kx(kx(ii),ky(jj))*vecs(:,1)))/(E(1)-E(4))^2);

        Berry_curvature=Berry_curvature1+Berry_curvature2+Berry_curvature3;
      
        Chern_number0(ii,jj)=Berry_curvature(ii,jj)*(m1-n1)/num*(m2-n2)/num;
    end
end
[Y,X]=meshgrid(kx,ky);
Chern_number=sum(Chern_number0,'all')/(2*pi)

%% 3D贝里曲率
figure(2);
surface(X,Y,Berry_curvature)
shading interp
% 添加颜色条
colorbar

%% 2D贝里曲率
figure(3);
contourf(X,Y,Berry_curvature)
% 添加颜色条
colorbar