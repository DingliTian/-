clc;clear;

%定义跃迁参数

aerfa=1;
berta=7;

wy=1;        %wi胞内跃迁强度
wx=aerfa*wy;

vx=berta*wx; %yi胞间跃迁强度
vy=berta*wy;

J=wx;
%定义变量变化取值
x=-pi:pi/100:pi; 
y=-pi:pi/100:pi; 

%对哈密顿量预分配空间
h=zeros(4);


for ii=1:201                        % 指数函数使用i表示了复数，所以用ii定义循环变量，或者用别的字母
    kx=x(ii);         
    for jj=1:201
        ky=y(jj);

        h(1,2)=wx+vx*exp(-1i*kx);     % 指数的表示——e^(ix) => exp(1i*x) 
        h(1,4)=wy+vy*exp(-1i*ky);
        h(2,3)=wy+vy*exp(-1i*ky);
        h(3,4)=wx+vx*exp(1i*kx);
        h(1,3)=J;
%         h(2,4)=J;
        H=h+h';

        E=eig(H);  %求哈密顿量的特征值，并将其存储在列向量E中返回。

        %因为一个原胞有四个原子，所有画出的能带图应该也有四个能带
        %该系统中，能谱和两个方向的K值有关，因此一个矩阵只能表示一个原子的能带情况。

        %分别定义四个原子能带矩阵，并赋值。

        E1(ii,jj)=E(1);
        E2(ii,jj)=E(2);
        E3(ii,jj)=E(3);
        E4(ii,jj)=E(4);
        
    end
end
EMAX=max(max(E1));
EMIN=min(min(E4));
[X,Y]=meshgrid(x,y);

%基于向量 x 和 y 中包含的坐标返回二维网格坐标。
% X 是一个矩阵，每一行是 x 的一个副本；Y 也是一个矩阵，每一列是 y 的一个副本。
% 坐标 X 和 Y 表示的网格有 length(y) 个行和 length(x) 个列。
%x,y的取值范围，步调尽量相同。

surf(X,Y,E1); 
hold on
surf(X,Y,E2);
surf(X,Y,E3);%画下能带
surf(X,Y,E4);
hold off
shading interp;  %使更光滑
xlabel('kx');
ylabel('ky');