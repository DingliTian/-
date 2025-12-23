clc;clear;

%定义跃迁参数

t=2;            %分别在x，y方向与tx，ty参数交替出现(相当于胞间跃迁)
tx=0.5*t;         %x方向的跃迁参数(相当于胞内跃迁)
ty=1.5*t;         %y方向的跃迁参数(相当于胞内跃迁)
           

%定义变量变化取值
x=-pi:pi/100:pi; 
y=-pi:pi/100:pi; 

%对哈密顿量预分配空间
h=zeros(4);


for ii=1:201                        % 指数函数使用i表示了复数，所以用ii定义循环变量，或者用别的字母
    kx=x(ii);         
    for jj=1:201
        ky=y(jj);

        %根据K空间中哈密顿量的形式构建矩阵，只需要构造"哈密顿矩阵核"的形式，哈密顿矩阵核只描述系统中的重复原胞所包含的原子的情况。


        %{
        一个原胞中的原子编号顺序不会影响能带结果。虽然这是一件
        显而易见的事情，，也就是说，不论是(a,b,c,d)还是(a,b,d,c)，
        虽然矩阵形式不一样，但是结果是一样的。
        两种形式分别为：
        1.
        h(1,2)=tx+t*exp(-1i*kx);
        h(1,3)=ty+t*exp(-1i*ky);
        h(2,4)=ty+t*exp(-1i*ky);
        h(3,4)=tx+t*exp(-1i*kx);
        
        2.
        h(1,2)=tx+t*exp(-1i*kx);
        h(1,4)=ty+t*exp(-1i*ky);
        h(2,3)=ty+t*exp(-1i*ky);
        h(3,4)=tx+t*exp(1i*kx);

        %}

%         h(1,2)=tx+t*exp(-1i*kx);
%         h(1,3)=ty+t*exp(-1i*ky);
%         h(2,4)=ty+t*exp(-1i*ky);
%         h(3,4)=tx+t*exp(-1i*kx);

        h(1,2)=tx+t*exp(-1i*kx);
        h(1,4)=ty+t*exp(-1i*ky);
        h(2,3)=ty+t*exp(-1i*ky);
        h(3,4)=tx+t*exp(1i*kx);

        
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