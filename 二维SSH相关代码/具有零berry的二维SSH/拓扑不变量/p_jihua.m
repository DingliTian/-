clc;clear;

%定义跃迁参数
T=linspace(0,2,50);     %比例因子

t=1;            %分别在x，y方向与tx，ty参数交替出现(相当于胞间跃迁)




a1=[1,0];
a2=[0,1];

X=[0,pi];
M=[pi,pi];


%对哈密顿量预分配空间
kx=pi;
ky=pi;

r4=[0 0 0 exp(-1i*dot(M,a1+a2));
    1 0 0 0;
    0 1 0 0;
    0 0 1 0;];


for i=1:length(T)
    T1=T(i);

    tx=T1*t;         %x方向的跃迁参数(相当于胞内跃迁)
    ty=T1*t;         %y方向的跃迁参数(相当于胞内跃迁)

    h=zeros(4);

    h(1,2)=tx+t*exp(-1i*kx);
    h(1,4)=ty+t*exp(-1i*ky);
    h(2,3)=ty+t*exp(-1i*ky);
    h(3,4)=tx+t*exp(1i*kx);

    H=h+h';
    [W,~]=eig(H);  %求哈密顿量的特征值，并将其存储在列向量E中返回。

    seta(i,:)=(1/(2*pi))*angle((W(:,1)')*r4*W(:,1));

end

figure(1)
scatter(T,seta);