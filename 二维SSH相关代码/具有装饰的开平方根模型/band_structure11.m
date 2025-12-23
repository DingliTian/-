clc;
clear;


w=1;    %ta胞内跃迁；胞内NNN耦合
v=3;    %tb胞间跃迁；胞间NNN耦合

phi=linspace(0,pi,100);ky=0;kx=0;

A=w+v*exp(1i*kx);
B=w+v*exp(1i*ky);

E1=A+B;
E2=-A+B;
E3=A-B;
E4=-A-B;

   



%(pi,pi) → (pi, 0) kx=pi
%A=w-v
for i = 1:length(phi)

    ky=phi(i);

    E1(i)=w-v+sqrt((v*sin(ky))^2+(w+v*cos(ky))^2);
    E2(i)=-(w-v)+sqrt((v*sin(ky))^2+(w+v*cos(ky))^2);
    E3(i)=w-v-(sqrt((v*sin(ky))^2+(w+v*cos(ky))^2));
    E4(i)=-(w-v)-(sqrt((v*sin(ky))^2+(w+v*cos(ky))^2));

end
hold on;
phi2=linspace(pi,0,100);
plot(phi2,E1);
plot(phi2,E2);
plot(phi2,E3);
plot(phi2,E4);


%(pi,0) → (0,0)   ky=0
%E1=A+w+v E2=-A+w+v E3=A-w-v E4=-A-w-v
for i = 1:length(phi)

    kx=phi(i);

    E1(i)=w+v+sqrt((v*sin(kx))^2+(w+v*cos(kx))^2);
    E2(i)=w+v-sqrt((v*sin(kx))^2+(w+v*cos(kx))^2);
    E3(i)=-w-v+sqrt((v*sin(kx))^2+(w+v*cos(kx))^2);
    E4(i)=-w-v-sqrt((v*sin(kx))^2+(w+v*cos(kx))^2);

end
phi2=linspace(2*pi,pi,100);
plot(phi2,E1);
plot(phi2,E2);
plot(phi2,E3);
plot(phi2,E4);
%(0,0) → (pi,pi) 

for i = 1:length(phi)

    kx=phi(i);

    E1(i)=2*sqrt((v*sin(kx))^2+(w+v*cos(kx))^2);
    E2(i)=0;
    E3(i)=0;
    E4(i)=-2*sqrt((v*sin(kx))^2+(w+v*cos(kx))^2);

end
phi3=linspace(2*pi,3*pi,100);
plot(phi3,E1);
plot(phi3,E2);
plot(phi3,E3);
plot(phi3,E4);

xlim tight
xticks(0:pi:3*pi);
xticklabels({'M','Y','Γ','M'});
