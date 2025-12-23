clc;
clear all;
format short
n=20;
u=-1.5;
x=100;
h=2*pi/x;
K=-pi:h:pi;
N=size(K,2);
H=zeros(n,n);
for j=1:N
    k=K(j);
    for i=1:n
       if mod(i,2)== 1
          H(i,i)=u+cos(k);
       end
       if mod(i,2)== 0
          H(i,i)=-u-cos(k); 
       end
    end
    for i=1:n-2
        if mod(i,2)==1
       H(i+2,i)=1/2 ;
        end
        if mod(i,2)==0
            H(i+2,i)=-1/2;
        end
    end
    for i=1:n-1
       if mod(i,2)==1
           H(i+1,i)=complex(0,sin(k));
       end
       if mod(i,2)== 0
          H(i+1,i) = 0+0.5i; 
       end
    end
    for i=1:n-3
       if mod(i,2)==1
           H(i+3,i)=0.5i;
       end
        if mod(i,2)==0
           H(i+3,i)=0; 
        end
    end
    for i =1:n-1
        if mod(i,2)== 1
       H(i,i+1) = complex(0,-sin(k));
        else
            H(i,i+1)=-0.5i;
        end    
    end
    for i=1:n-2
        if mod(i,2)==1
       H(i,i+2)= 1/2;
        else
            H(i,i+2)=-1/2;
        end
    end
    for i=1:n-3
       if mod(i,2)==1
          H(i,i+3)=-0.5i; 
       end
        if mod(i,2)==0
          H(i,i+3)=0; 
        end
    end
    H;
    [V,D]=eig(H);
     e=eig(H);
     m=size(e,1);
     while k==1
        C=cell(m,N); 
     end
     for i=1:m
     C(i,j)=e(i);
     end
end
for i=1:n
   plot(K,C(i,:));
   hold on
   grid on
end
xlim([-pi pi]);