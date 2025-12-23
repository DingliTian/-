%二维SSH模型——完全开放边界条件下
%胞间跃迁参数J的大小和能带的关系。

N=10;
M=10;

t1=0.05;    %t=w/v t<1-拓扑；t>1-平凡

v=1;        %胞间跃迁强度
w=t1*v;



state=4;    
J_val=linspace(0,v,201);   %胞内跃迁强度

Ei=zeros(4*M*N,length(J_val));
for i=1:201
    
    J=J_val(i);
    T0=[0,w,w,0;
        w,0,J,w;
        w,J,0,w;
        0,w,w,0];
    
    Tx=zeros(state);
    Tx(2,1)=v;
    Tx(4,3)=v;
    Ty=zeros(state);
    Ty(1,3)=v;
    Ty(2,4)=v;
    
    H00=kron(eye(N),T0)+kron(diag(ones(1,N-1),1),Tx)+kron(diag(ones(1,N-1),-1),Tx');
    H01=kron(eye(N),Ty);
    
    H=kron(eye(M),H00)+kron(diag(ones(1,M-1),1),H01)+kron(diag(ones(1,M-1),-1),H01');
    
    [V,D]=eig(H);
    Ei(:,i)=diag(D);
end
plot(J_val,Ei);