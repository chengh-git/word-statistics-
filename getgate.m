function [gate1,gate2,gatepbc] = getgate(singlevalue,gatevalue)
na=[1 0 0;0 0 0;0 0 0];nb=[0 0 0;0 1 0;0 0 0];nc=[0 0 0;0 0 0;0 0 1];
I=eye(3);x=[0 1 1;1 0 1;1 1 0];H=[1 1 1;1 exp(2*pi*1i/3) exp(4*pi*1i/3);1 exp(4*pi*1i/3) exp(2*pi*1i/3)]/sqrt(3);
za=[1 0 0;0 -1 0;0 0 -1];zb=[-1 0 0;0 1 0;0 0 -1];zc=[-1 0 0;0 -1 0;0 0 1];
inigate2=zeros(9,9,6);getpbc=zeros(3,3,18,2);gatereal=zeros(3,3,4);
ax=kron(na,x);bx=kron(nb,x);cx=kron(nc,x);
xa=kron(x,na);xb=kron(x,nb);xc=kron(x,nc);
ai=kron(na,I);bi=kron(nb,I);ci=kron(nc,I);
ia=kron(I,na);ib=kron(I,nb);ic=kron(I,nc);
anot=ax+bi+ci;bnot=bx+ai+ci;cnot=cx+ai+bi;
nota=xa+ib+ic;notb=xb+ia+ic;notc=xc+ia+ib;
anot=expm(-1i*pi/2*anot);bnot=expm(-1i*pi/2*bnot);cnot=expm(-1i*pi/2*cnot);
nota=expm(-1i*pi/2*nota);notb=expm(-1i*pi/2*notb);notc=expm(-1i*pi/2*notc);
inigate2(:,:,1)=anot;inigate2(:,:,2)=bnot;inigate2(:,:,3)=cnot;
inigate2(:,:,4)=nota;inigate2(:,:,5)=notb;inigate2(:,:,6)=notc;
II=kron(I,I);
% II=expm(-1i*pi/2*II);
if gatevalue==6
    gate2=zeros(9,9,6);gate2(:,:,1:6)=inigate2;
else
    gate2=zeros(9,9,gatevalue);gate2(:,:,1:6)=inigate2;
    for j=7:gatevalue
        gate2(:,:,j)=II;
    end
end
    
getpbc(:,:,1,1)=x;getpbc(:,:,1,2)=na;getpbc(:,:,2,1)=I;getpbc(:,:,2,2)=nb;getpbc(:,:,3,1)=I;getpbc(:,:,3,2)=nc;
getpbc(:,:,4,1)=x;getpbc(:,:,4,2)=nb;getpbc(:,:,5,1)=I;getpbc(:,:,5,2)=na;getpbc(:,:,6,1)=I;getpbc(:,:,6,2)=nc;
getpbc(:,:,7,1)=x;getpbc(:,:,7,2)=nc;getpbc(:,:,8,1)=I;getpbc(:,:,8,2)=na;getpbc(:,:,9,1)=I;getpbc(:,:,9,2)=nb;

getpbc(:,:,10,1)=na;getpbc(:,:,10,2)=x;getpbc(:,:,11,1)=nb;getpbc(:,:,11,2)=I;getpbc(:,:,12,1)=nc;getpbc(:,:,12,2)=I;
getpbc(:,:,13,1)=nb;getpbc(:,:,13,2)=x;getpbc(:,:,14,1)=na;getpbc(:,:,14,2)=I;getpbc(:,:,15,1)=nc;getpbc(:,:,15,2)=I;
getpbc(:,:,16,1)=nc;getpbc(:,:,16,2)=x;getpbc(:,:,17,1)=na;getpbc(:,:,17,2)=I;getpbc(:,:,18,1)=nb;getpbc(:,:,18,2)=I;

if gatevalue==6
    gatepbc=zeros(3,3,18,2);gatepbc(:,:,1:18,:)=getpbc;
else
    gatepbc=zeros(3,3,gatevalue*3,2);gatepbc(:,:,1:18,:)=getpbc;
    for j=19:gatevalue*3
        gatepbc(:,:,j,1)=I;gatepbc(:,:,j,2)=I;
    end
end

x1=expm(-1i*pi/2*x);I1=expm(-1i*pi/2*I);
za1=expm(-1i*pi/2*za);zb1=expm(-1i*pi/2*zb);zc1=expm(-1i*pi/2*zc);
gatereal(:,:,1)=x1;gatereal(:,:,2)=za1;gatereal(:,:,3)=zb1;gatereal(:,:,4)=zc1;

if singlevalue==4
    gate1=gatereal;
else
    gate1=zeros(3,3,singlevalue);gate1(:,:,1:4)=gatereal;
    for j=5:singlevalue
        gate1(:,:,j)=I;
    end
end
        

end

