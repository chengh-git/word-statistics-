function [output] = TMI(psi,site,n,L)


rho=psi*psi';bas=eye(n);I=eye(n);output=0;

if site==L-1
    
    rabc=ptracepbc3(rho,n,L,2);
elseif site==L
        rabc=ptracepbc3(rho,n,L,1);
else
    rabc=ptrace3(rho,site,n,L);
end
rab=zeros(n^2,n^2,n);rac=zeros(n^2,n^2,n);rbc=zeros(n^2,n^2,n);
Rab=zeros(n^2,n^2);Rac=zeros(n^2,n^2);Rbc=zeros(n^2,n^2);
ra=zeros(n,n,n);rb=zeros(n,n,n);rc=zeros(n,n,n);
Ra=zeros(n,n);Rb=zeros(n,n);Rc=zeros(n,n);
for j=1:n
    rab(:,:,j)=kron(eye(n^2),bas(j,:))*rabc*kron(eye(n^2),bas(:,j));
    Rab=Rab+rab(:,:,j);
    rac(:,:,j)=kron(kron(eye(n),bas(j,:)),eye(n))*rabc*kron(kron(eye(n),bas(:,j)),eye(n));
    Rac=Rac+rac(:,:,j);
    rbc(:,:,j)=kron(bas(j,:),eye(n^2))*rabc*kron(bas(:,j),eye(n^2));
    Rbc=Rbc+rbc(:,:,j);
end

for j=1:n
    ra(:,:,j)=kron(eye(n),bas(j,:))*Rab*kron(eye(n),bas(:,j));
    Ra=Ra+ra(:,:,j);
    rb(:,:,j)=kron(eye(n),bas(j,:))*Rbc*kron(eye(n),bas(:,j));
    Rb=Rb+rb(:,:,j);
    rc(:,:,j)=kron(bas(j,:),eye(n))*Rac*kron(bas(:,j),eye(n));
    Rc=Rc+rc(:,:,j);
end
% output=output+von(Ra)+von(Rb)+von(Rc)+von(rabc)-von(Rab)-von(Rac)-von(Rbc);
output=output+renyi2(Ra)+renyi2(Rb)+renyi2(Rc)+renyi2(rabc)-renyi2(Rab)-renyi2(Rac)-renyi2(Rbc);
    
 

end

