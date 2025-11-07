function [finpsi] = PBCevo(psi,gate1,gate2,gatepbc,L)
 dim1=size(gate1);numgate1=dim1(3);dim2=size(gate2);numgate2=dim2(3);
 I=eye(sqrt(dim2(2)));
 sam1=zeros(L/2,1);sam2=zeros(L/2,1);sam3=zeros(L,1);sam4=zeros(L,1);
 for j=1:L
     sam3(j)=randi([1,numgate1]);
     sam4(j)=randi([1,numgate1]);
 end
 for j=1:L/2
     sam1(j)=randi([1,numgate2]);
     sam2(j)=randi([1,numgate2]);
 end
 for j=1:(L/2)
     if j==1
         oddgate=gate2(:,:,sam1(j));
     end
     if j>1
         randgate=gate2(:,:,sam1(j));
         oddgate=kron(oddgate,randgate);
     end
 end
 
 for j=1:(L/2)
     if j==1
         evengate=kron(I,gate2(:,:,sam2(j)));
     elseif j==(L/2)
         evengate=kron(evengate,I);
     else
         evengate=kron(evengate,gate2(:,:,sam2(j)));
     end
 end
 
 for j=1:(L-1)
     if j==1
         h1=kron(gatepbc(:,:,(3*sam2(L/2)-2),1),I);
         h2=kron(gatepbc(:,:,(3*sam2(L/2)-1),1),I);
         h3=kron(gatepbc(:,:,(3*sam2(L/2)),1),I);
     elseif j==(L-1)
         h1=kron(h1,gatepbc(:,:,(3*sam2(L/2)-2),2));
         h2=kron(h2,gatepbc(:,:,(3*sam2(L/2)-1),2));
         h3=kron(h3,gatepbc(:,:,(3*sam2(L/2)),2));
     else
         h1=kron(h1,I);
         h2=kron(h2,I);
         h3=kron(h3,I);
     end
 end
 h=(h1+h2+h3);
 H=expm(-1i*pi/2*h);
 evengate=H*evengate;
 for j=1:L
     if j==1
         sgate1=gate1(:,:,sam3(j));
     else
         sgate1=kron(sgate1,gate1(:,:,sam3(j)));
     end    
 end
 
  for j=1:L
     if j==1
         sgate2=gate1(:,:,sam4(j));
     else
         sgate2=kron(sgate2,gate1(:,:,sam4(j)));
     end    
  end
 
  totgate=sgate2*evengate*sgate1*oddgate;
  finpsi=totgate*psi;
finpsi=finpsi/norm(finpsi);
end

