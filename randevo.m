function [finpsi] = randevo(psi,gate,L)
dim=size(gate);numgate=dim(3);I=eye(sqrt(dim(2)));II=eye(dim(2));
%odd=zeros(dim(2)^(L/2),dim(2)^(L/2));
%even=zeros(dim(2)^(L/2),dim(2)^(L/2));
for i=1:1:L-1
    
sam=randi([1,(numgate-3)]);
randgate=gate(:,:,sam);
if i==1
    allgate=kron(randgate,I);
for j=1:L-3
    allgate=kron(allgate,I);
end
end
if i>1
    gatei=I;
    for j=1:L-2
        if j==i-1
            gatei=kron(gatei,randgate);
        else
            gatei=kron(gatei,I);
        end
    end
    allgate=allgate*gatei;
end
end
finpsi=allgate*psi;
w=0;
for ii=1:size(finpsi)
    w=w+finpsi(ii)^2;
end
finpsi=finpsi/sqrt(w);
end



