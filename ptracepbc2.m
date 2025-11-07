 function [aftrho] = ptracepbc2(rho,n,L)

bas=eye(n);
I=eye(n);
for j=1:(L-2)
    a=zeros(n^(L-j),n^(L-j),n);
    if j==1
        r=rho;
    end
    for jj=1:n
        a(:,:,jj)=mult_kr(I,bas(jj,:),eye(n^(L-1-j)))*r*mult_kr(I,bas(:,jj),eye(n^(L-1-j)));
    end 
    r=a(:,:,1);
    for ii=2:n
        r=r+a(:,:,ii);
    end
end
aftrho=r;


end

