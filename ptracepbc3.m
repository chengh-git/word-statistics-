function [aftrho] = ptracepbc3(rho,n,L,final)

bas=eye(n);
I=eye(n);
if final==1
    for j=1:(L-3)
        a=zeros(n^(L-j),n^(L-j),n);
        if j==1
            r=rho;
        end
        for jj=1:n
            a(:,:,jj)=mult_kr(eye(n^2),bas(jj,:),eye(n^(L-2-j)))*r*mult_kr(eye(n^2),bas(:,jj),eye(n^(L-2-j)));
        end 
    r=a(:,:,1);
        for ii=2:n
            r=r+a(:,:,ii);
        end
    end
aftrho=r;

elseif final==2
        for j=1:(L-3)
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
    
end

