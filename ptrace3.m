function [aftrho] = ptrace3(rho,site,n,L)
%partial trace
%rho:initial state density matrix 
%site:site and site+1 are remaining sites traced
%n:local dimension
%L:chain length
%aftrho:n^2*n^2 reduced density matrix
%   此处显示详细说明
bas=eye(n);
I=eye(n);s1=site-1;s2=L-1-site;

if site==1
    for i=L:-1:4
        if i==L
            r=rho;
        end
        a=zeros(n^(i-1),n^(i-1),n);
        for j=1:n
            a(:,:,j)=kron(eye(n^(i-1)),bas(j,:))*r*kron(eye(n^(i-1)),bas(:,j));
        end 
        r=a(:,:,1);
        for ii=2:n
            r=r+a(:,:,ii);
        end
    end
    aftrho=r;
end

if site>1 && site<(L-2)
    for i=L:-1:(site+3)
        if i==L
            r1=rho;
        end
        a=zeros(n^(i-1),n^(i-1),n);
        for j=1:n
            a(:,:,j)=kron(eye(n^(i-1)),bas(j,:))*r1*kron(eye(n^(i-1)),bas(:,j));
        end 
        r1=a(:,:,1);
        for ii=2:n
            r1=r1+a(:,:,ii);
        end
    end
    
    for i=1:1:(site-1)
        if i==1
            r2=r1;
        end
        a=zeros(n^(site-i+2),n^(site-i+2),n);
        for j=1:n
            x=bas(j,:);y=bas(:,j);
            for jj=1:(site+2-i)
                x=kron(x,I);y=kron(y,I);
            end
            a(:,:,j)=x*r2*y;
        end
        r2=a(:,:,1);
        for ii=2:n
            r2=r2+a(:,:,ii);
        end
    end
    aftrho=r2;
            
end

if site==(L-2)
    for i=1:1:(site-1)
        if i==1
            r=rho;
        end
        a=zeros(n^(site-i+2),n^(site-i+2),n);
        for j=1:n
            x=bas(j,:);y=bas(:,j);
            for jj=1:(site+2-i)
                x=kron(x,I);y=kron(y,I);
            end
            a(:,:,j)=x*r*y;
        end
        r=a(:,:,1);
        for ii=2:n
            r=r+a(:,:,ii);
        end
    end
    aftrho=r;
end
    
end

