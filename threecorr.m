function [output] = threecorr(abc,psi,n,L)

output=0;I=eye(n);
na=[1 0 0;0 0 0;0 0 0];nb=[0 0 0;0 1 0;0 0 0];nc=[0 0 0;0 0 0;0 0 1];
for i=1:(L-2)
    if i==1
        corr=kron(abc,I);
        for j=1:(L-4)
            corr=kron(corr,I);
        end
        output=psi'*corr*psi;
    end
    
    if i>1
        corr=I;
        for j=1:(i-1)
            if j==(i-1)
                corr=kron(corr,abc);
            else
                corr=kron(corr,I);
            end
        end
        
        if i<(L-2)
            for j=i+3:L
                corr=kron(corr,I);
            end
            output=output+psi'*corr*psi;
        end
        
        if i==(L-2)
            output=output+psi'*corr*psi;
        end
    end
end    
    pbcorr1=mult_kr(nc,I,I,I,na,nb)+mult_kr(nb,I,I,I,nc,na);
    output=output+psi'*pbcorr1*psi;
    pbcorr2=mult_kr(nb,nc,I,I,I,na)+mult_kr(na,nb,I,I,I,nc);
    output=output+psi'*pbcorr2*psi;
end
            
            


