function [psi] = inirand(input,L,n)

%psi=psi/norm(psi);
if strcmp(input,'imag')
    disp('Imag state is coming!!!');
    psi=2*rand(n,1)-1+1i*(2*rand(n,1)-1);
    for j=1:(L-1)
        p=2*rand(n,1)-1+1i*(2*rand(n,1)-1);
        psi=kron(psi,p);
    end
    psi=psi/norm(psi);
elseif strcmp(input,'real')
    disp('Real state is coming!!!');
    psi=2*rand(n,1)-1;
    for j=1:(L-1)
        p=2*rand(n,1)-1;
        psi=kron(psi,p);
    end
    psi=psi/norm(psi);
    
end


end

