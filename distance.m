function [output] = distance(abc,psi,n,L)

output=0;
rho=psi*psi';

for i=1:(L)
    if i==L
        r=ptracepbc2(rho,n,L);
        linshi=r-abc;
        output=output+norm(linshi,"fro");
    else
    r=ptrace(rho,i,n,L);
    linshi=r-abc;
    output=output+norm(linshi,"fro");
    end
end

end

