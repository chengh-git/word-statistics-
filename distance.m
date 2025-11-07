function [output] = distance(abc,psi,n,L)

output=0;
rho=psi*psi';
% siz=size(rho);
% disp(siz(1));
%a'

%for i=1:(L)
 %   if i==L
 %      r=ptracepbc2(rho,n,L);
 %       linshi=r-abc;
 %      output=output+norm(linshi,"fro");
 %  else
 %   r=ptrace(rho,i,n,L);
 %   linshi=r-abc;
 %  output=output+norm(linshi,"fro");
 %   end
%end

for i=1:2:(L-1)

    r=ptrace(rho,i,n,L);
    linshi=r-abc;
    output=output+norm(linshi,"fro");
    
end



end

