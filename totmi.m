function [output] = totmi(psi,n,L)
output=0;
for j=1:(L)
    output=output+TMI(psi,j,n,L);
  
end

