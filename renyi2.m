function [s] = renyi2(rho)
rho2=rho*rho;
r=trace(rho2);
s=-log(r);
end

