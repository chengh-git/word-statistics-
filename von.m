function [s] = von(rho)
[U, S, V] = svd(rho);
eigen = diag(S);
s=-sum(eigen.*log(eigen));
end

