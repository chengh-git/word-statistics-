function [output] = EA(psi,n,L)
na=[1 0 0;0 0 0;0 0 0];nb=[0 0 0;0 1 0;0 0 0];nc=[0 0 0;0 0 0;0 0 1];
rho=psi*psi';output=0;
oa2=kron(na,na);oa0=kron(nb,nb)+kron(nb,nc)+kron(nc,nc)+kron(nc,nb);
oa1=kron(na,nb)+kron(na,nc)+kron(nb,na)+kron(nc,na);
ob2=kron(nb,nb);ob0=kron(na,na)+kron(na,nc)+kron(nc,nc)+kron(nc,na);
ob1=kron(nb,na)+kron(nb,nc)+kron(na,nb)+kron(nc,nb);
oc2=kron(nc,nc);oc0=kron(na,na)+kron(na,nb)+kron(nb,nb)+kron(nb,na);
oc1=kron(nc,na)+kron(nc,nb)+kron(nb,nc)+kron(na,nc);
for j=1:L
    if j==L
        r1=ptracepbc2(rho,n,L);
        r2a=oa2*r1*oa2+oa1*r1*oa1+oa0*r1*oa0;
        r2b=ob2*r1*ob2+ob1*r1*ob1+ob0*r1*ob0;
        r2c=oc2*r1*oc2+oc1*r1*oc1+oc0*r1*oc0;
        EA=3*log(trace(r1^2))-log(trace(r2a^2))-log(trace(r2b^2))-log(trace(r2c^2));
        output=output+EA;
    else
        r1=ptrace(rho,j,n,L);
        r2a=oa2*r1*oa2+oa1*r1*oa1+oa0*r1*oa0;
        r2b=ob2*r1*ob2+ob1*r1*ob1+ob0*r1*ob0;
        r2c=oc2*r1*oc2+oc1*r1*oc1+oc0*r1*oc0;
        EA=3*log(trace(r1^2))-log(trace(r2a^2))-log(trace(r2b^2))-log(trace(r2c^2));
        output=output+EA;
    end
end
        
        


end

