clear
%abc and cab
fid=fopen('datadis.txt','w+');
fia=fopen('dataasy.txt','w+');
fit=fopen('datatmi.txt','w+');fic=fopen('datacorr.txt','w+');
totstep=5;
tic
a=[1 0 0]';b=[0 1 0]';c=[0 0 1]';
n=3;L=6;totime=5;
dis=zeros(totime,1);asy=zeros(totime,1);corr=zeros(totime,1);tmi=zeros(totime,1);
na=[1 0 0;0 0 0;0 0 0];nb=[0 0 0;0 1 0;0 0 0];nc=[0 0 0;0 0 0;0 0 1];

abcorr=mult_kr(na,nb,nc)+mult_kr(nc,na,nb);
abc=1/sqrt(6)*(kron(a,b)*2+kron(b,c)+kron(c,a));ABC=abc*abc';

totdis=zeros(totime,1);totasy=zeros(totime,1);tottmi=zeros(totime,1);totcorr=zeros(totime,1);

[gate1,gate2,gatepbc] = getgate(40,60); % needed gates
for step=1:totstep

psi=inirand('imag',L,n); %random states

asy(1)=EA(psi,n,L); %asymmetry
dis(1)=distance(ABC,psi,n,L); %Frobenius distance
corr(1)=threecorr(abcorr,psi,n,L); % correlator
tmi(1)=totmi(psi,n,L); %TMI

for t=1:(totime-1)
trypsi=PBCevo(psi,gate1,gate2,gatepbc,L); %sampling

    

if distance(ABC,trypsi,n,L)< dis(t) %judgement
    asy(t+1)=EA(trypsi,n,L);
    dis(t+1)=distance(ABC,trypsi,n,L);
    corr(t+1)=threecorr(abcorr,trypsi,n,L);
    tmi(t+1)=totmi(trypsi,n,L);
    psi=trypsi;
    
else
    dis(t+1)=dis(t);
    asy(t+1)=asy(t);
    corr(t+1)=corr(t);
    tmi(t+1)=tmi(t);
end

if mod(t,100)==0
	disp(t+1);
end

end
for j=1:totime
    if abs(imag(tmi(j)))<10^(-14)
        tmi(j)=real(tmi(j));
    end
end
disp('The step is')
disp(step);
totdis=totdis+dis;
totasy=totasy+asy;
tottmi=tottmi+tmi;
totcorr=totcorr+corr;

end

totdis=totdis/totstep;
totasy=totasy/totstep;
tottmi=tottmi/totstep;
totcorr=totcorr/totstep;

disp('end');
for i=1:totime
    fprintf(fid,'%g\n',totdis(i));
    fprintf(fia,'%g\n',totasy(i));
    fprintf(fit,'%g\n',tottmi(i));
    fprintf(fic,'%g\n',totcorr(i));
end


toc

quit




