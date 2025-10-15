function q=parameters_accurate(T,C)
% gets the invariant distributions of a fluid queue with unit rates
%
% q=parameters_vanilla(T,C)
%
% q contains q.p0, q.v, q.Psi, q.V, q.K
%
% the inv.measure is p0*kron_delta(0)+v*exp(Kx)*V dx
% V=[C_+^{-1} Psi*C_-^{-1}]
%
% additionally, returns q.y1>0 and q.y2>=0 such that y1*K+y2=0.

dt=diag(T);
n=length(T);
assert(all(dt<0)); %otherwise something wrong with the initial data
assert(all(T*ones(n,1)<sqrt(eps)));
c=diag(C);
assert(all(all(C==diag(c))));
nplus=sum(c>0);
assert(all(c(1:nplus)>0));
nminus=n-nplus;

[H G E F]=sda_accurate(T,C);

q.Psi=G;
plusIndex=1:nplus;
minusIndex=nplus+1:nplus+nminus;
Cplus=C(plusIndex,plusIndex);Cminus=C(minusIndex,minusIndex);
q.V=[inv(Cplus) q.Psi/abs(Cminus)];


q.K=Cplus\T(plusIndex,plusIndex)+q.Psi*((-Cminus)\T(minusIndex,plusIndex));
Ubar=T(minusIndex,minusIndex)+T(minusIndex,plusIndex)*q.Psi;

if norm(E)>sqrt(eps)
    warning 'The model does not seem to be positive recurrent'
    return
end

[L,U]=gthlu(-Ubar,ones(nminus,1),zeros(nminus,1)); %LU factors of -U
assertEqual(U(end,:),zeros(1,nminus));
pMinus=zeros(1,nminus);pMinus(1,end)=1;pMinus=pMinus/L;

%invariant measure of the queue
%TODO: switch this computation to gthkernel()
[L U]=gthlu(-abs(inv(C))*T,ones(n,1),zeros(n,1));
assertEqual(U(end,:),zeros(1,n));
xi=zeros(1,n);xi(1,end)=1;xi=xi/L;
xiPlus=xi(1,plusIndex);xiMinus=xi(1,minusIndex);

q.y1=xiPlus;
q.y2=xiMinus*F*inv(-Cminus)*T(minusIndex,plusIndex);

%LU factors of -K
[L U]=gthlu(-q.K',q.y1',q.y2'); [L,U]=deal(U',L');

alpha=pMinus*(ones(nminus,1)+T(minusIndex,plusIndex)*(U\(L\q.V*ones(n,1))));
pMinus=pMinus/alpha;

q.p0=[zeros(1,nplus) pMinus];
q.v=pMinus*T(minusIndex,plusIndex);
