function q=parameters_vanilla(T,C)
% gets the invariant distributions of a fluid queue with unit rates
%
% q=parameters_vanilla(T,nplus,nminus)
%
% q contains q.p0, q.v, q.Psi, q.V, q.K
%
% the inv.measure is p0*kron_delta(0)+v*exp(Kx)*V dx
% V=[C_+^{-1} Psi*C_-^{-1}]

dt=diag(T);
n=length(T);
assert(all(double(dt)<0)); %otherwise something wrong with the initial data
assert(all(double(T*ones(n,1))<sqrt(eps)));
c=diag(C);
assert(all(all(C==diag(c))));
nplus=sum(double(c)>0);
assert(all(double(c(1:nplus))>0));
nminus=n-nplus;

[H G E F]=sda_vanilla(T,C);
if norm(double(E))>sqrt(eps)
    error('parameters_vanilla:positiverecurrent','The model does not seem to be positive recurrent');
end
q.Psi=G;
plusIndex=1:nplus;
minusIndex=nplus+1:n;

Cplus=C(plusIndex,plusIndex);Cminus=C(minusIndex,minusIndex);
q.V=[inv(Cplus) q.Psi/abs(Cminus)];


q.K=inv(Cplus)*T(plusIndex,plusIndex)+q.Psi*inv(-Cminus)*T(minusIndex,plusIndex);
Ubar=T(minusIndex,minusIndex)+T(minusIndex,plusIndex)*q.Psi;
[dummy1 dummy2 v]=svd(Ubar');
pMinus=v(1:end,end);
alpha=pMinus'*(ones(nminus,1)-T(minusIndex,plusIndex)*(q.K\(q.V*ones(n,1))));
pMinus=pMinus/alpha;

q.p0=[zeros(1,nplus) pMinus'];
q.v=pMinus'*T(minusIndex,plusIndex);