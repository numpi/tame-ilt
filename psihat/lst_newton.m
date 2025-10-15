function psi = lst_newton(T, c, s, tol);
% LST of the matrix Psi, via Newton (alg. 4 in BOT08)

if not(exist('tol', 'var'))
    tol = eps;
end

c = c(:);
assert(all(c == sort(c, 'ascend')));

m = length(T);
nnr = sum(c<0); %number of negative rates
nzr = sum(c==0);
npr = sum(c>0);

Ts = T - s*eye(m);
Qs = Ts(c~=0,c~=0) - (Ts(c~=0,c==0) / Ts(c==0,c==0))*Ts(c==0,c~=0); 
% in the BOT paper, Qs is defined without the abs(), but it seems a bug.
Qs = diag(abs(c(c~=0)))  \ Qs;

cc = c(c~=0);
minus = cc<0;
plus = cc>0;

psi = zeros(npr, nnr);
psiold = 1;
while norm(psiold-psi)/norm(psi) > 10*m*tol
    psiold = psi;
    psi = lyap(Qs(plus,plus)+psi*Qs(minus,plus), Qs(minus,minus)+Qs(minus,plus)*psi, Qs(plus,minus)-psi*Qs(minus,plus)*psi);
end
