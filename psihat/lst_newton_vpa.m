function psi = lst_newton_vpa(T, c, s, dig, tol)
% LST of the matrix Psi, via Newton (alg. 4 in BOT08)
% uses VPA, and O(n^6) sylv rather than lyap()

% variable precision with vpa
digitsOld = digits();
if ~exist('dig','var')
    digits(32); % standard number of digits
else
    digits(dig);
end

if not(exist('tol', 'var'))
    tol = 10^(-dig);
end

c = c(:);
assert(all(c == sort(c, 'ascend')));

m = length(T);
nnr = sum(c<0); %number of negative rates
nzr = sum(c==0);
npr = sum(c>0);

c = vpa(c,dig);
T = vpa(T,dig);
T = T - diag(T*ones(length(T),1)); %corrects diagonal elements

Ts = T - s*eye(m);
Qs = Ts(c~=0,c~=0) - (Ts(c~=0,c==0) / Ts(c==0,c==0))*Ts(c==0,c~=0); 
% in the BOT paper, Qs is defined without the abs(), but it seems a bug.
Qs = diag(abs(c(c~=0)))  \ Qs;

cc = c(c~=0);
minus = cc<0;
plus = cc>0;

psi = vpa(zeros(npr, nnr),dig);
psiold = 1;
while norm(psiold-psi,inf)/norm(psi,inf) > 10*m*tol
    psiold = psi;
    psi = sylv_vpa(Qs(plus,plus)+psi*Qs(minus,plus), Qs(minus,minus)+Qs(minus,plus)*psi, -Qs(plus,minus)+psi*Qs(minus,plus)*psi);
end



% return to old value of digits for vpa
digits(digitsOld);


end



