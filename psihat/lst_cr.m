function psihat = lst_cr(T, c, s, tol);
% LST of the matrix Psi, via CR (alg. 12 in BOT08)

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


Qs = Qs(end:-1:1, end:-1:1); %reverses states so that we use the same order as [BOT]
n = length(Qs);

cmod = c; cmod(c==0) = 1;
theta = max(-diag( diag(abs(cmod))\T ));

Ps = eye(n) + 1/theta * Qs;

Ps(1:npr,:) = 1/2*Ps(1:npr,:);

A0 = blkdiag(1/2*eye(npr),zeros(nnr));
A1 = zeros(n); A1(:, 1:npr) = Ps(:, 1:npr);
A2 = zeros(n); A2(:, npr+1:end) = Ps(:, npr+1:end);
A2_initial = A2;
B1 = A1;
while max(max(A0(:)),max(A2(:))) >= tol
   invs = (eye(n)-A1) \ [A0 A2];
   invA0 = invs(:, 1:n);
   invA2 = invs(:, n+1:end);
   [A0,A1,A2,B1] = deal(A0*invA0, A1+A0*invA2+A2*invA0, A2*invA2, B1+A0*invA2);
end
psihat = (eye(n)-B1) \ A2_initial;
psihat = psihat(1:npr, npr+1:end);

psihat = psihat(end:-1:1,end:-1:1); %undo states reversal