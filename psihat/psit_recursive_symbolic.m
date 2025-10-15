function [psi psilower psidiffs psideriv] = psit_recursive(Q, c, ts, epsilon)
% compute psi and psi_n with the recursive algorithm from [Bean Nguyen Poloni
% MAM10]
%
% Q: transition matrix; c = rates, sorted ascending
% ts: a list of times t where one computes psi(t) and psi'(t)
% epsilon: accuracy
%
% returns:
% psi(:,:,k) = Psi(ts(k))
% psilower(:,:,k) is a lower bound for psi(:,:,k) obtained with incomplete
% gamma functions
% psideriv(:,:,k) = Psi'(ts(k))
% psidiffs are the coefficients called \Psi^minus_n in [BNP], starting from
% 1 (\Psi^minus_0 = 0 anyway, all sums in that paper should have started
% from 1)

if not(exist('epsilon', 'var'))
    epsilon = 10^(-33);
end

ts = ts(:);
tmax = max(ts);

m = length(Q);

assert(all(c == sort(c, 'ascend')));
c = c(:); % makes sure c is a column vector
nnr = sum(c<0);
npr = sum(c>=0);

lambda = max(-diag(Q));
assert(lambda >= max(-diag(Q)));

lambda = lambda * 1.1; % overshoots lambda, for even more safety

N = search_gammainc_cutoff(lambda*tmax, epsilon); % we do this with the non-symbolic lambda; it is unlikely to matter since it is an upper bound

lambda = vpa(lambda);

Q = vpa(Q);
% adjusts diagonal of Q
Q(1:m+1:end) = 0;
Q(1:m+1:end) = -sum(Q, 2);

P = 1/lambda * Q + eye(m);

plus = nnr+1:m; minus = 1:nnr;
psiinf = psimatrix(Q,c);
psi = vpa(zeros(npr, nnr, length(ts)));
psideriv = vpa(zeros(npr, nnr, length(ts)));

c = vpa(c);
Mu = -c(minus)' ./ (c(plus) - c(minus)'); %uses Matlab's "singleton expansion". Won't work on older Matlab versions.
% Mucomp = c(plus) ./ (c(plus) - c(minus)');
Mu_correction = c(plus) ./ (-c(minus))'; %transforms Mu to Mucomp = 1 .- Mu

psidiffs = vpa(zeros(npr, nnr, N));
%arithmetic to double instead of vpa
psidiffs(:,:,1) = P(plus, minus) .* Mu;
sum_psidiffs = psidiffs(:,:,1);

ts = vpa(ts);
tmax = vpa(tmax);

terms = exp(-lambda*ts);
% n==1 term
for k = 1:length(ts)
    psideriv(:,:,k) = terms(k) * psidiffs(:,:,1);
    terms(k) = terms(k) * (lambda*ts(k));
    psi(:,:,k) = terms(k) * sum_psidiffs;
end

for n = 2:N
    psidiffs(:,:,n) = P(plus,plus)*(psidiffs(:,:,n-1)) + ...
        (Mu_correction.*psidiffs(:,:,n-1))*P(minus,minus);

    % main recursion
    for k = 2:n-1
        psidiffs(:,:,n) = psidiffs(:,:,n) + (Mu_correction.*psidiffs(:,:,k-1))*P(minus,plus)*(psidiffs(:,:,n-k));
    end
    % change psi to psi^minus
    psidiffs(:,:,n) = psidiffs(:,:,n) .* Mu;

    sum_psidiffs = sum_psidiffs + psidiffs(:,:,n);
    % update the computed values of psi(t) with the new term
    for k = 1:length(ts)
        psideriv(:,:,k) = psideriv(:,:,k) + terms(k) * psidiffs(:,:,n);
        terms(k) = terms(k) * (lambda*ts(k)) / n;
        psi(:,:,k) = psi(:,:,k) + terms(k) * sum_psidiffs;
    end
    
    fprintf('.');

    if all(all((psiinf - sum_psidiffs)* (1-igamma(n+1,lambda*tmax)/gamma(vpa(n+1)))  < epsilon)) %that sucks because of the subtraction, but gammainc does not work for symbolic arguments
        break;
    end
end

psideriv = psideriv * lambda;

fprintf(' (%d steps of the recursion for psit_recursive)\n', n+1); %includes a "trivial step" n=0
%correct psi with the "tail of the series" weighted with psiinf
for k = 1:length(ts)
    psi(:,:,k) = psi(:,:,k) + psiinf * (1-igamma(n, lambda*ts(k))/gamma(vpa(n)));
end

if nargout > 1
    psilower = vpa(zeros(npr, nnr, length(ts)));
    % also provides a lower bound with a different method
    coeffs = exp(-lambda*ts);
    coeffs = coeffs*lambda .* ts;
    for idx = 1:length(ts)
        for k = 1:n
            psilower(:,:,idx) = psilower(:,:,idx) + psidiffs(:,:,k) * (1-igamma(k, lambda*ts(idx)) / gamma(vpa(k)));
            coeffs(idx) = coeffs(idx) * lambda* ts(idx);
        end
    end
end
