function transform = inverse_laplace_euler(F, ts, M);
% Laplace transform inversion using the Euler method with 2m+1 nodes
% F may be a matrix. The function must be real-valued.
% see e.g. A Unified Framework for Numerically Inverting Laplace Transforms.. INFORMS Journal on Computing, vol. 18, No. 4, 2006, pp. 408-421
%
% uses vpa with the current setting of digits()

if not(exist('m', 'var'))
    M = 32;
end

% nodes generation from McLure's code on Matlab Central
bnml = @(n, z) prod((vpa(n)-(z-vpa(1:z)))./vpa(1:z));

xi = [vpa(0.5), ones(1, M), zeros(1, M-1), vpa(2)^-M];
xi = vpa(xi);
for k = 1:M-1
    xi(2*M-k + 1) = xi(2*M-k + 2) + vpa(2)^-M * bnml(M, k);
end
k = 0:2*M; % Iteration index
vpapi = vpa(sym(pi));
beta = vpa(M)*log(vpa(10))/3 + 1i*vpapi*vpa(k);
eta  = (1-mod(k, 2)*vpa(2)) .* xi;

for j = 1:length(ts)
    for k = 1:length(beta)
        if j==1 && k==1 %we cannot preallocate until we have computed the first F, because we need to know the size
            first_result = eta(k)*F(beta(k)/ts(j));
            transform = vpa(zeros([size(first_result) length(ts)]));
            transform(:,:,j) = first_result;
        else
            transform(:,:,j) = transform(:,:,j) + eta(k)*F(beta(k)/ts(j));
        end
    end
    transform(:,:,j) = real(transform(:,:,j)) * vpa(10)^(vpa(M)/3)/ts(j);
end
