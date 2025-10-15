function [mu0, mu1, mu2] = moments_AW(method)
% Compute the moments of the Dirac Approximant of the Abate-Whitt method
% 
% this function uses the theoretical formula of 
% [article, Definition 4.5]
% [Thesis, Proposition 3.13, pag 49]
%

w = vpa(method.w);
beta = vpa(method.beta);

mu0 = double(sum( real(w ./ beta) ));
mu1 = double(sum( real(w ./ beta.^2) ));
mu2 = double(sum( real(2*w ./ beta.^3) ));

end


