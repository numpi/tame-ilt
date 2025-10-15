function y = deltapprox(x,method,c)
% approximate the Dirac delta with exponential sum
% f_n(x) = sum_k w(k) * exp(- beta(k) * x);
%
% method is a struct representing an Abate-Whitt method, 
% with entries w (weight), beta (noddes) which are row vectors (1,n)
%
% w, beta are row vectors (1,n), nodes and weights of an Abate-Whitt method
% x, y are column vectors (m,1)
% c is a modifier
%    c=0 sum  w*exp(-bx) 
%    c=1 sum Re( w*exp(-bx) ) % standard option

if ~isvector(x)
    error('Input x is not a vector');
end
if isrow(x)
    x = x.';
end




% optional argument for real part
if nargin <=3
    c=1; % if not specified, to the real part
end

M = - x * method.beta;
M = exp(M); % entry-wise exp, not expm !
y = M * (method.w).'; % non conj transpose

if c == 1
    y = real(y);
end

end
