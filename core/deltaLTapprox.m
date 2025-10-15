function R = deltaLTapprox(x,method,c)
% plot the Laplace Transform of the Dirac Approximant
% f_n(x) = sum_k w(k)  / (beta(k) + x);
%
% method is a struct representing an Abate-Whitt method, 
% with entries w (weight), beta (noddes) which are row vectors (1,n)
%
% x, R are column vectors (m,1)
% c is a modifier
%    c=0 sum  w*exp(-bx) 
%    c=1 sum Re( w*exp(-bx) ) % standard option
%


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

R = zeros(size(x), 'like', x);
for i = 1:length(method.w)
    R = R + method.w(i) ./ (method.beta(i)+x);
    R = R + method.w(i)' ./ (method.beta(i)'+x); % include conjugate weights explicitly
end
R = R/2;

if c == 1
    R = real(R);
end

end
