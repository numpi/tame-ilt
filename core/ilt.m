function fT = ilt(fhat, T, method)
% Compute the inverse laplace transform of fhat in T
%
% fT = ilt(fhat, T, method)
%
% method is a struct with members method.w and method.beta
%
% The method assumes that f is a real-valued function, to exploit symmetry
% of the points beta with respect to the imaginary axis (often implied
% in the method)
%
% fhat may return matrix or vector entries. T must be scalar.
%
% If either method or T is vpa, the transform is then computed with vpa. 

fT = 0;
for i = 1:length(method.w)
    fT = fT + method.w(i) * fhat(method.beta(i)/T);    
end
fT = real(fT) / T;
