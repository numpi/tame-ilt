function [ee, n] = ErrorExpapprox(method,Z)
% Calculate the error of |\LT{Dirac Approximant}-exp(z)| on the domain Z
%
% method is a vector of methods
% Z is the set of support points in the complex plane

bool_verbose = true;

lun = length(method);
ee=zeros(lun,1);
n=zeros(lun,1);

for jj=1:lun
    expZ = exp(Z);
    R = zeros(size(Z), 'like', Z);
    for i = 1:length(method(jj).w)
        R = R + method(jj).w(i)  ./ (method(jj).beta(i)-Z);
        R = R + method(jj).w(i)' ./ (method(jj).beta(i)'-Z); % include conjugate weights explicitly
    end
    R = R/2;
    err = double(abs(expZ - R));
    ee(jj) = max(err,[],'all');
    n(jj) = method(jj).n;
    if bool_verbose
        fprintf('%d ',n(jj)); % standard verbosity
        %fprintf('%d %d \n',jj, n(jj)); % for debug
    end  
end

if bool_verbose
    fprintf('\n')
end

end