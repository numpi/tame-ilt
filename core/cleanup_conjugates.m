function cleanmethod = cleanup_conjugates(method, tol)
% remove conjugate (or almost-conjugate) poles and weights
%
% cleanmethod = cleanup_conjugates(method)
%
% method may be a structarray.

if not(exist('tol', 'var'))
    tol = 0;
end

% initialize as old method, to preserve other metadata of the struct
cleanmethod = method;

for k = 1:length(method)

    beta = method(k).beta;
    w = method(k).w;
    
    duplicates = false(size(beta));
    
    for i = 1:method(k).n
        for j = 1:i-1
            if abs(beta(j) - conj(beta(i))) <= tol && abs(w(j) - conj(w(i))) <= tol
                % i is a duplicate of j, we remove it and double the weight
                % of j
                if imag(beta(j)) >= 0 
                    % choose j if it has positive imaginary part
                    duplicates(i) = true;
                    w(j) = 2*w(j);
                else
                    % otherwise choose i
                    duplicates(j) = true;
                    w(i) = 2*w(i);
                end
            end
        end
    end
    cleanmethod(k).w = w(~duplicates);
    cleanmethod(k).beta = beta(~duplicates);
    cleanmethod(k).n = length(cleanmethod(k).w);
end
