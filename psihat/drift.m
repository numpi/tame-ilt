function d=drift_my(T,C)
%drift of a fluid queue
%
% d=drift(T,C)

n=length(T);
[L U]=gthlu(T,ones(n,1),zeros(n,1));
%assertEqual(U(end,:),zeros(1,n));
xi=zeros(1,n);xi(1,end)=1;xi=xi/L;
xi=xi/(xi*ones(n,1));

if isvector(C)
    d=xi*diag(C)*ones(n,1);
elseif ismatrix(C)
    if isequal(size(C,1),size(C,2))
        d=xi*C*ones(n,1);
    else
        warning('C is not a square matrix')
        d=xi*C*ones(n,1);
    end
else
    error('C is not a matrix')
end
