function p = psimatrix(Q, c)

assert(all(double(c) == sort(double(c), 'ascend')));

if isa(Q, 'sym')
    q = parameters_vanilla(Q(end:-1:1, end:-1:1), diag(c(end:-1:1)));
    p = q.Psi(end:-1:1, end:-1:1);
else
    q = parameters_accurate(Q(end:-1:1, end:-1:1), diag(c(end:-1:1)));
    p = q.Psi(end:-1:1, end:-1:1);
end