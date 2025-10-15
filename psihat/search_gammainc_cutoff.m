function N = search_gammainc_cutoff(x, epsilon)
% finds N such that gammainc(x, N+1) < epsilon < gammainc(x, N)

M = 1;
while(gammainc(x, 2*M) > epsilon)
    M = 2*M;
end
a = M;
b = 2*M;
while b-a > 1
    c = ceil(a+b)/2;
    if gammainc(x, c) > epsilon
        a = c;
    else
        b = c;
    end
end
N = a;