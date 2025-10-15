% copies Matlab's Sylv, but in VPA

function X = sylv(A,B,C)
[ma,na] = size(A);
[mb,nb] = size(B);

A = vpa(A);
B = vpa(B);
C = vpa(C);

K = vpa(zeros(ma*mb,na*nb));
jj = 1-nb:0;

EA = vpa(eye(na));

for i = 1:ma
        ik = i:na:(na*mb-na+i);
        K(ik,ik) = B.';
end

for i = 1:mb
        ik = 1+(i-1)*ma:i*ma;
        K(ik,ik) = K(ik,ik) + A;
end

X = vpa(zeros(na,mb));
X(:) = K\C(:);