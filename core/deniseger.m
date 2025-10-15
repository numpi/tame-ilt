function ft = deniseger(Lf, t)
% Lf: anonymous function for the Laplace transform calculation
% t: column vector of times from 0 to tmax
% ft: inverse transform (same size as t)
% 
% Code taken from: "Numerical Inversion of Laplace Transform for Time Resolved Thermal Characterization Experiment", 
% J. Toutain et al., 2011, https://doi.org/10.1115/1.4002777
nt= numel(t) ; dt= max(t) / (nt- 1);
% parameter settings
N = 8*nt; a = 44/ N;
% Numerical values of ␭ and ␤ (see Ref. [7] p. 29)
li= [0, 6.28318530717958, 12.5663706962589, 18.8502914166954, 25.2872172156717, 34.2969716635260, 56.1725527716607, 170.533131190126];
bi= [1, 1.00000000000004, 1.00000015116847, 1.00081841700481, 1.09580332705189, 2.00687652338724, 5.94277512934943, 54.9537264520382];
c = 2*1i*pi/ N ; li= a + 1i.*li; k = 0 : N ; %i = sqrt(-1)!
% the following line may be replaced by a loop on n = size(li) in order
% to avoid memory failure for huge values of nt = size(t)(\approx 10^6)
[k , li] = meshgrid(k , li);
s = (li+ c*k) / dt;
ft= real(Lf(s));
ft= 4*bi*ft/ dt;
ft(1) = 0.5*(ft(1) + ft(N + 1));
% discrete Fourier’s inversion
ft= ifft(ft(1 : N));
ft= real(exp(a.*(0 : nt- 1)).*(ft(1 : nt)));

