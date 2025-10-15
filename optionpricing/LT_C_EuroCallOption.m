function [LTC] = LT_C_EuroCallOption(qq, Spot, K, rate, sigma)
% Implementation of Laplace Transform of the European Call Option
%
% S      is the asset price 
% qq     is the frequency domain variable, relative to time tau
% K      is the strike price
%        so at T_max the gain from the stock is S-E 
% rate   is a parameter, interest rate
% sigma  is a parameter, volatility


% Useful quantities
sig=(sigma^2)/2; 
ratesig = rate-sig;
Disc_gamma = sqrt(ratesig^2 + 2*sigma^2*(rate+qq));

% gamma_p >= 0 >= gamma_n, are the solution of a quadratic equation
% arising from the Laplace Transform of the Black-Scholes PDE
% gamma_p is gamma_1    >= 0
% gamma_n is gamma_2    <= 0
gamma_p = (-ratesig + Disc_gamma) / sigma^2;
gamma_n = (-ratesig - Disc_gamma) / sigma^2;
gamma_diff = Disc_gamma / sig; 
% obseve that: gamma_diff = gamma_p - gamma_n = Disc_gamma / sig

% A_p is A_1
% A_n is A_2
%%% version 1
%{
A_p = (gamma_n./(rate+qq) - (gamma_n-1)./qq) * E^(1-gamma_p) / gamma_diff;
A_n = (gamma_p./(rate+qq) - (gamma_p-1)./qq) * E^(1-gamma_n) / gamma_diff;

if (Spot<=E)
    LTC = A_p * Spot^gamma_p;
else
    LTC = A_n * Spot^gamma_n + E./qq - E./(rate+qq);
end
%}

%%% version 2, to avoid A_n and A_p overflow/underflow
%%{
B_p = (gamma_n./(rate+qq) - (gamma_n-1)./qq) / gamma_diff;
B_n = (gamma_p./(rate+qq) - (gamma_p-1)./qq) / gamma_diff;

if (Spot<=K)
    LTC = B_p * K * (Spot/K)^gamma_p;
else
    LTC = B_n * K * (Spot/K)^gamma_n + Spot./qq - K./(rate+qq);
end
%}

end



