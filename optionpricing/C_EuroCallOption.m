function C = C_EuroCallOption(t, Spot, E, rate, sigma)
% Implementation of European Call Option
%
% Spot   is the asset price (also called S) 
% t      is the time 
%        t = T_max - tau_now
%        at time T_max the option matures, tau_now is the current time, 
%        and tau is the remaining time to maturity
% E      is the asset price upon maturity
%        so at T_max the gain from the stock is S-E 
% rate   is a parameter, interest rate
% sigma  is a parameter, volatility

% According to Shukla,Tomas (2007), this formula should be used for S <= E
% (???)


sig=(sigma^2)/2; 

% we use d_p >= d_n
d_p = (log(Spot/E) + (rate + sig)*t)/(sigma*sqrt(t));
d_n = (log(Spot/E) + (rate - sig)*t)/(sigma*sqrt(t));

% Value of the call option
C = Spot*gaussiancdf(d_p) - E*exp(-rate*t)*gaussiancdf(d_n);

end

% one can use built-in functions of the Statistic and Machine Learning Toolbox 
% normcdf in place of gaussiancdf
% normpdf in place of gaussianpdf

function y = gaussiancdf(x)
    y = (1+erf(x/sqrt(2)))/2;
end

function y = gaussianpdf(x)
    y = exp(-x.^2/2) / sqrt(2*pi);
end



