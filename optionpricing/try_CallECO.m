function [y, t_vec] = try_CallECO(Spot, E_opt, rate_opt, sigma_opt, time_max)


%Spot = 100; % starting price of the asset
%E_opt = 120; % final buying price
%sigma_opt = 0.30;  % volatility of the asset price
%rate_opt = 0.06; % risk-free rate of interest
        
%f = @(t) C_EuroCallOption(t, Spot, E_opt, rate_opt, sigma_opt)

if ~exist('time_max','var')
    time_max = 10;
end

t_vec = 0:0.01:time_max;
y = zeros(size(t_vec));

for ii=1:length(t_vec)
    y(ii) = C_EuroCallOption(t_vec(ii), Spot, E_opt, rate_opt, sigma_opt);
end

figure(14)
plot(t_vec, y, 'b-')
xlabel('t','Interpreter','Latex','FontSize',15)
ylabel('C(t)','Interpreter','Latex','FontSize',15)
title('European Call Pricing')
set(gcf,'Visible', 'on');



end

