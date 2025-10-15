function draw_GrowthMagnitudeWeights(method,fig_number)
% draw the magnitude of weights of a method as n varies.
%
%

if ~exist('fig_number','var')
    fig_number = 36;
end

% length of the method
len = length(method);

% vector of "number of nodes"
nvec = vertcat(method.n);

% initialize the magnitude of weights
w1 = zeros(len,1);
w2 = w1;
wmean = w1;


for k=1:len;
    % sort by descending absolute value. 
    absw = sort(abs(method(k).w),'descend');
    
    % for AAA method, the first entry absw(1) is the outlier.
    w1(k) = absw(1);
    if length(absw) > 1
        w2(k) = absw(2);
        wmean(k) = mean(absw(2:end));
    else
        w2(k) = w1(k);
        wmean(k) = w1(k);
    end

end

if fig_number == 0
    figure;
else
    figure(fig_number);
end

clf
plot(nvec, w1,'g-d','DisplayName','Outlier')
hold on
plot(nvec, w2,'b-o','DisplayName','Second-largest w')
plot(nvec, wmean,'r-x','DisplayName','Mean w')

legend('Location','best')

hold off

legend('Location','best','FontSize',13)
set(gca,'YScale','log')

ylim([1e1, max(w2,[],'all')])




end
