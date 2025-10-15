function T = accuracy_table(method)
% plot a table with the accuracy obtained for various (exponentially
% spaced) values of lambda vs. n

disc_points = 300;
t = linspace(0, 2, disc_points);
circle = cospi(t) + 1i * sinpi(t);

ns = vertcat(method.n);
lambdas = [1e-5 1e-4 1e-3 1e-2 0.1 1 10 100 1000];
T = nan(length(lambdas), length(ns));
f = waitbar(0, 'computing');
for j = 1:length(ns)
    for i = 1:length(lambdas)        
        lambda = lambdas(i);
        w = method(j).w;
        beta = method(j).beta;
        Z = -lambda + lambda*circle;
        expZ = exp(Z);
        R = zeros(size(Z), 'like', Z);
        for k = 1:length(w)
            R = R + w(k) ./ (beta(k)-Z);
            R = R + w(k)' ./ (beta(k)'-Z); % include conjugate weights explicitly
        end
        R = R/2;
        err = max(double(abs(expZ - R)));
        T(i,j) = log10(err);
        waitbar(((j-1)*length(lambdas)+i) / (length(ns)*length(lambdas)), f, 'computing');
    end
end
close(f);
imagesc(ns, log10(lambdas), T, [-16,0]); colorbar();
yticks(log10(lambdas));
ylabel('log10(\lambda)');
xlabel('n');
title('log10(error) vs. n and lambda');