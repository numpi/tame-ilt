function method = ILTweights(n,mtd_name,bool_vpa,dig)
% Computes the weights and nodes of an Abate-Whitt method.
%
% Given the Laplace transform LT[f](s) of a function f(t)
% we approximate f as    f(t) = sum w_k/t * LT[f](beta_k/t)
% 
% Possible values of 'mtd_name' are
% - 'euler'
% - 'gaver'
% - 'talbot'
% - 'cme'
% - 'zakian'
%
% to enable multiprecision, optional arguments bool_vpa and dig can be used
% bool_vpa = 1 enables multiprecision arithmetic
% dig is the desired number of digits
% otherwise double precision is used
%
% output is the struct method with fields:
%   method.name   is the name of the method
%   method.w      is a row vector with the weights w_k
%   method.beta   is a row vector with the nodes beta_k
%   method.n      is the (reduced) order of the method. 
% 
%   method.n is less or equal to input n, 
%   usually method.n = n or method.n = n-1

if ~exist('mtd_name','var')
    mtd_name = 'euler';
else
    mtd_name = lower(mtd_name);
end

if ~exist('bool_vpa','var')
    bool_vpa = false;
end

% variable precision with vpa
digitsOld = digits();
if ~exist('dig','var')
    dig = 32;
    digits(32); % standard number of digits
else
    digits(dig); % computation now is in this precision
end


if strcmp(mtd_name,'euler') 
    if( n <= 2)
       warning('Input n is less than 3, weights are not calculated appropriately')
    end
    n_euler = floor((n-1)/2);
    
    % distinguish two cases, vpa and float
    if bool_vpa
        ww = vpa([0.5, ones(1, n_euler), zeros(1, n_euler-1), vpa(2^-n_euler)]);
        for k = 1:n_euler-1
            ww(vpa(2*n_euler-k+1)) = ww(vpa(2*n_euler-k + 2)) + exp(sum(log(vpa(n_euler-k+1:n_euler))) - n_euler*log(vpa(2)) - sum(log(vpa(1:k))) );
        end
        k = vpa(0:2*n_euler);
        real_beta=n_euler*log(vpa(10))/3;
        beta = real_beta + 1i*vpa(pi)*k;
        ww  = exp(real_beta)*(1-mod(k, 2)*2) .* ww; 
    else
        ww = [0.5, ones(1, n_euler), zeros(1, n_euler-1), 2^-n_euler];
        for k = 1:n_euler-1
            ww(2*n_euler-k+1) = ww(2*n_euler-k + 2) + exp(sum(log(n_euler-k+1:n_euler)) - n_euler*log(2) - sum(log(1:k)) );
        end
        k = 0:2*n_euler;
        real_beta=n_euler*log(10)/3;
        beta = real_beta + 1i*pi*k;
        ww  = exp(real_beta)*(1-mod(k, 2)*2) .* ww;  
    end

elseif strcmp(mtd_name,'gaver') 

    if mod(n,2)==1
        n = n - 1;
    end
    ndiv2 = n/2;
    if bool_vpa
        ww = vpa(zeros(1,n));
        beta = vpa(zeros(1,n));
        for k = 1:n % iteration index
            inside_sum = 0.0;
            for j = floor((k+1)/2):min(k,ndiv2) %  ww summation index
                inside_sum=inside_sum + exp((ndiv2+1)*log(vpa(j)) - sum(log(vpa(1:(ndiv2-j)))) + sum(log(vpa(1:2*j))) ...
                    - 2*sum(log(vpa(1:j))) - sum(log(vpa(1:(k-j)))) - sum(log(vpa(1:(2*j-k)))));
            end
            ww(k)=log(vpa(2.0))*(-1)^(k+ndiv2)*inside_sum;
            beta(k) = k * log(vpa(2.0));
        end
    else
        ww = zeros(1,n);
        beta = zeros(1,n);
        for k = 1:n % iteration index
            inside_sum = 0.0;
            for j = floor((k+1)/2):min(k,ndiv2) %  ww summation index
                inside_sum=inside_sum+exp((ndiv2+1)*log(j) - sum(log(1:(ndiv2-j))) + sum(log(1:2*j)) - 2*sum(log(1:j)) - sum(log(1:(k-j))) - sum(log(1:(2*j-k))));
            end
            ww(k)=log(2.0)*(-1)^(k+ndiv2)*inside_sum;
            beta(k) = k * log(2.0);
        end
    end

elseif strcmp(mtd_name,'talbot') 
    if bool_vpa
        ww = vpa(zeros(1,n));
        beta = vpa(zeros(1,n));
        % i primi valori sono questi
        beta(1) = vpa(n)*2/5;
        ww(1)  = exp(beta(1))/5;
        % il resto, tra 2 e n
        for k=2:n
            cotta = cot((k-1)*vpa(pi)/n);
            beta(k) = 2*(k-1)*vpa(pi)/5*(1i+cotta);
            ww(k)  = 2/5*(1+1i*(k-1)*vpa(pi)/n*(1+cotta^2)-1i*cotta)*exp(beta(k));
        end
    else
        ww = zeros(1,n);
        beta = zeros(1,n);
        % i primi valori sono questi
        beta(1) = n*2/5;
        ww(1)  = exp(beta(1))/5;
        % il resto, tra 2 e n
        for k=2:n
            cotta = cot((k-1)*pi/n);
            beta(k) = 2*(k-1)*pi/5*(1i+cotta);
            ww(k)  = 2/5*(1+1i*(k-1)*pi/n*(1+cotta^2)-1i*cotta)*exp(beta(k));
        end
    end

elseif strcmp(mtd_name, 'cme')
    global cmeParams;
    if isempty(cmeParams)
        cmeParams = jsondecode(fileread('iltcme_ext.json'));
    end

    % find the most steep CME satisfying maxFnEvals
    params = cmeParams(1);
    for i=2:length(cmeParams)
        if cmeParams(i).cv2<params.cv2 && cmeParams(i).n+1<=n
            params = cmeParams(i);
        end
    end

    % compute ww and beta parameters
    if bool_vpa
        % note that this does very little, since the cmeParams are
        % computed only to 16 digits in the first place.
        mu1 = vpa(params.mu1);
        omega = vpa(params.omega);
    else
        mu1 = params.mu1;
        omega = params.omega;
    end
    ww = [params.c*mu1, params.a'*mu1 + 1i*params.b'*mu1];
    beta = [1, 1 + 1i*(1:params.n)*omega] * mu1;

elseif strcmp(mtd_name,'zakian')
    % We use an odd degree approximant. We take the roots above and below
    % the real line, but we evaluate in only one half
    
    % Always calculate zakian with (at least) 32 digits, because that's
    % how it is done in double precision.
    if dig < 32
        dig = 32;
        digits(32); % standard number of digits
        fprintf('Increasing digits to 32 in zakianpade');
    end

    m = 2*n-1; 
    syms xx;
    frPade(xx) = pade(exp(-xx),xx,0,'Order',[m-1,m]);
    [nPade(xx),dPade(xx)] = numden(frPade(xx));

    beta_double = - vpasolve(dPade(xx),xx).';
    % beta_double has the roots of the denominator 
    [~, ord_beta] = sort(imag(beta_double));
    beta_double = beta_double(ord_beta);
    % reorder according to imaginary component

    % take only the second half
    beta = beta_double(n:end);
    if bool_vpa
        ww = vpa(zeros(1,n)); 
    else        
        %ww = zeros(1,n); 
        ww = vpa(zeros(1,n));        
    end
    for k = 1:n
        % index k varies from 1 to  n=(m+1)/2. 
        % beta_double index is shifted. 
        % theoretically we should have beta(k) = beta_double(k+n-1)
        betadiff = beta_double - beta(k);
        betadiff(k+n-1) = [];
        product = prod(betadiff);
        ww(k) = vpa(nPade(-beta(k)) )  ./ product;
    end
    % double the weights to have a reduced AW method: sum_(m) w_i exp(b_i*x) = sum_(n) real( w_i exp(b_i*x))
    ww(2:n) = 2*ww(2:n);
    
    % turn everything double, it no vpa
    if ~bool_vpa
        ww = double(ww);
        beta = double(beta);
    end
elseif strcmp(mtd_name,'tame') || strcmp(mtd_name,'aaa') || strcmp(mtd_name,'aaame')
    error('The TAME method is outside the scope of ILTweights. Please use function AAAweights to compute the TAME method')
else
    error('This inverse laplace transform method is unknown. Supported ones: euler, gaver, talbot, cme, zakian');
end

% return to old value of digits for vpa
digits(digitsOld);

% reworked everything else for 1-output
method = struct();
method.name = mtd_name;
method.n = length(ww);
method.w = ww;
method.beta = beta;

end
