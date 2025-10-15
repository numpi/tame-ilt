function method = AAAweights(n,varargin)
% Computes the weights and nodes of the TAME Abate-Whitt method.
%
% Given the Laplace transform LT[f](s) of a function f(t)
% we approximate f as    f(t) = sum w_k/t * LT[f](beta_k/t)
% 
%    n   is the order of the method, i.e. the number of desired nodes
% the algorithms outputs the FULL order; to have the reduced one, please
% use cleanup_conjugates(method)
%
%
% Optional arguments:
% bool_vpa      boolean; if true, enables multiprecision arithmetic
% dig           is the desired number of digits, if multiprecision is enabled
% tol           tolerance used in the AAA algorithm
% symmetry      function handle to couple nodes; standard is conjugate @conj
% zero_at_inf   boolean; if true, rational function at infinity has value 0
% lawson        number of Lawson iterates for AAA  
%
% Zshape        shape of domain to use for AAA. See zAAA for details
%               Can be: 
%               'circle' circle of radius r centered in -r
%               'box'    rectangle delimited by Zlimits
%               'line'   segment [-r,0] on the real axis
%               'vertical' segment i*[-r,r] on the imaginary axis
%               'custom' provide the points to variable Zlimits
%
% Zpoints       number of points of the discretization
%
% Zdomain       if Zshape is custom, then input the set Z
% Zlimits       if Zshape is box, it is a vector [xmin xmax ymin ymax]
%
% r             if Zshape is circle, it is the radius of the circle
%               if Zshape is line, length of the horizontal segment
%               if Zshape is vertical, half-length of the segment
%
% verbose       boolean; if true, output AAA's intermediate steps to console
%
%
% output is the struct method with fields:
%  method.name   is the name of the method
%  method.w      is a row vector with the weights w_k
%  method.beta   is a row vector with the nodes beta_k
%  method.n      is the (full) order of the method. 
%                Equal to n or n-1
%  method.bool_vpa      as provided by optional argument 
%  method.dig           as provided by optional argument
%  method.tol           as provided by optional argument
%  method.zero_at_inf   as provided by optional argument
%  method.symmetry      as provided by optional argument
%  method.Zshape        as provided by optional argument
%  method.Zlimits       as provided by optional argument
%  method.r             as provided by optional argument
%  method.error  is the error of aaa approximation on Z
%  method.maxw   is the maximum absolute value of the weights
%  method.Zdomain       (optional)  custom domain Z, if provided by user
%
% weights and nodes are used for computing the Inverse Laplace Transform
% other fields are metadata about the method. 


% Default values
bool_vpa = false;
dig = 32;
tol = 1e-300;
symmetry = @conj; % symmetry = [];
zero_at_inf = true;
lawson = 0;
verbose = false;
Zshape = 'circle'; % which domain Z to use
Zpoints = 300; % number of points in zAAA
r = 1; % scaling of Z (and time)

%%{
while ( ~isempty(varargin) )   % Check if parameters have been provided
    if strcmpi(varargin{1}, 'bool_vpa')
        if ( (islogical(varargin{2}) || isfloatorvpa(varargin{2}) ) && isequal(size(varargin{2}), [1, 1]) )
            bool_vpa = varargin{2};
        end
        varargin([1, 2]) = [];
    elseif strcmpi(varargin{1}, 'dig')
        if ( isfloatorvpa(varargin{2}) && isequal(size(varargin{2}), [1, 1])  )
            dig = varargin{2};
        end
        varargin([1, 2]) = [];
    elseif strcmpi(varargin{1}, 'tol')
        if ( isfloatorvpa(varargin{2}) && isequal(size(varargin{2}), [1, 1]) )
            tol = varargin{2};
        end
        varargin([1, 2]) = [];          
    elseif strcmpi(varargin{1}, 'symmetry')
        symmetry = varargin{2};
        if (~isa(symmetry, 'function_handle') && ~isempty(symmetry))
            error('The argument of symmetry must be a function handle');
        end
        varargin([1, 2]) = [];
    elseif strcmpi(varargin{1}, 'zero_at_inf')
        if ( strcmpi(varargin{2}, 'on') || ( varargin{2} == 1 )  )
            zero_at_inf = true;
        elseif ( strcmpi(varargin{2}, 'off') || ( varargin{2} == 0 ) )
            zero_at_inf = false;
        end
        varargin([1, 2]) = [];
    elseif ( strcmpi(varargin{1}, 'lawson') )
        if ( isfloatorvpa(varargin{2}) && isequal(size(varargin{2}), [1, 1]) )
            lawson = varargin{2};
        end
        varargin([1, 2]) = [];
    elseif ( strcmpi(varargin{1}, 'verbose') )
        if ( strcmpi(varargin{2}, 'on') || ( varargin{2} == 1 ) )
            verbose = true;
        elseif ( strcmpi(varargin{2}, 'off') || ( varargin{2} == 0 ) )
            verbose = false;
        end
        varargin([1, 2]) = [];     
    elseif ( strcmpi(varargin{1}, 'Zshape') )
        Zshape = varargin{2};
        varargin([1, 2]) = [];   
    elseif ( strcmpi(varargin{1}, 'r') || strcmpi(varargin{1}, 'radius'))
        if ( isfloatorvpa(varargin{2}) && isequal(size(varargin{2}), [1, 1]) )
            r = varargin{2};
        end
        varargin([1, 2]) = [];  
    elseif ( strcmpi(varargin{1}, 'Zlimits') )
        if ( isfloatorvpa(varargin{2}) && isequal(length(varargin{2}),4) )
            Zlimits = varargin{2};
        end
        varargin([1, 2]) = [];
    elseif ( strcmpi(varargin{1}, 'Zdomain') )
        if isempty(varargin{2})
            error('please provide the custom domain Z')
        end
        if ( isfloatorvpa(varargin{2}) )
            Zdomain = varargin{2};
        else
            error('The domain Z must be numerical')
        end
        varargin([1, 2]) = [];     
    elseif ( strcmpi(varargin{1}, 'Zpoints') )
        if ( isfloatorvpa(varargin{2}) && isequal(size(varargin{2}), [1, 1]) )
            Zpoints = varargin{2};
        end
        varargin([1, 2]) = [];      

    else
        error('AAAweights:UnknownArg', 'Argument unknown.')
    end
end
%}

if (strcmp(Zshape,'custom') )
    Z = Zdomain;
    Zlimits=[];
    if verbose
        fprintf('Using custom Z provided by user, with %d points\n', numel(Z))
    end
else
    if (strcmp(Zshape,'box') || strcmp(Zshape,'rectangle') )
        if not(exist('Zlimits','var'))
            % dimension of generator Q, for size of Zshape='box'
            % Zlimits = [Re_min Re_max Im_min Im_max];
            Zlimits = [-3 1 -1 1]; 
        end
        if verbose
            fprintf('Using Z = %s with %d points, Zlimits = [', Zshape, Zpoints)
            fprintf('%d ',Zlimits)
            fprintf(']\n')
        end  
    else
        Zlimits=[];
        if verbose
            fprintf('Using Z = %s with %d points, r = %d\n', Zshape, Zpoints,r)
        end    
    end
    % Create the support points Z
    Z = zAAA(Zshape,r,Zpoints,Zlimits);
    if bool_vpa
       Z = vpa(Z);
    else
        Z = Z;
    end

end

% variable precision with vpa
digitsOld = digits(); % save old precision level
digits(dig) % computation now is in this precision

if zero_at_inf
    % we fix the value of the rational approximant at z = infinity; this
    % means AAA has already a precomputed pole, and we use degree = n
    [f1, pol, res, zer, zj, fj, wj, errvec] = aaa( @(z) exp(z), Z, 'tol',tol, 'degree',n, 'symmetry', symmetry, 'lawson', lawson, 'zero_at_inf',zero_at_inf,'verbose',verbose);
else
    % we have a very large pole, which approximates the constant term, 
    % so we use degree = n-1
    [f1, pol, res, zer, zj, fj, wj, errvec] = aaa( @(z) exp(z), Z, 'tol',tol, 'degree',n-1, 'symmetry', symmetry, 'lawson', lawson, 'zero_at_inf',zero_at_inf,'verbose',verbose);
end    

if ~bool_vpa
    % recompute poles and residuals using vpa anyway, for better accuracy
    digitsNew = digits();
    digits(100);
    [pol, res, zer] = prz(vpa(zj), vpa(fj), vpa(wj));
    res = double(res);
    pol = double(pol);
    digits(digitsNew);
end

% transpose them so they are row vectors
% with the current sign convention, beta has + sign, and ww has - sign
% because AAA gives w/(z-beta) and we want w/(beta-z)
ww = -res.';
beta = pol.';

[~,posiz] = sort(abs(beta));
ww = ww(posiz);
beta = beta(posiz);

if verbose
    if bool_vpa
        fprintf('AAAweights, asked n = %d nodes, got %d. bool_vpa = %d, dig = %d\n',n,length(ww), bool_vpa, dig) % version for inside cycle
    else
        fprintf('AAAweights, asked n = %d nodes, got %d. \n',n,length(ww)) % version for inside cycle
    end
end

% return to old value of digits for vpa
digits(digitsOld);

% output is one variable, a structure with fields
method = struct();
method.name = 'tame';
method.n = length(ww);
method.w = ww;
method.beta = beta;

% Save other fields to the struct, just for TAME method
%%{
method.bool_vpa = bool_vpa;
method.dig = dig;
method.tol = tol;
method.zero_at_inf = zero_at_inf;
method.symmetry = symmetry;
method.Zshape = Zshape;
method.Zlimits  = Zlimits;
method.r = r;
method.error = errvec(end);
method.maxw = max(abs(ww));
%}

if strcmpi(Zshape,'custom')
    method.Zdomain = Z;
end

end
