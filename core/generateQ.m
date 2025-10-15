function [Q,ppi] = generateQ(m,flag,a,topology, bool_seed)
% Generate a random Q for a continous Markov chain, and initial
% vector pi
% Q  is of size m x m
% pi is of size 1 x m
%
% The spectrum of Q is in a circle centered in -a of radius a. Its real 
% part in [-2a,0]. 
%
% flag is used to rescale a according to m
% - flag = 0 --> no rescaling
% - flag = 1 --> a=1 fixed
% - flag = 2 --> a, equal to the provided value
% - flag = 3 --> linear rescaling, a*m
% - flag = 5 --> log rescaling, a*log(m+1)
% - flag = 4 --> power rescaling, m^a
%
% topology changes the underlying graph of the Markov Chain
% - full   --> complete graph
% - SBM    --> Stochastic Block Model
% - erdos  --> Erdos-Renyi probabilistic model
% - chain  --> Path graph 


if ~exist('flag','var')
    flag = 1;
end
if ~exist('a','var')
    a = 1;
elseif a == 0
    error('input a is zero')
else
    a = abs(a);  % ensure positivity of a
end

if ~exist('topology','var')
    topology = 'full';
end

bool_rescale = 1;

switch flag
    case {0,'none'}
        bool_rescale=0; % do not rescale Q
    case {1}
        a = 1; % radius 1, |eig(Q)| <= 2
    case {2,'input'}
        a = abs(a); % ensure positivity of a
    case {3,'linear'}
        a = a*m;
    case {4,'log'}
        a = a*log(m+1);
    case {5,'pow'}
        a = m^a;         
end

if ~exist('bool_seed','var')
    bool_seed = false; 
end
% switch to initial random seed, if wanted
if bool_seed
   reset(RandStream.getGlobalStream);
end

% create according to a normal distribution
Q = abs(randn(m)); 

switch topology
    case 'full'
        Q = Q;
    case {'SBM','sbm'}
        kk = randi([2, floor(sqrt(m))+1]); % numero di community
        vec = rand(1,kk);
        sum_vec = sum(vec);
        int_v = floor(vec / sum_vec * m);
        sum_int = sum(int_v);
        int_v(1) = m - sum(int_v) + int_v(1);
        if m ~= sum(int_v)
            error('aiuto, le somme non tornano')
        end
        %int_v
        p_inter = 0.8;
        p_outer = 0.35;
        A = rand(m) < p_outer;
        starti = 1;
        for i_kk = 1:kk
            endi = starti + int_v(i_kk)-1;
            A(starti:endi, starti:endi) = rand(int_v(i_kk)) < p_inter;
            starti = endi+1;
        end
        Q = Q .* A; % Q has the sparsity pattern of A
          
    case {'erdos','ER','er'}
        %p_erdos = 0.4; old version
        switch m
            case {2}
                p_erdos = 0.9;
            case {3}
                p_erdos = 0.84;
            case {4}
                p_erdos = 0.7;
            otherwise    
                p_erdos = 1.8*(m+2).^(-0.5)
                % handmade fit of edge probability as a function of m
        end
        A = rand(m) < p_erdos;
        Q = Q .* A;

    case {'chain'}
        % in this case, is advised to use flag = 0, a = 1.

        Q = -2*diag(ones(m,1),0) +  diag(ones(m-1,1),1) + diag(ones(m-1,1),-1);
        Q(1,1) = -1;
        Q(m,m) = -1;
   
end


% the ii_th diagonal entry is the negative sum of its row
max_diag = 0;
for ii = 1:m
   Q(ii,ii) = 0;
   diag_entry = sum(Q(ii,:),2); % sum i-th row
   
   max_diag = max(max_diag, diag_entry); % remember the biggest entry
   
   Q(ii,ii) = - diag_entry;
end



% Q = B - max_diag*eye(n)
% actually, max_diag is the perron eigenvalue of B with eigenvector \one
%Q
rho1 = max_diag;

%%%%% DEBUG
%{
Q

B = Q + (max_diag)*eye(m)
[V,D] = eig(B)

rho1 = eigs(B+2*eye(m),1)-2;
fprintf('rho1 = %d con eig(-Q)\n',rho1)
%}
% rho1 is the Perron eigenvalue of B with eigenvector (1,...,1) = \one
% 0 = Q*\one = B*\one - max_diag*\one
% rho1 is actually max_diag :)
%%%%%% END DEBUG


if abs(rho1) < 1e-13
    warning('the eigenvalue rho is small, rho < 1e-13')
end

if bool_rescale
    Q = Q*a/rho1; % rescaling parameter
end

% now Q has eigenvalues in a circle centered in -a/2 with radius a/2
%%%%% DEBUG
%{
lambda = eig(Q);
fprintf('|lam|,     lam,     raggio,    |lam+raggio|  \n')
[abs(lambda), lambda, a*ones(n,1), abs(lambda + a) ]
%}
%%%%%% END DEBUG

ppi = rand(1,m);
ppi = ppi / sum(ppi);

end

