function [T,C]=make_model(kind,varargin)
% creates various kind of test models for fluid queues

%{
% seeds are random, reset(RandStream.getGlobalStream) is (can be) switched off
% currently not implemented, please reset the random stream outside of this
function
if ~exist('bool_seed','var')
    bool_seed = false; 
end
% switch to initial random seed, if wanted
if bool_seed
   reset(RandStream.getGlobalStream);
end
%}


switch kind
    case 'randsmall'
        %reset(RandStream.getGlobalStream);
        nplus=2;nminus=2;
        n=nplus+nminus;
        e=ones(n,1);
        T=-rand(n);
        T=T-diag(T*e);
        T=-T;
        C=blkdiag(eye(nplus),-eye(nminus));        
    case 'rand'
        %reset(RandStream.getGlobalStream);
        nplus=3;nminus=5;
        n=nplus+nminus;
        e=ones(n,1);
        T=-rand(n);
        T=T-diag(T*e);
        T=-T;
        C=blkdiag(eye(nplus),-eye(nminus));
    case 'randrates'
        % like rand, but not with \pm 1 rates
        %reset(RandStream.getGlobalStream);
        nplus = varargin{1};
        nminus = varargin{2};
        n=nplus+nminus;
        T=rand(n);
        T=T-diag(T*ones(n,1));
        C=blkdiag(diag(0.2*rand(nplus,1)),-diag(rand(nminus,1)));        
    case 'tridiag'
        n=50;
        nplus=24;nminus=n-nplus;
        T=-2*diag(ones(n,1),0)+diag(ones(n-1,1),1)+diag(ones(n-1,1),-1);
        T(1,1)=-1;
        T(n,n)=-1;
        C=blkdiag(eye(nplus),-eye(nminus));
    case 'xxl'
        %params: nplus,xi,nminus
        if nargin>1
            nplus=varargin{1};
            nminus=nplus;
        else
            nplus=100;
            nminus=nplus;
        end
        if nargin>2
            xi=varargin{2};
        else
            xi=0.2;
        end
        T11=-3*eye(nplus)+diag(ones(nplus-1,1),1)+diag(1,-nplus+1);
        T=[T11 xi*eye(nplus); eye(nplus) T11]; %change blocks so that it becomes recurrent
        e=ones(nplus+nminus,1);
        T=T-diag(e'*T);
        T=T';
        C=blkdiag(eye(nplus),-eye(nminus));
    case 'imbalanced'
        n = varargin{1};
        nplus = round(n/2) - 2;
        nminus = n - nplus;
        T=rand(n).*exp(3*randn(n)-6);
        e=ones(n,1);
        T=T-diag(T*e);        
        C=blkdiag(0.4*eye(nplus),-4*eye(nminus));
        C = diag(diag(C).* rand(length(C),1));
    case 'handmade'
        nplus=5;
        nminus=6;
        T=diag(ones(nplus+nminus-1,1),1)+diag(ones(nplus+nminus-1,1),-1);
        T=0.1*T;
        T(nplus+1,nplus)=1.07;
        T(nplus,nplus+1)=0.9;
        e=ones(nplus+nminus,1);
        T=T-diag(T*e);
        C=blkdiag(0.1*eye(nplus),-0.1*eye(nminus));
    case 'bot3' 
        %Bean, O'Reilly, Taylor 05, Example 3
        nplus=2;nminus=18;
        T11=zeros(nplus);
        T12=0.001*ones(nplus,nminus);
        T21=0.001*ones(nminus,nplus);
        T22=10*ones(nminus,nminus);
        T=[T11 T12; T21 T22];
        e=ones(nplus+nminus,1);
        T=T-diag(T*e);        
        C=blkdiag(eye(nplus),-eye(nminus));        
    case 'bot4mod'
        %Bean, O'Reilly, Taylor 05, Example 4, with rates reversed to get
        %positive recurrency
        T=[ -0.003 0 0.0015 0.0015 ; 0 -0.003 0.0029 0.0001;0.0019  0.001 -0.003 0.0001 ; 0.0019 0.001 0.0001 -0.003  ];
        C=blkdiag(1,1,-1,-1);
    case 'very imbalanced'
        n=varargin{1};
        T=rand(2*n).*exp(7*randn(2*n)-10);
        e=ones(2*n,1);
        T=T-diag(T*e);
        C=blkdiag(0.4*eye(n),-10*eye(n));
    case 'handmade imba'
        n=varargin{1};
        e=ones(n,1);
        T=blkdiag(rand(n-2),rand(2));
        T(1,n-1)=1e-8;
        T(n-1,1)=1;
        T=T([n,1:n-1],[n,1:n-1]);
        T=T-diag(T*e);
        C=blkdiag(diag(rand(floor(n/2),1)),-diag(rand(ceil(n/2),1)));
    case 'handmade imba 2'
        n=varargin{1};
        e=ones(n,1);
        T=zeros(n);
        T(:,end)=1;
        T=T+diag(1e-3*ones(n-1,1),-1);
        T=T-diag(T*e);
        C=blkdiag(diag(rand(floor(n/2),1)),-diag(rand(ceil(n/2),1)));        
    case 'handmade imba deterministic'
        n=varargin{1};
        e=ones(n,1);
        T=blkdiag(5*ones(n-2),4*ones(2));
        T(1,n-1)=1e-8;
        T(n-1,1)=1;
        T=T([n,1:n-1],[n,1:n-1]);
        T=T-diag(T*e);
        C=blkdiag(diag(ones(floor(n/2),1)),-diag(2*ones(ceil(n/2),1)));
    case 'handmade imba deterministic close'
        n=varargin{1};
        e=ones(n,1);
        T=blkdiag(5*ones(n-2),4*ones(2));
        T(1,n-1)=1e-8;
        T(n-1,1)=1;
        T=T([n,1:n-1],[n,1:n-1]);
        T=T-diag(T*e);
        C=blkdiag(diag(ones(floor(n/2),1)),-diag(1.001*ones(ceil(n/2),1)));
    case 'handmade imba deterministic close2'
        n=varargin{1};
        e=ones(n,1);
        T=blkdiag(5*ones(n-2),4*ones(2));
        T(1,n-1)=1e-8;
        T(n-1,1)=1;
        T=T([n,1:n-1],[n,1:n-1]);
        T=T-diag(T*e);
        C=blkdiag(diag(ones(floor(n/2),1)),-diag(1.000333*ones(ceil(n/2),1)));        
    case 'handmade imba 2 deterministic'
        n=varargin{1};
        e=ones(n,1);
        T=zeros(n);
        T(:,end)=1;
        T=T+diag(1e-3*ones(n-1,1),-1);
        T=T-diag(T*e);
        C=blkdiag(1e-2*diag(ones(floor(n/2),1)),-1e-2*diag(ones(ceil(n/2),1)));
    case 'handmade imba 3 deterministic'
        n=varargin{1};
        if length(varargin)>=2
            epsilon=varargin{2};
        else
            epsilon=1e-3;
        end
        if length(varargin)>=3
            delta1=varargin{3};
        else
            delta1=1;
        end
        if length(varargin)>=4
            delta2=1;
        else
            delta2=1;
        end

        if mod(n,2)==1
            n=n+1;
        end
        T=zeros(n);
        e=ones(n,1);
        T(n/2+1:end,1:n/2)=epsilon*eye(n/2);
        T(1:n/2,n/2+1:end)=epsilon*diag(ones(n/2-1,1),-1);
        T(:,end)=1;
        T=T-diag(T*e);
        C=blkdiag(diag(ones(floor(n/2),1)),-diag(ones(ceil(n/2),1)));
        C(1,1)=delta1;
        C(end,end)=-delta2;
    case 'smalldrift'
        %reset(RandStream.getGlobalStream);
        if length(varargin) >= 1
            epsilon = varargin{1};
        else
            epsilon = sqrt(eps);
        end
        rng('default');
        nplus=3;nminus=5;
        n=nplus+nminus;
        T = rand(n); T = T - diag(T*ones(n,1));
        C = blkdiag(diag(0.2 * rand(nplus,1)), ...
        -diag(rand(nminus,1)));
        alpha = fzero(@(x) drift_my(T, C+x*(C>0)), 1);
        C = C + alpha * (C>0);
    case 'antiguy'
        % example of a model in which transitions without sign change are
        % much more frequent
        M = 100;
        T = [-M-1 M 1 0;
            M -M-1  0 1;
            1 0 -M-1 M;
            0 1 M -M-1
            ];
        C = diag([0.8,0.9,-50,-51]);
    case 'randratestopol'
        % like rand, but not with \pm 1 rates
        % generate a random Topology of the graph inside generaQ_v3
        % reset(RandStream.getGlobalStream);
        % varargins: nplus, nminus, flag, a, topology
        
        nplus = varargin{1};
        nminus = varargin{2};

        % the following if/else are default parameters for flag and topology
        % of Q
        InputParams = length(varargin);
        if InputParams < 5
            topology = 'erdos';
        else
            topology = varargin{5};
        end
        if InputParams < 4
            aa = 1;
        else
            aa = varargin{4};
        end
        if InputParams < 3
            flag = 'input';
        else
            flag = varargin{3};
        end
        %%%%%%

        n=nplus+nminus;
        T=generateQ(n,flag,aa,topology);
        T=T-diag(T*ones(n,1));

        %C=blkdiag(diag(0.2*rand(nplus,1)),-diag(rand(nminus,1)));              
        C=blkdiag(diag(rand(nplus,1)),-diag(rand(nminus,1)));      
        
    otherwise
        error 'unknown kind';
end
