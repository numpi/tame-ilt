function [H,G,E,F]=sda_vanilla(T,C)
% computes invariant subspaces of blkdiag(eye(nplus),-eye(nminus))^{-1}*T
%
% [H,G,E,F]=sda(T,C)
%
% assumes all positive rates on top
%
% H, G are such that [eye(nplus) G] is the stable inv. subspace,
% [H eye(nminus)] is the unstable one.
%
% T is a transition matrix of a CTMC; T*e=0.

dt=diag(T);
n=length(T);
assert(all(double(dt)<0)); %otherwise something wrong with the initial data
assert(all(double(T*ones(n,1))<sqrt(eps)));
c=diag(C);
assert(all(all(C==diag(c))));
nplus=sum(double(c)>0);
assert(all(double(c(1:nplus))>0));
nminus=n-nplus;

Ham=-C\T;

%since matlab up to 2011b does not support comparing symbolic objects, and
% we wish to allow this function to work with symbolic objects, we get the
% position of the max of double(M) and then take the corresponding value
dH=abs(diag(Ham));
[maxval,maxpos]=max(double(dH));
gamma=dH(maxpos);

%TODO: temp, change gamma
%e=ones(nplus+nminus,1);
%[useless gamma]=zrepresentation(abs(C)\T,e,zeros(size(e)));

LongCayley=[Ham+gamma*eye(n) Ham-gamma*eye(n)];
EFGH=-LongCayley(:,[1:nplus end-nminus+1:end])\LongCayley(:,[nplus+nminus+1:end-nminus,nplus+1:nplus+nminus]);

first=1:nplus;second=nplus+1:nplus+nminus;

H=EFGH(second,first);
G=EFGH(first,second);
F=EFGH(second,second);
E=EFGH(first,first);

if isnumeric(T) %disable this check when run with VPA
    assertVectorsAlmostEqual((gamma*eye(n)+abs(inv(C))*T)/(gamma*eye(n)-abs(inv(C))*T), [E G; H F]);
end

maxit=200;
HG=[H(:); G(:)];
for i=1:maxit
    IGHE=(eye(nplus)-G*H)\E;
    IHGF=(eye(nminus)-H*G)\F;
    [E,F,G,H]=deal(E*IGHE,F*IHGF,G+E*G*IHGF,H+F*H*IGHE);

    HG_old=HG;
    HG=[H(:); G(:)];
%    double(abs(HGF_old-HGF)./HGF)'
    
%    if all(double(abs(HG_old-HG)./HG) < eps)
    if all(all(HG_old == HG))
        break
    end    
    fprintf('.');
end
fprintf(' (%d steps)\n',i);
if i==maxit
    error 'maximum number of iterations taken'
end
