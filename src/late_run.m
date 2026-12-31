function late_run(R,outputDir,includeLarge)
%LATE_RUN Generate LATE estimates and coverage for the designs of Section 6.
%   late_run(2000,'results',true) includes (n,K)=(12000,60),(48000,120).
%   Each row of late_draws.mat corresponds to one replication. Each column
%   corresponds to a pair (n,K). Estimates are unscaled. The true LATE is 0.
%   In c, loss and trims the regressions are ordered by Y given Z=1, Y
%   given Z=0, D given Z=1, D given Z=0 and the instrument propensity.
%   The first four are fit on their respective subgroups. The pilot
%   minimizes out-of-fold prediction MSE before probability clipping.
%   Requires Statistics and Machine Learning Toolbox. A thread pool is
%   optional. A caller's pool and original random stream are preserved.
if nargin<3, includeLarge=true; end
validateattributes(R,{'numeric'},{'integer','scalar','>=',1,'<=',2000});
if ~isfolder(outputDir), mkdir(outputDir); end
root=fileparts(mfilename('fullpath'));
stream=RandStream.getGlobalStream(); cleanup=onCleanup(@() RandStream.setGlobalStream(stream)); %#ok<NASGU>
cfg=struct('nPilot',3000,'cvFolds',5,'seedPilot',10252025,'sigmaScale',.2832,'propClip',[.05 .95],'cGrid',linspace(.2,3,20));
seeds=readmatrix(fullfile(root,'late_seeds.csv')); seeds=seeds(1:R);
cfg.cQ=.01; cfg.minEig=cfg.cQ/2;
assert(cfg.nPilot==3000 && cfg.cvFolds==5 && ~ismember(cfg.seedPilot,seeds));
assert(cfg.cQ<2*normcdf(-.5)*min(eig([.5 3/16;3/16 .1])));
RandStream.setGlobalStream(RandStream('Threefry','Seed',cfg.seedPilot));
pilot=dgp(cfg.nPilot,cfg.sigmaScale);
cg=cfg.cGrid(:); F=cfg.cvFolds;
loss=zeros(numel(cg),5); trims=loss;
[g,sig,lam]=late_constants(cfg.sigmaScale);
for j=1:5
    [sel,y]=component(pilot,j);
    x=pilot.X(sel); y=y(sel); m=numel(x); idx=randperm(m)';
    fold=zeros(m,1);
    for f=1:F
        last=f*floor(m/F); if f==F,last=m;end
        fold(idx((f-1)*floor(m/F)+1:last))=f;
    end
    for ii=1:numel(cg)
        % h uses the training size of the entire pilot, also for subgroups.
        h=cg(ii)*(cfg.nPilot*(1-1/F))^(-.2);
        [est,tr]=smooth(x-.5,ones(m,1),y,h,fold,cfg.cQ);
        loss(ii,j)=mean((est-y).^2); trims(ii,j)=tr;
    end
end
[~,opt]=min(loss,[],1); cc=cg(opt)';
fprintf('Pilot seed %d. Selected %s\n',cfg.seedPilot,mat2str(cc,8));
% Parallelism affects only the deterministic calculations. All random
% draws are generated sequentially from their replication-specific seeds.
workers=0;
if R>=50 && license('test','Distrib_Computing_Toolbox')
    try
        pool=gcp('nocreate');
        if isempty(pool)
            pool=parpool('Threads',6);
            done=onCleanup(@() delete(pool)); %#ok<NASGU>
        end
        workers=min(6,pool.NumWorkers);
    catch ex
        warning('late_run:serial','Serial fallback. %s',ex.message);
    end
end
K=[2 5 10 15 20 25 30]; n=3000*ones(size(K));
if includeLarge, K=[K 60 120]; n=[n 12000 48000]; end
stats=zeros(R,numel(K),15);
for nobs=unique(n)
    cols=find(n==nobs); Klist=K(cols);
    tm=tic;
    for lo=1:50:R
        ix=lo:min(R,lo+49); data=cell(size(ix));
        for i=1:numel(ix)
            RandStream.setGlobalStream(RandStream('Threefry','Seed',seeds(ix(i))));
            data{i}=dgp(nobs,cfg.sigmaScale);
        end
        if lo==1
            % Validate window sums against direct local weighted regressions.
            for k=Klist
                [E,~]=crossfit_fast(data{1},k,cc,cfg);
                check(data{1},k,cc,E,cfg);
            end
        end
        batch=zeros(numel(ix),numel(cols),15);
        parfor (i=1:numel(ix),workers)
            batch(i,:,:)=one(data{i},Klist,cc,cfg);
        end
        stats(ix,cols,:)=batch;
        if mod(ix(end),500)==0 || ix(end)==R
            fprintf('LATE n=%d. Completed %d/%d draws in %.1f seconds.\n',nobs,ix(end),R,toc(tm));
        end
    end
end
assert(all(isfinite(stats(:))),'A nonfinite simulation result was encountered.');
% Common uses DML2's variance with DML1's center. The oracle uses known
% nuisance functions. Count regularized regressions separately from clipping.
cov1=stats(:,:,1); cov2=stats(:,:,2); common=stats(:,:,3);
regularized=sum(stats(:,:,4:8),3); clipped=stats(:,:,9);
oracle1=stats(:,:,10); oracle2=stats(:,:,11);
t1=stats(:,:,14); t2=stats(:,:,15);
c=cc; Lambda=lam; Sigma=sig; G=g;
save(fullfile(outputDir,'late_draws.mat'),'K','n','c','t1','t2','cov1','cov2',...
    'common','oracle1','oracle2','regularized','clipped','Lambda','Sigma','G',...
    'cfg','seeds','loss','trims','-v7');
end

function [I,y]=component(data,j)
switch j
    case 1,I=data.Z==1; y=data.Y;
    case 2,I=data.Z==0; y=data.Y;
    case 3,I=data.Z==1; y=data.D;
    case 4,I=data.Z==0; y=data.D;
    case 5,I=true(data.n,1); y=data.Z;
end
end

function R=one(data,Klist,cc,cfg)
n=data.n; R=zeros(1,numel(Klist),15);
trueE=eta0(data,cfg); [a0,b0]=psi_functions(data,trueE);
for j=1:numel(Klist)
    k=Klist(j);
    [E,ct]=crossfit_fast(data,k,cc,cfg);
    [a,b]=psi_functions(data,E);
    [c1,c2,c12,mn,th1,th2]=evaluate(a,b,n,k);
    [o1,o2]=evaluate(a0,b0,n,k);
    R(1,j,:)=[c1,c2,c12,ct,o1,o2,mn,mean(a),th1,th2];
end
end

function [c1,c2,c12,mn,t1,t2]=evaluate(a,b,n,k)
% DML1 averages fold ratios. DML2 takes the ratio of the two full-sample
% means. Both confidence intervals use the pooled slope. Evaluate each
% observation's score at the final estimate forming that interval's center.
ak=mean(reshape(a,n/k,k),1);
bk=mean(reshape(b,n/k,k),1);
assert(all(ak~=0) && mean(a)~=0);
t1=mean(bk./ak); t2=mean(b)/mean(a);
h1=1.959963984540054*sqrt(mean((b-a*t1).^2)/n)/abs(mean(a));
h2=1.959963984540054*sqrt(mean((b-a*t2).^2)/n)/abs(mean(a));
c1=abs(t1)<=h1; c2=abs(t2)<=h2; c12=abs(t1)<=h2; mn=min(ak);
end

function [E,counts]=crossfit_fast(data,k,cc,cfg)
n=data.n; x=data.X-.5; fold=floor((0:n-1)'/(n/k))+1;
E=zeros(n,6); counts=zeros(1,6); h=cc*(n-n/k)^(-.2);
for j=1:5
    [I,Y]=component(data,j);
    if j==3 || j==4
        if cc(j)==cc(j-2),continue;end
    end
    cols=j;
    if j<3 && cc(j)==cc(j+2), Y=[Y,data.D]; cols=[j j+2];end
    [E(:,cols),tr]=smooth(x,double(I),Y,h(j),fold,cfg.cQ);
    counts(cols)=tr;
end
p=min(max(E(:,5),cfg.propClip(1)),cfg.propClip(2));counts(6)=sum(p~=E(:,5));
E(:,5:6)=[1./p 1./(1-p)];
end

function [fit,tr]=smooth(x,I,Y,H,fold,cq)
% Reuse full-window and fold-only sums with Epanechnikov polynomial weights.
% The first key orders by x. The second separates folds by a distance
% exceeding the window width. Subtract the fold-only sums from the first
% set of sums. Enforce any subgroup restriction through the indicator I.
% A quadratic kernel and linear fit require powers through degree four.
assert(H<1)
keys=[x,x+3*fold]; [sorted,order]=sort(keys,1);
nr=size(Y,2);
P=[I,I.*x,I.*x.^2,I.*x.^3,I.*x.^4,I.*Y,I.*x.*Y,I.*x.^2.*Y,I.*x.^3.*Y];
for group=1:2
    ix=order(:,group); edges=[-Inf;sorted(:,group);Inf];
    lo=discretize(keys(:,group)-H,edges); hi=discretize(keys(:,group)+H,edges);
    C=[zeros(1,size(P,2));cumsum(P(ix,:),1)];
    if group==1, M=C(hi,:)-C(lo,:);
    else, M=M-(C(hi,:)-C(lo,:)); end
end
r0=M(:,1); r1=(x.*r0-M(:,2))/H;
r2=(x.^2.*r0-2*x.*M(:,2)+M(:,3))/H^2;
r3=(x.^3.*r0-3*x.^2.*M(:,2)+3*x.*M(:,3)-M(:,4))/H^3;
r4=(x.^4.*r0-4*x.^3.*M(:,2)+6*x.^2.*M(:,3)-4*x.*M(:,4)+M(:,5))/H^4;
S0=.75*(r0-r2); S1=.75*(r1-r3); S2=.75*(r2-r4);
J=5+(1:nr); m0=M(:,J); m1=M(:,J+nr); m2=M(:,J+nr*2);m3=M(:,J+nr*3);
T0=.75*(m0-(x.^2.*m0-2*x.*m1+m2)/H^2);
T1=.75*((x.*m0-m1)/H-(x.^3.*m0-3*x.^2.*m1+3*x.*m2-m3)/H^3);
nT=sum(I)-accumarray(fold,I); norm=nT(fold)*H;
assert(all(norm>0));
% S0, S1, S2 are the unnormalized Gram entries. Test the normalized
% matrix, then apply the equivalent diagonal adjustment before inversion.
smallest=((S0+S2)/2-hypot((S0-S2)/2,S1))./norm;
bad=smallest<cq/2;tr=sum(bad);
S0(bad)=S0(bad)+cq*norm(bad);
S2(bad)=S2(bad)+cq*norm(bad);
den=S0.*S2-S1.^2;
assert(all(den>0))
fit=(S2.*T0-S1.*T1)./den;
end

function check(data,k,cc,E,cfg)
n=data.n; fold=floor((0:n-1)'/(n/k))+1; x=data.X;
h=cc*(n-n/k)^(-.2);
for j=1:5
    [I,Y]=component(data,j);
    for i=unique([1,25,100,n,find(x==max(x),1),find(x==min(x),1),round(linspace(10,n-100,20))])
        ix=I & (fold~=fold(i));
        z=(x(ix)-x(i))/h(j); W=.75*max(0,1-z.^2);
        X=[ones(numel(z),1),z]; nf=numel(z)*h(j);
        A=(X'*(W.*X))/nf;
        if min(eig(A))<cfg.cQ/2, A=A+cfg.cQ*eye(2);end
        b=A\(X'*(W.*Y(ix))/nf);
        m=b(1);
        if j==5,m=1/min(max(m,cfg.propClip(1)),cfg.propClip(2));end
        assert(abs(E(i,j)-m)<1e-6,'Difference %.6g',E(i,j)-m);
    end
end
end

function d=dgp(n,scale)
% Keep this draw order to reproduce Section 6. A identifies always-takers,
% T is D(1), and C identifies never-takers.
X=rand(n,1); V=randn(n,1);
A=double(V<=X-.5); T=double(V<=X+.5); C=1-T;
Z=double(rand(n,1)<normcdf(X-.5));
D=Z.*T+(1-Z).*A;
X1=poissrnd(exp(X/2)); X2=poissrnd(exp(X/2));
X3=poissrnd(2*ones(n,1)); X4=poissrnd(ones(n,1));

% The outcome depends on realized D and compliance type.
Y=scale*(D.*(X1+X3.*A+X4.*C)+(1-D).*(X2+X3.*A+X4.*C));
d=struct('X',X,'Z',Z,'Y',Y,'D',D,'n',n);
end

function E=eta0(d,c)
p=normcdf(d.X-.5); v=normcdf(d.X+.5);
u=c.sigmaScale*(exp(d.X/2)+2*p+(1-v));
E=[u,u,v,p,1./p,1./(1-p)];
end

function [a,b]=psi_functions(d,E)
a=E(:,3)-E(:,4)+d.Z.*(d.D-E(:,3)).*E(:,5)-(1-d.Z).*(d.D-E(:,4)).*E(:,6);
b=E(:,1)-E(:,2)+d.Z.*(d.Y-E(:,1)).*E(:,5)-(1-d.Z).*(d.Y-E(:,2)).*E(:,6);
end
function [G,Sigma,Lambda] = late_constants(scale)
% The population LATE is zero. Integrate out the other shocks given X.
% a=P(always|x)=P(Z=1|x), b=P(never|x), mu=mean type increment.
% The complier share is 1-a-b, so G is its integral over the unit interval.
% Before scaling Y, the type increment is Poisson(2) for always-takers,
% Poisson(1) for never-takers, and zero for compliers. Its second moment
% is 6*a+2*b. Add the baseline Poisson variance to obtain v.
% The mean of D times that increment equals 2*a under either instrument
% value. Subtract E[D|Z,x]*mu and divide by P(Z|x) in each group. The
% sum, cross, is the conditional expectation of the product of the score
% and slope before outcome scaling. Integrate to get Lambda and Sigma.
a = @(x) normcdf(x-.5);
b = @(x) normcdf(-x-.5);
mu = @(x) 2*a(x)+b(x);
v = @(x) exp(x/2)+6*a(x)+2*b(x)-mu(x).^2;
cross = @(x) (2*a(x)-(1-b(x)).*mu(x))./a(x) + ...
             (2*a(x)-a(x).*mu(x))./(1-a(x));
G = integral(@(x) 1-a(x)-b(x),0,1);
Sigma = scale^2*integral(@(x) v(x)./(a(x).*(1-a(x))),0,1)/G^2;
Lambda = -scale*integral(cross,0,1)/G^2;
end
