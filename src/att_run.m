function att_run(R,outputDir,workers)
% ATT_RUN  ATT-DID coverage with product Epanechnikov local linear fits.
%   att_run(R,outputDir) runs the portable MATLAB implementation serially.
%   att_run(R,outputDir,workers) uses a parallel pool if workers>1.
%   A pool opened here is closed on return. Existing pools are preserved.
%   The independent pilot chooses c(1) for outcome growth among controls
%   and c(2) for the propensity score. t1 and t2 are unscaled estimates.
%   cov1 and cov2 use own-estimator plug-in standard errors. common is
%   DML1 coverage using DML2's standard error. The true ATT-DID is zero.
if nargin<3, workers=1; end
validateattributes(R,{'numeric'},{'integer','scalar','positive','<=',2000});
validateattributes(workers,{'numeric'},{'integer','scalar','positive'});
if ~isfolder(outputDir), mkdir(outputDir); end
out = fullfile(outputDir,'att_draws.mat');
assert(~isfile(out),'Choose a fresh output folder for the ATT-DID draws.')
n = 3000;
K = [2 5 10 15 20 25 30];
grid = 0.2+2.8*(0:19)/19;
[X,A,dY,folds] = att_sample(10252025,n);
loss = zeros(20,2); pilot_regularized = zeros(20,2);
for r=1:2
    Y = dY;
    if r==2, Y=A; end
    eligible = folds(:,r)>0;
    for j=1:numel(grid)
        [fit,pilot_regularized(j,r)] = local_linear(X,Y,eligible,folds(:,r),5,grid(j));
        loss(j,r) = mean((fit(eligible)-Y(eligible)).^2);
    end
end
[~,selected] = min(loss,[],1);
c = grid(selected);
fprintf('ATT-DID pilot. C_mu = %.8f, C_p = %.8f.\n',c(1),c(2))
master = RandStream('Threefry','Seed',8262022);
seeds = randi(master,2^32-1,R,1);
values = zeros(R,numel(K),9);
if workers>1
    if isempty(gcp('nocreate'))
        pool=parpool('threads',workers);
        cleanup=onCleanup(@() delete(pool)); %#ok<NASGU>
    end
    parfor (r=1:R, workers)
        values(r,:,:) = compute_draw(seeds(r),n,K,c);
    end
else
    for r=1:R
        values(r,:,:) = compute_draw(seeds(r),n,K,c);
        if mod(r,50)==0, fprintf('ATT-DID: %d/%d draws\n',r,R); end
    end
end
t1=values(:,:,1); t2=values(:,:,2);
se1=values(:,:,3); se2=values(:,:,4);
cov1=values(:,:,5); cov2=values(:,:,6); common=values(:,:,7);
regularized=values(:,:,8); clipped=values(:,:,9);
save(out,'n','R','K','c','t1','t2','se1','se2','cov1','cov2','common',...
     'regularized','clipped','grid','loss','pilot_regularized','seeds','-v7')
end

function results=compute_draw(seed,n,K,c)
[X,A,dY] = att_sample(seed,n);
results = zeros(1,numel(K),9);
z = 1.959963984540054;
for j=1:numel(K)
    k = K(j);
    fold = ceil((1:n)'/(n/k));
    [mu,badMu] = local_linear(X,dY,A==0,fold,k,c(1));
    [raw,badP] = local_linear(X,A,true(n,1),fold,k,c(2));
    p = min(0.95,max(0.05,raw));
    b = (A-(1-A).*p./(1-p)).*(dY-mu);
    % The true ATT is zero. Use the same cross-fitted scores for DML1 and DML2.
    aFold = sum(reshape(A,n/k,k),1);
    assert(all(aFold>0),'The ATT-DID denominator vanishes in one fold.')
    t1 = mean(sum(reshape(b,n/k,k),1)./aFold);
    t2 = sum(b)/sum(A);
    se1 = sqrt(sum((b-A*t1).^2))/sum(A);
    se2 = sqrt(sum((b-A*t2).^2))/sum(A);
    results(1,j,:) = [t1,t2,se1,se2,abs(t1)<=z*se1,abs(t2)<=z*se2,...
        abs(t1)<=z*se2,badMu+badP,nnz(p~=raw)];
end
assert(all(isfinite(results(:))),'Nonfinite ATT-DID result.')
end

function [pred,bad]=local_linear(X,Y,eligible,fold,k,c)
% Training sample size N sets the common bandwidth. Each local Gram is
% normalized by the number of training observations in that regression.
n = size(X,1);
h = c*(n-n/k)^(-1/7);
pred = zeros(n,1); bad = 0;
for f=1:k
    keep = eligible & fold~=f;
    x1=X(keep,1); x2=X(keep,2); x3=X(keep,3); y=Y(keep);
    target=find(fold==f);
    % Omit (3/4)^3 from the weights and rescale both eigenvalue cutoffs.
    ridge = 0.001*numel(y)*h^3/(0.75^3);
    for i=1:numel(target)
        idx=target(i);
        x=X(idx,1); z=X(idx,2); t=X(idx,3);
        % Accumulate upper triangle of the Gram matrix and its RHS in
        % a single pass. Basis [1, u, v, w], product Epanechnikov kernel.
        g00=0; g01=0; g02=0; g03=0; g11=0; g12=0; g13=0;
        g22=0; g23=0; g33=0; b0=0; b1=0; b2=0; b3=0;
        for j=1:numel(y)
            u=(x1(j)-x)/h;
            if abs(u)>=1, continue; end
            v=(x2(j)-z)/h;
            if abs(v)>=1, continue; end
            w=(x3(j)-t)/h;
            if abs(w)>=1, continue; end
            weight=(1-u*u)*(1-v*v)*(1-w*w);
            wu=weight*u; wv=weight*v; ww=weight*w;
            g00=g00+weight; g01=g01+wu; g02=g02+wv; g03=g03+ww;
            g11=g11+wu*u; g12=g12+wu*v; g13=g13+wu*w;
            g22=g22+wv*v; g23=g23+wv*w; g33=g33+ww*w;
            b0=b0+weight*y(j); b1=b1+wu*y(j); b2=b2+wv*y(j); b3=b3+ww*y(j);
        end
        G = [g00 g01 g02 g03; g01 g11 g12 g13; ...
             g02 g12 g22 g23; g03 g13 g23 g33];
        if min(eig(G))<ridge/2
            G=G+ridge*eye(4);
            bad=bad+1;
        end
        beta = G\[b0;b1;b2;b3];
        pred(idx)=beta(1);
    end
end
end
