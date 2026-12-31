function pl_run(R,inputPath,outputDir)
% PL_RUN  Simulate the paired partially linear models and the IV design.
% Input MAT files hold independent innovations, with the pilot in column 1.
% An empty inputPath uses MATLAB streams instead of the original PCG64 draws.
% K-fold partitions are contiguous balanced blocks in the original draw order.
validateattributes(R,{'numeric'},{'scalar','positive','integer','finite'});
assert(isfolder(outputDir),'Create the output directory first.');
for f = ["plm_draws.mat","plivm_draws.mat"]
    assert(~isfile(fullfile(outputDir,f)),'Use a fresh output directory.');
end
n = 3000;
K = [2 5 10 15 20 25 30];
gamma = [-20 -150];
grid = linspace(.2,3,20);
data = inputs('plm',n,R,inputPath);
x = data.X(:,1);
q = ((x-.5).^2-1/12)/2;
d = 85*q + data.V(:,1);
Y = [d, d+q*gamma+data.U(:,1)];
[c,loss,pilotRegularized] = cv(x,Y,grid,false);
fprintf('PLM pilot multipliers %.10f, %.10f\n',c);
mu = zeros(R,numel(K),2);
mse = mu;
regularized = mu;
for r = 1:R
    [a,ord] = sort(data.X(:,r+1)-.5);
    q = (a.^2-1/12)/2;
    d = 85*q+data.V(ord,r+1);
    for j = 1:numel(K)
        for bandwidth = unique(c)
            [fit,count,adj] = pl_smooth(a,ord,K(j),bandwidth,d,r==1);
            % Let P be the smoother and v=(I-P)D. Then the scaled DML2
            % error is L'*(gamma*q+U), L=sqrt(n)*(I-P)'*v/(v'*v).
            % Integrating out U conditional on X,D and split gives the
            % first two moments below. Both designs share the same draws.
            v = d-fit;
            L = sqrt(n)*(v-adj)/(v'*v);
            for g = find(c==bandwidth)
                mu(r,j,g) = gamma(g)*(L'*q);
                mse(r,j,g) = L'*L + mu(r,j,g)^2;
                regularized(r,j,g) = count;
            end
        end
    end
    if mod(r,500)==0, fprintf('PLM %d/%d\n',r,R); end
end
assert(all(isfinite(mu(:))) && all(isfinite(mse(:))));
save(fullfile(outputDir,'plm_draws.mat'),'K','c','gamma','mu','mse',...
     'regularized','grid','loss','pilotRegularized','n','R');
clear data

K = [K n];
data = inputs('plivm',n,R,inputPath);
[x,Y] = ivsample(data,1);
[c,loss,pilotRegularized] = cv(x,Y,grid,true);
fprintf('PLIVM pilot multiplier %.10f\n',c);
cov1 = nan(R,numel(K));
cov2 = cov1;
common = cov1;
regularized = cov1;
zcrit = 1.959963984540054;
for r = 1:R
    [x,Y] = ivsample(data,r+1);
    [a,ord] = sort(x-.5);
    for j = 1:numel(K)
        k = K(j);
        [fit,regularized(r,j)] = pl_smooth(a,ord,k,c,Y(ord,:),r==1);
        residual = Y;
        residual(ord,:) = Y(ord,:)-fit;
        % At theta0=1 the score is b, with slope -s.
        s = residual(:,1).*residual(:,2);
        b = residual(:,1).*(residual(:,3)-residual(:,2));
        G = sum(s);
        assert(isfinite(G) && G~=0,'Invalid full-sample denominator.');
        e2 = sum(b)/G;
        h2 = zcrit*norm(b-s*e2)/abs(G);
        cov2(r,j) = abs(e2)<=h2;
        if k<n
            sk = sum(reshape(s,[],k),1);
            assert(all(isfinite(sk) & sk~=0),'Invalid fold denominator.');
            e1 = mean(sum(reshape(b,[],k),1)./sk);
            h1 = zcrit*norm(b-s*e1)/abs(G);
            cov1(r,j) = abs(e1)<=h1;
            common(r,j) = abs(e1)<=h2;
        end
    end
    if mod(r,500)==0, fprintf('PLIVM %d/%d\n',r,R); end
end
save(fullfile(outputDir,'plivm_draws.mat'),'K','c','cov1','cov2',...
    'common','regularized','grid','loss','pilotRegularized','n','R');
end

function [x,Y] = ivsample(A,b)
x = A.X(:,b);
tv = A.T(:,b).*A.V(:,b);
z = x+A.V(:,b);
d = z+.8*tv;
y = d+x+(tv+A.U(:,b))/2;
Y = [z d y];
end

function [c,loss,reg] = cv(x,Y,grid,isIV)
% Separate five-fold pilots for the two PLM designs, on common observations.
[a,ord] = sort(x-.5);
y = Y(ord,:);
reg = zeros(numel(grid),1);
loss = zeros(numel(grid),size(y,2));
for j = 1:numel(grid)
    [p,reg(j)] = pl_smooth(a,ord,5,grid(j),y,true);
    loss(j,:) = mean((y-p).^2,1);
end
if isIV
    [~,idx] = min(sum(loss,2));
else
    [~,idx] = min(loss(:,1)+loss(:,2:3),[],1);
end
c = grid(idx);
end

function data = inputs(which,n,R,inputPath)
isIV = strcmp(which,'plivm');
if strlength(string(inputPath))>0
    file = fullfile(inputPath,[which '.mat']);
    data = load(file);
    names = {'X','V','U'};
    if isIV, names{end+1} = 'T'; end
    for j=1:numel(names)
        a = data.(names{j});
        assert(size(a,1)==n && size(a,2)>=R+1,'Too few innovations in %s.',file);
    end
    return
end
% Native MATLAB alternative with independent pilot and experiment streams.
% These integer seeds match the labels used in the PCG64 generator. The
% simulated observations differ because the random generators differ.
seeds = [2812202609 2812202608;28122027 28122026];
s1 = RandStream('mt19937ar','Seed',seeds(1+isIV,1));
s2 = RandStream('mt19937ar','Seed',seeds(1+isIV,2));
data.X = [rand(s1,n,1),rand(s2,n,R)];
data.V = [randn(s1,n,1),randn(s2,n,R)];
data.U = [randn(s1,n,1),randn(s2,n,R)];
if isIV
    data.T = 2*([rand(s1,n,1),rand(s2,n,R)]<.5)-1;
end
end
