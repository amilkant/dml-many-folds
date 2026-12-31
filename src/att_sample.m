function [X,A,dY,pilotFolds] = att_sample(seed,n)
% ATT_SAMPLE  Independent Threefry draws and optional pilot validation folds.
% Only the outcome regression uses the controls. Generate the period-specific
% outcomes in the original order so the two implementations share the draws.
s = RandStream('Threefry','Seed',seed);
X = rand(s,n,3);
index = 0.25*(-X(:,1)+0.5*X(:,2)-0.25*X(:,3));
A = double(rand(s,n,1) < 1./(1+exp(-index)));
mu = 210+6.85*X(:,1).^2+3.425*(X(:,2)+X(:,3));
e0 = randn(s,n,1); e10 = randn(s,n,1);
e11 = randn(s,n,1); ev = randn(s,n,1);
effect = A.*mu+ev;
y0 = mu+effect+e0;
y1 = 2*mu+effect+(A.*e11+(1-A).*e10);
dY = y1-y0;
if nargout==4
    pilotFolds = zeros(n,2);
    for j=1:2
        eligible = find(A==0 | j==2);
        m = numel(eligible);
        perm = randperm(s,m)';
        % Put the residual observations in the fifth validation fold.
        pilotFolds(eligible(perm),j) = min(5,ceil((1:m)'/floor(m/5)));
    end
end
end
