function [fit,count,adj] = pl_smooth(x,ord,k,c,Y,check)
% PL_SMOOTH  Cross-fitted local linear regression on a scalar covariate.
% x is X-.5 in sorted order, ord maps back to observation indices and
% Y follows x. The product of the Epanechnikov kernel with each moment
% of degree j uses power sums up to degree j+2. Each training sum equals
% its full-window value less the contribution of the held-out fold.
n = numel(x);
N = n-n/k;
h = c*N^(-1/5);
cQ = .02;
group = floor((ord-1)/(n/k));
[L,H] = limits(x,h);
if k<n
    % Sort within each fold. The offsets keep adjacent folds disjoint.
    [xg,idx] = sort(x+(2*h+2)*group);
    [first,last] = limits(xg,h);
    Lg = zeros(n,1); Hg = Lg;
    Lg(idx) = first; Hg(idx) = last;
else
    idx = []; Lg = []; Hg = [];
end
x2 = x.*x;
x3 = x2.*x;
T = win([ones(n,1),x,x2,x3,x2.*x2,Y,x.*Y,x2.*Y,x3.*Y],L,H,idx,Lg,Hg);
% Center and scale the moments to u=(X_train-X_eval)/h.
u1 = (T(:,2)-x.*T(:,1))/h;
u2 = (T(:,3)-x.*(2*T(:,2)-x.*T(:,1)))/h^2;
u3 = (T(:,4)-x.*(3*T(:,3)-x.*(3*T(:,2)-x.*T(:,1))))/h^3;
u4 = (T(:,5)-x.*(4*T(:,4)-x.*(6*T(:,3)-x.*(4*T(:,2)-x.*T(:,1)))))/h^4;
f = .75/(N*h);
q0 = f*(T(:,1)-u2); q1 = f*(u1-u3); q2 = f*(u2-u4);
bad = .5*(q0+q2-hypot(q0-q2,2*q1))<cQ/2;
count = sum(bad);
q0(bad) = q0(bad)+cQ;
q2(bad) = q2(bad)+cQ;
alpha = f./(q0.*q2-q1.^2);
p0 = alpha.*q2;
p1 = -alpha.*q1;
[z0,z1] = weighted(T(:,6:end),x,h);
fit = p0.*z0+p1.*z1;
if nargout>2
    % Adjoint P'*(D-PD). Swapping the roles of the training and test
    % observations changes the sign of u and preserves both exclusions.
    a = Y-fit;
    b = [p0.*a,p1.*a];
    W = win([b,x.*b,x2.*b,x3.*b],L,H,idx,Lg,Hg);
    [s0,s1] = weighted(W,x,h);
    adj = s0(:,1)-s1(:,2);
end
if check
    % Compare boundary and interior fits with direct weighted regressions.
    for j = round(linspace(1,n,15))
        u = (x-x(j))/h;
        w = max(1-u.^2,0).*(group~=group(j));
        A = [ones(n,1),u];
        M = f*(A'*(w.*A));
        if min(eig(M))<cQ/2, M=M+cQ*eye(2); end
        beta = M\(f*(A'*(w.*Y)));
        assert(max(abs(fit(j,:)-beta(1,:)))<1e-5,'Local linear fit check failed.');
        if nargout>2
            pj = w.*(p0-p1.*u);
            assert(abs(a'*pj-adj(j))<1e-6,'Transpose check failed.');
        end
    end
end
end

function [L,H] = limits(t,h)
% Two moving indices locate a window in linear time after sorting.
n = length(t);
L = zeros(n,1); H = L;
lo = 1; hi = 1;
for i = 1:n
    while t(lo)<t(i)-h, lo=lo+1; end
    while hi<=n && t(hi)<=t(i)+h, hi=hi+1; end
    L(i) = lo; H(i) = hi;
end
end

function q = win(M,L,H,idx,Lg,Hg)
S = [zeros(1,size(M,2));cumsum(M,1)];
q = S(H,:)-S(L,:);
if isempty(idx)
    q = q-M;
else
    S = [zeros(1,size(M,2));cumsum(M(idx,:),1)];
    q = q-(S(Hg,:)-S(Lg,:));
end
end

function [z0,z1] = weighted(T,x,h)
% Epan. kernel sums without 3/(4Nh), absorbed into p0 and p1.
p = size(T,2)/4;
s = T(:,1:p);
v = T(:,p+1:2*p);
w = T(:,2*p+1:3*p);
y = T(:,3*p+1:4*p);
z0 = s-(w-x.*(2*v-x.*s))/h^2;
z1 = (v-x.*s)/h-(y-x.*(3*w-x.*(3*v-x.*s)))/h^3;
end
