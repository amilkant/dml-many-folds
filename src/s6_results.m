function results = s6_results(drawPath,out,verify)
%S6_RESULTS Recompute statistics from the individual simulation replications.
% Each row of a draw matrix is one replication, with common samples across K.
if nargin<3, verify=false; end
if ~isfolder(out), mkdir(out); end
att=load(fullfile(drawPath,'att_draws.mat'));
late=load(fullfile(drawPath,'late_draws.mat'));
iv=load(fullfile(drawPath,'plivm_draws.mat'));
pl=load(fullfile(drawPath,'plm_draws.mat'));
R=size(pl.mu,1);
assert(R>=2 && all([size(att.t1,1),size(late.t1,1),size(iv.cov2,1)]==R));
assert(isequal(pl.K(:)',[2 5 10 15 20 25 30]) && isequal(pl.gamma(:)',[-20 -150]));
n=3000;
% Standardized shifts are Lambda*K/sqrt(n*Sigma). ATT-DID has zero shift.
A=inference(att,"ATT-DID",n,0,NaN);
L=inference(late,"LATE",late.n,late.Lambda,late.Sigma);
I=inference(iv,"PLIVM",n,-1.2,1);
inferenceTable=[A;L;I];
writetable(inferenceTable,fullfile(out,'inference.csv'));
% Moments of sqrt(n)*(theta_hat - theta_0) in the two PLM calibrations.
K=pl.K(:); nf=numel(K); N=n*(1-1./K);
comparisons=[2 5;5 10;10 30];
accuracy=table(); gains=table();
for j=1:2
    gamma=pl.gamma(j)*ones(nf,1);
    h=pl.c(j)*N.^(-1/5);
    pred=85*gamma.*sqrt(n).*h.^4/100;
    cm=pl.mu(:,:,j); m2=pl.mse(:,:,j);
    bias=mean(cm,1)'; mse=mean(m2,1)';
    % Subtract the Monte Carlo variance of the estimated signed bias.
    sqBias=bias.^2-var(cm,0,1)'/R;
    variance=mse-sqBias;
    data=table(gamma,K,h,abs(pred),abs(bias),std(cm,0,1)'/sqrt(R),1+pred.^2,...
        mse,std(m2,0,1)'/sqrt(R),bias,sqBias,variance,sum(pl.regularized(:,:,j),1)',...
        'VariableNames',{'gamma','K','h','abs_bias_pred','abs_bias_sim','bias_se',...
        'mse_pred','mse_sim','mse_se','signed_bias','sq_bias','variance','regularized'});
    accuracy=[accuracy;data]; %#ok<AGROW>
    for b=1:size(comparisons,1)
        i1=find(K==comparisons(b,1)); i2=find(K==comparisons(b,2));
        err=m2(:,i1)-m2(:,i2);
        db=sqBias(i1)-sqBias(i2);
        row=table(gamma(1),K(i1),K(i2),100*(1-abs(pred(i2)/pred(i1))),...
            100*(1-abs(bias(i2)/bias(i1))),pred(i1)^2-pred(i2)^2,...
            mean(err),std(err)/sqrt(R),db,variance(i1)-variance(i2),...
            100*mean(err)/mse(i1),100*db/mean(err),...
            'VariableNames',{'gamma','K1','K2','pred_pct_bias','pct_bias','pred_mse',...
            'mse','paired_se','sq_bias','variance','pct_mse','share_sq_bias_pct'});
        gains=[gains;row]; %#ok<AGROW>
    end
end
assert(all(abs(gains.sq_bias+gains.variance-gains.mse)<1e-12));
writetable(accuracy,fullfile(out,'accuracy.csv'));
writetable(gains,fullfile(out,'gains.csv'));
s6_table(gains,out);
bandwidths=table(["ATT-DID";"ATT-DID";repmat("LATE",5,1);"PLIVM";"PLM";"PLM"],...
 ["change (controls)";"propensity";"Y given Z=1";"Y given Z=0";"D given Z=1";"D given Z=0";...
 "instrument propensity";"joint";"joint gamma=-20";"joint gamma=-150"],...
 [att.c(:);late.c(:);iv.c(:);pl.c(:)],'VariableNames',{'model','fit','constant'});
writetable(bandwidths,fullfile(out,'bandwidths.csv'));
if verify
    reference=fullfile(fileparts(fileparts(mfilename('fullpath'))),'reference');
    s6_verify(inferenceTable,accuracy,gains,bandwidths,R,reference);
end
results=struct('R',R,'inference',inferenceTable,'accuracy',accuracy,'gains',gains,...
    'bandwidths',bandwidths,'c',pl.c,'lambda',late.Lambda,'sigma',late.Sigma);
save(fullfile(out,'statistics.mat'),'results');
s6_figures(results,out);
fprintf('Results for %d replications saved in %s\n',R,out);
end

function data=inference(f,model,n,Lambda,Sigma)
K=f.K(:); R=size(f.cov1,1);
if isscalar(n), n=repmat(n,size(K)); else, n=n(:); end
shift=Lambda*K./sqrt(n);
if Lambda==0
    prediction=95*ones(size(K));
else
    z=1.959963984540054;
    cdf=@(u) 0.5*erfc(-u/sqrt(2));
    prediction=100*(cdf(z-shift/sqrt(Sigma))-cdf(-z-shift/sqrt(Sigma)));
end
na=nan(size(K)); med1=na; med2=na; oracle1=na;
if isfield(f,'t1')
    med1=sqrt(n).*median(f.t1,1)'; med2=sqrt(n).*median(f.t2,1)';
end
if isfield(f,'oracle1'), oracle1=100*mean(f.oracle1,1)'; end
% There is no DML1 comparison with one observation per fold.
prediction(K==n)=NaN; shift(K==n)=NaN;
data=table(repmat(model,size(K)),n,K,med1,med2,shift,100*mean(f.cov1,1)',...
    100*mean(f.cov2,1)',prediction,100*mean(f.common,1)',oracle1,...
    100*std(f.cov1,0,1)'/sqrt(R),100*std(f.cov2,0,1)'/sqrt(R),sum(f.regularized,1)',...
    'VariableNames',{'model','n','K','median1','median2','shift','coverage1','coverage2',...
    'coverage_prediction','common1','oracle1','mcse1_pp','mcse2_pp','regularized'});
end
