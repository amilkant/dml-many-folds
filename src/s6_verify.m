function s6_verify(I,A,G,B,R,ref)
% Independent paper values are used only after the statistics are calculated.
assert(R==2000,'The paper comparison requires 2,000 replications.');
p=readtable(fullfile(ref,'inference.csv'),'TextType','string');
assert(isequal(I.model,p.model));
compare(I,p,{'n','K','median1','median2','shift','coverage1','coverage2',...
    'coverage_prediction','common1','oracle1'},2e-7);
p=readtable(fullfile(ref,'accuracy.csv'));
compare(A,p,{'gamma','K','abs_bias_pred','abs_bias_sim','bias_se','mse_pred','mse_sim','mse_se'},1e-7);
p=readtable(fullfile(ref,'gains.csv'));
compare(G,p,{'gamma','K1','K2','pred_pct_bias','pct_bias','pred_mse','mse','paired_se',...
    'sq_bias','variance'},1e-6);
c=[1.084210526315789;3;3;3;3;3;0.347368421052632;3;0.347368421052632;0.347368421052632];
assert(max(abs(B.constant-c))<1e-10);
assert(~any(I.regularized) && ~any(A.regularized));
fprintf('PASS. All paper comparisons, pilot choices and regularization counts agree.\n');
end

function compare(got,ref,names,tol)
assert(height(got)==height(ref));
for i=1:numel(names)
    x=got.(names{i}); y=ref.(names{i});
    assert(isequal(isnan(x),isnan(y)),'Check missing values in %s.',names{i});
    d=abs(x(~isnan(y))-y(~isnan(y)));
    assert(all(d<=tol),'Mismatch in %s. Maximum difference %g',names{i},max(d));
end
end
