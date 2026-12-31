% Debiased Machine Learning with Many Cross-Fitting Folds
% Quick replication of Figures 1-2 and Table I. No toolboxes are needed.
% Run this file from the MATLAB editor, or type demo_section6 in this folder.
[results,outputDir] = run_section6('demo');
fprintf('DML1 and DML2 coverage at K = 30 (percent)\n');
C=results.inference;
disp(C(C.K==30,{'model','n','K','coverage_prediction','coverage1','coverage2','common1'}));
fprintf('Five to ten folds. The last two columns are changes in n times MSE.\n');
T=results.gains;
disp(T(T.K1==5,{'gamma','pred_pct_bias','pct_bias','pred_mse','mse'}));
fprintf('See %s for the vector PDFs, CSVs and LaTeX table.\n',outputDir);
