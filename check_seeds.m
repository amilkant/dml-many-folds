function out=check_seeds()
%CHECK_SEEDS Regenerate and compare the first five draws in every design.
% Run python tools/make_inputs.py before using this check.
root=fileparts(mfilename('fullpath'));
originalPath=path;
cleanup=onCleanup(@() path(originalPath)); %#ok<NASGU>
addpath(fullfile(root,'src'));
ref=fullfile(root,'reference');
inputPath=fullfile(root,'inputs');
assert(isfile(fullfile(inputPath,'plm.mat')) && isfile(fullfile(inputPath,'plivm.mat')),...
    'First run python tools/make_inputs.py from the repository root.');
master=RandStream('Threefry','Seed',8262022);
schedule=randi(master,2^32-1,2000,1);
assert(isequal(schedule,readmatrix(fullfile(root,'src','late_seeds.csv'))));
assert(numel(unique(schedule))==2000 && ~ismember(10252025,schedule));
for f={'att_draws.mat','late_draws.mat'}
    original=load(fullfile(ref,f{1}),'seeds');
    assert(isequal(original.seeds(:),schedule),'Unexpected seed schedule in %s.',f{1});
end
fprintf('PASS. Both treatment-effect designs share the 2,000 Threefry seeds.\n');
R=5;
out=fullfile(root,'runs',['seeds_' char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))]);
assert(~isfolder(out)); mkdir(out);
pl_run(R,inputPath,out);
late_run(R,out,true);
att_run(R,out,1);
compare_draws(ref,out,'att',R,{'t1','t2','cov1','cov2','common','seeds','regularized'});
compare_draws(ref,out,'late',R,{'t1','t2','cov1','cov2','common','oracle1','oracle2','seeds','regularized'});
compare_draws(ref,out,'plm',R,{'mu','mse','regularized'});
compare_draws(ref,out,'plivm',R,{'cov1','cov2','common','regularized'});
fprintf('PASS. First five replications and selected bandwidths agree in every design.\n');
end

function compare_draws(ref,out,name,R,fields)
file=[name '_draws.mat'];
a=load(fullfile(ref,file)); b=load(fullfile(out,file));
assert(isequal(a.K,b.K) && max(abs(a.c(:)-b.c(:)))<1e-12,'Check K or pilot for %s.',name);
for i=1:numel(fields)
    key=fields{i}; v=a.(key); v=v(1:R,:,:); w=b.(key);
    assert(isequal(size(v),size(w)) && isequal(isnan(v),isnan(w)),...
        'Check dimensions or missing entries for %s, field %s.',name,key);
    used=~isnan(v);
    tol=0;
    if ismember(string(key),["t1","t2","mu","mse"]), tol=1e-7; end
    assert(all(abs(double(v(used))-double(w(used)))<=tol),...
        'Check %s, field %s.',name,key);
end
end
