function [results,out] = run_section6(mode,R,out,inputPath)
%RUN_SECTION6 Reproduce the simulations, figures and Table I.
%   run_section6('demo')     Verified figures and table from saved replications.
%   run_section6('smoke',5)  Estimate all four models on a short fresh run.
%   run_section6('paper')    Full rerun using original random innovations.
%   run_section6('native')   Full rerun with new MATLAB PLM and IV samples.
% See README.md for dependencies, random streams and exact inputs.
if nargin<1, mode='demo'; end
mode=validatestring(mode,{'demo','smoke','paper','native'});
root=fileparts(mfilename('fullpath'));
originalPath=path;
restore=onCleanup(@() path(originalPath)); %#ok<NASGU>
if nargin<2 || isempty(R)
    if strcmp(mode,'smoke'), R=5; else, R=2000; end
end
validateattributes(R,{'numeric'},{'integer','scalar','>=',2,'<=',2000});
if ismember(string(mode),["paper","demo"])
    assert(R==2000,'Use 2000 for paper or demo mode.');
end
if nargin<3 || isempty(out)
    out=fullfile(root,'runs',[mode '_' char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))]);
end
assert(~isfolder(out) && ~isfile(out),'Choose a new destination for your output.');
if nargin<4 || isempty(inputPath), inputPath=fullfile(root,'inputs'); end
if strcmp(mode,'paper')
    assert(isfile(fullfile(inputPath,'plm.mat')) && isfile(fullfile(inputPath,'plivm.mat')),...
        'Place the two paper input MAT files in inputs/ or generate them with tools/make_inputs.py.');
else
    inputPath='';
end
addpath(fullfile(root,'src'));
mkdir(out);
if strcmp(mode,'demo')
    draws=fullfile(root,'reference');
else
    assert(~isempty(ver('stats')),'The LATE draws require Statistics and Machine Learning Toolbox.');
    draws=fullfile(out,'draws'); mkdir(draws);
    pl_run(R,inputPath,draws);
    late_run(R,draws,~strcmp(mode,'smoke'));
    workers=1;
    if R>=50 && license('test','Distrib_Computing_Toolbox')
        workers=6;
        pool=gcp('nocreate');
        if ~isempty(pool), workers=min(workers,pool.NumWorkers); end
    end
    att_run(R,draws,workers);
end
results=s6_results(draws,out,ismember(string(mode),["demo","paper"]));
end
