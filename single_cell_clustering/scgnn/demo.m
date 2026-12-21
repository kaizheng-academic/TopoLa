% Run after prepare.py and train.py quick.
base = fileparts(mfilename('fullpath'));
cd(base);
addpath(fullfile(base,'scripts'));
python = getenv('TOPOLA_PYTHON');
if isempty(python), python = 'python3'; end
run_paired_graphs;
status = system(sprintf('"%s" scripts/score.py',python));
assert(status==0,'Check the Python environment and all input graphs.');
disp(readtable('results/quick_direct_5/Result.csv'));
