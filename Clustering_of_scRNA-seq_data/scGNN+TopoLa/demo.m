% Run after code/prepare.py and code/train.py quick.
% Each stage uses the same directed 10-neighbor graph.
base = fileparts(mfilename('fullpath'));
cd(base);
addpath(fullfile(base, 'code'));
python = getenv('TOPOLA_PYTHON');
if isempty(python), python = 'python3'; end
for first = [0 5]
    sweep('quick', 'direct', 1, 1, first:first+4);
    status = system(sprintf('"%s" code/score.py %d', python, first));
    assert(status == 0, 'Check the Python environment and all input graphs.');
end
disp(readtable('results/quick_direct_5/best.csv'));
