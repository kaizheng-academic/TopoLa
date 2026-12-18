% Run from SIMLR+TopoLa. Put the 30 expression files in data/.
% Set TOPOLA_DATA to another directory or TOPOLA_DATASET to a single ID.
here = fileparts(mfilename('fullpath'));
addpath(here);
folder = getenv('TOPOLA_DATA');
if isempty(folder), folder = fullfile(here,'data'); end
out = fullfile(here,'runs');
if ~isfolder(out), mkdir(out); end
items = dir(fullfile(folder,'*.mat'));
id = getenv('TOPOLA_DATASET');
if ~isempty(id), items = items(strcmp({items.name},[id '.mat'])); end
assert(~isempty(items),'No MAT files found in %s',folder);
results = table();
for i = 1:numel(items)
    raw = load(fullfile(folder,items(i).name),'in_X','labs');
    [~,name] = fileparts(items(i).name);
    rng('default');
    [best,grid,detail] = SIMLR_Louvain_search(raw.in_X',raw.labs);
    writetable(grid, fullfile(out,[name '_grid.csv']));
    save(fullfile(out,[name '_labels.mat']), 'detail');
    row = table(string(name),numel(raw.labs),best.lambda(2), ...
        best.ARI(1),best.ARI(2),best.NMI(1),best.NMI(2), ...
        'VariableNames',{'dataset','cells','lambda','ARI_baseline','ARI_TopoLa','NMI_baseline','NMI_TopoLa'});
    results = [results;row]; %#ok<AGROW>
end
writetable(results,fullfile(out,'Result.csv'));
disp(results);
