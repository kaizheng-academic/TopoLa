% Run from single_cell_clustering/simlr. Put the 30 expression files in data/.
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
settings = readtable(fullfile(here,'settings.csv'),'TextType','string');
setup_simlr_louvain;
results = table();
for i = 1:numel(items)
    raw = load(fullfile(folder,items(i).name),'in_X','labs');
    [~,name] = fileparts(items(i).name);
    rng('default');
    penalty = settings.lambda(settings.dataset == string(name));
    validateattributes(penalty,{'numeric'},{'scalar','finite','positive'});
    detail = paired_louvain(raw.in_X',raw.labs,penalty);
    save(fullfile(out,[name '_labels.mat']), 'detail');
    row = table(string(name),numel(raw.labs),penalty, ...
        mean(detail.ARI(1,:)),mean(detail.ARI(2,:)),mean(detail.NMI(1,:)),mean(detail.NMI(2,:)), ...
        'VariableNames',{'dataset','cells','lambda','ARI_baseline','ARI_TopoLa','NMI_baseline','NMI_TopoLa'});
    results = [results;row]; %#ok<AGROW>
end
writetable(results,fullfile(out,'Result.csv'));
disp(results);
