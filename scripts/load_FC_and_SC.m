%% 1. 
%% Load SC and FC, keep cortical regions

% The .mat file holds one struct, SC_FC_Connectomes. Inside it, each
% connectivity type has a ctrl and schz field, and each of those is a
% 1 x 5 cell (one per scale). Cell {3} is a 234 x 234 x 27 array:
% region x region x subject
S = load(fullfile(data_dir, '27_SCHZ_CTRL_dataset.mat'));
D = S.SC_FC_Connectomes;
clear S                     % full file is very large, dont keep two copies 

% ixc lists which of the 234 rows/columns are cortical (drops subcortex and
% brainstem). Its order matches 'labels' from setup, so row i of every
% matrix below is region labels{i}
ixc = L.ixc{scale}(:);

% Stack both groups along the 3rd dimension (controls first, then patients)
% so every later step can loop over one array of 54 subjects.
% SC_density = fiber density (streamline count normalized for region size
% and fiber length), the standard SC weight in this dataset
SC = cat(3, D.SC_density.ctrl{scale},     D.SC_density.schz{scale});
FC = cat(3, D.FC_correlation.ctrl{scale}, D.FC_correlation.schz{scale});

% Keep only the cortical rows AND columns, and convert to double
SC = double(SC(ixc, ixc, :));
FC = double(FC(ixc, ixc, :));

% Group vector lines up with the 3rd dimension: 0 = CTRL, 1 = SCHZ.
% Every group comparison later uses this
n_ctrl = size(D.SC_density.ctrl{scale}, 3);
n_schz = size(D.SC_density.schz{scale}, 3);
group  = [zeros(n_ctrl, 1); ones(n_schz, 1)];
nS     = numel(group);


%% Clean matrices and split FC by sign

% Self-connections aren't meaningful (FC diagonal is r = 1 by definition)
% and they inflate strength, so zero the diagonal of every subject.
% A(1:N+1:end) indexes the diagonal of an N x N matrix.
% Any NaNs in SC are treated as "no connection"
for s = 1:nS
    A = SC(:, :, s);
    A(isnan(A)) = 0;
    A(1:N+1:end) = 0;
    SC(:, :, s) = A;

    F = FC(:, :, s);
    F(1:N+1:end) = 0;
    FC(:, :, s) = F;
end

% Fisher r-to-z: correlations are bounded at +/-1 and squashed near the
% ends, so averaging or t-testing raw r is biased. atanh(r) makes them
% roughly normal. Values are clipped just under 1 first because atanh(1) = Inf
FCz = atanh(min(max(FC, -0.999999), 0.999999));
for s = 1:nS
    tmp = FCz(:, :, s);
    tmp(1:N+1:end) = 0;
    FCz(:, :, s) = tmp;
end

% Split FC by sign so positive and negative connections are analyzed
% separately (efficiency can't handle negative weights).
% FCneg stores the magnitude of negative connections, so both matrices
% are non-negative
FCpos = max(FCz, 0);
FCneg = -min(FCz, 0);

% matrices should be symmetric (its an undirected networks) and
% FC should have no missing values at this scale.
% permute(X, [2 1 3]) transposes every subject's matrix at once
fprintf('SC symmetric: %d | FC symmetric: %d | NaNs in FC: %d\n', ...
    max(abs(SC - permute(SC, [2 1 3])), [], 'all') < 1e-10, ...
    max(abs(FC - permute(FC, [2 1 3])), [], 'all') < 1e-6, ...
    nnz(isnan(FC)));

% Find any region with zero structural connections in a subject. A node
% like that has undefined efficiency and participation, so we need to know
% about it before we look at per subject nodal measures, deg = number of SC connections per node per subject
deg = squeeze(sum(SC > 0, 2));
[iso_node, iso_subj] = find(deg == 0);
for k = 1:numel(iso_node)
    fprintf('Isolated node: %s in subject %d (group %d)\n', ...
        labels{iso_node(k)}, iso_subj(k), group(iso_subj(k)));
end

% Whole-brain summaries per subject, then averaged per group.
% Density = fraction of possible connections that exist;
% mean FC = average z across all region pairs (diagonal excluded)
dens = squeeze(sum(SC > 0, [1 2])) / (N * (N - 1));
mfc  = squeeze(sum(FCz, [1 2])) / (N * (N - 1));
fprintf('SC density  CTRL %.3f | SCHZ %.3f\n', mean(dens(group == 0)), mean(dens(group == 1)));
fprintf('Mean FC (z) CTRL %.3f | SCHZ %.3f\n', mean(mfc(group == 0)),  mean(mfc(group == 1)));

%SC symmetric: 1 | FC symmetric: 1 | NaNs in FC: 0
%Isolated node: rh_entorhinal_1 in subject 8 (group 0)
%SC density  CTRL 0.112 | SCHZ 0.115
%Mean FC (z) CTRL 0.161 | SCHZ 0.124

%% Demographics and Table 1

demo = D.demographics;

% Make sure the table rows are in the same order as our subjects
% (27 CTRL then 27 SCHZ). If this fails, the covariates would be attached
% to the wrong people
demo_group = double(~strcmpi(string(demo.Type), 'CTRL'));
assert(isequal(demo_group, group), 'Demographics rows are not in CTRL-then-SCHZ order');

% Age is only given in bins like '25_30'. Pull out the numbers in each bin
% and use the midpoint (e.g. 27.5) as a numeric age for covariates
age_bin = string(demo.AGE);
age_num = regexp(age_bin, '\d+', 'match');
age_mid = cellfun(@(x) mean(str2double(x)), age_num);

% Medication: string() then str2double works whether the column is
% stored as numbers, text, or categorical
med = str2double(string(demo.MEDICATION));

% Group comparison of age. Mann-Whitney (ranksum) rather than a t-test,
% because binned age isn't really continuous. uses statistics toolbox
p_age = ranksum(age_mid(group == 0), age_mid(group == 1));

% Table 1: one row per group
Group      = {'CTRL'; 'SCHZ'};
N_subj     = [sum(group == 0); sum(group == 1)];
Age_mean   = [mean(age_mid(group == 0)); mean(age_mid(group == 1))];
Age_SD     = [std(age_mid(group == 0));  std(age_mid(group == 1))];
N_medicated = [sum(med(group == 0) > 0); sum(med(group == 1) > 0)];
T1 = table(Group, N_subj, Age_mean, Age_SD, N_medicated);
disp(T1)
fprintf('Age group difference (Mann-Whitney): p = %.3f\n', p_age);

% Count of subjects in each age bin per group (shows the age gap directly)
[bins, ~, b] = unique(age_bin);
counts = accumarray([b, group + 1], 1);
T_age = table(bins, counts(:, 1), counts(:, 2), ...
    'VariableNames', {'AgeBin', 'CTRL', 'SCHZ'});
disp(T_age)

writetable(T1,    fullfile(out_dir, 'table1_demographics.csv'));
writetable(T_age, fullfile(out_dir, 'table1_age_bins.csv'));

% there is a couple of small differences here from the datsets published description but thats cause
% we are using bin midpoints since the ages are only given in bins like 25_30, but things all still line up
% importantly though for the regional effect-size map, Age group difference
% (Mann-Whitney): p = 0.010, which means we need to regress out age as a
% control. for the writeup on that part, we need to mention its age-adjusted and note that no sex data was available

% also this is a good data table for the writeup 