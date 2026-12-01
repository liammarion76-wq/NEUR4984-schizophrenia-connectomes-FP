%% 3. 
%% Set up storage

% Every measure is stored as an N x nS matrix (region x subject) in one
% struct, so the regional effect size map can loop over the field names and treat all measures
% the same way
meas_names = {'SC_strength', 'SC_efficiency', 'SC_participation', ...
    'FCpos_strength', 'FCpos_efficiency', 'FCpos_participation', ...
    'FCneg_strength', 'FCneg_participation'};
for k = 1:numel(meas_names)
    nodal.(meas_names{k}) = nan(N, nS);
end


%% Compute nodal measures for every subject

for s = 1:nS
    A  = SC(:, :, s);
    Fp = FCpos(:, :, s);
    Fs = FCz(:, :, s);           % signed FC, used for signed participation

    % --- Strength: sum of a region's connection weights ---
    nodal.SC_strength(:, s)    = strengths_und(A)';
    nodal.FCpos_strength(:, s) = sum(Fp, 2);
    nodal.FCneg_strength(:, s) = sum(FCneg(:, :, s), 2);

    % --- Nodal efficiency: how easily a region reaches every other region ---
    % Shortest paths need distances: strong connection = short distance, 
    % so length = 1/weight (weight_conversion leaves zeros as
    % "no connection"). distance_wei finds the shortest path length
    % between every pair of regions. Nodal efficiency = mean of 1/path length
    % from a region to all others; unreachable pairs (Inf) contribute 0
    for net = {'SC', 'FCpos'}
        if strcmp(net{1}, 'SC'), W = A; else, W = Fp; end
        invD = 1 ./ distance_wei(weight_conversion(W, 'lengths'));
        invD(1:N+1:end) = 0;              % ignore self-paths
        invD(~isfinite(invD)) = 0;
        nodal.([net{1} '_efficiency'])(:, s) = sum(invD, 2) / (N - 1);
    end

    % --- Participation coefficient: how evenly a region's connections are
    % spread across the modules from the consensus louvain (0 = all within its own module,
    % near 1 = spread evenly over all modules) ---
    nodal.SC_participation(:, s) = participation_coef(A, Ci_SC);

    % participation_coef_sign splits signed FC into its positive and negative
    % parts and returns participation for each, using the FC modules
    [Ppos, Pneg] = participation_coef_sign(Fs, Ci_FC);
    nodal.FCpos_participation(:, s) = Ppos;
    nodal.FCneg_participation(:, s) = Pneg;

    if mod(s, 9) == 0, fprintf('  subject %d / %d done\n', s, nS); end
end

% A region with no structural connections gets strength 0, efficiency 0, and participation 0 from BCT. 
% Those are not real values, just missing data, so im setting them to NaN so they don't drag that
% subject's values down in the group comparison
for s = 1:nS
    iso = deg(:, s) == 0;
    nodal.SC_strength(iso, s)      = NaN;
    nodal.SC_efficiency(iso, s)    = NaN;
    nodal.SC_participation(iso, s) = NaN;
end

save(fullfile(out_dir, 'nodal_measures.mat'), 'nodal', 'meas_names');


%% Table of whole-brain average of each measure per group

% Average each measure over regions for every subject, then compare groups.
% This shows the global differences (e.g. the overall FC drop from the loading and preprocessing)
% that sit underneath the regional maps
T_glob = table();
for k = 1:numel(meas_names)
    x  = mean(nodal.(meas_names{k}), 1, 'omitnan')';     % one value per subject
    x0 = x(group == 0);
    x1 = x(group == 1);
    [~, p] = ttest2(x1, x0);
    T_glob = [T_glob; table(meas_names(k), mean(x0), std(x0), mean(x1), std(x1), p, ...
        'VariableNames', {'Measure', 'CTRL_mean', 'CTRL_SD', 'SCHZ_mean', 'SCHZ_SD', 'p'})]; %#ok<AGROW>
end
disp(T_glob)
writetable(T_glob, fullfile(out_dir, 'table3_global_measures.csv'));

% Positive FC strength and efficiency are lower in patients (p = .027 and
% .020), this is a consistent finding in schizophrenia literature
% Negative FC trends higher in patients (p = .068), consistent with FC
% distribution shifting overall downwards
% Participation doesn't differ globally. who cares. its fine

%kinda weird though: SC strength is HIGHER in schizophrenics. few things
%could explain this, mainly that 1. this is a small dataset 2. fiber
%density normalization by region size and fiber length, which could shift
%stuff around or 3. tractography is sensitive to head movements, and the
%patients probably moved more than the controls

% also none of the p values are adjusted yet, that comes when we do the
% regional effect-size maps (which is next!)