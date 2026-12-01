%% 5.
%% Spin permutations

% Neighboring regions have similar values in almost any brain map, so two
% unrelated maps can still correlate just because both are spatially smooth.
% A normal p value ignores this and is too liberal. The spin test builds a
% null that keeps the smoothness by rotating the sphere randomly, then giving each
% region the value of whichever rotated region lands closest to it.
% Left and right hemispheres get mirror-image rotations so the null map
% stays consistent cause hemispheres 

rng(rng_seed)          % reset so the spins don't depend on earlier random draws

F     = diag([-1 1 1]);                 % left-right mirror
idx_h = {find(is_lh), find(~is_lh)};
perms = zeros(N, n_spin);

for k = 1:n_spin
    % Random 3D rotation, make a random matrix perpendicular (QR), then fix the
    % sign so it's a proper rotation (determinant +1), not a reflection
    % apparently this is called orthogonalizing, which I hate, so im not
    % calling it that
    [R, U] = qr(randn(3));
    R = R * diag(sign(diag(U)));
    if det(R) < 0, R(:, 1) = -R(:, 1); end

    for h = 1:2
        ix  = idx_h{h};
        Rh  = R;
        if h == 2, Rh = F * R * F; end   % mirror the rotation for the RH
        rot = coords(ix, :) * Rh;

        % Distance from every original centroid (rows) to every rotated one
        cost = sqrt(max(0, sum(coords(ix, :).^2, 2) + sum(rot.^2, 2)' ...
                         - 2 * coords(ix, :) * rot'));

        % Hungarian matching, one-to-one assignment with the smallest total
        % distance, so every null map is a true reshuffle of the real values
        % (no region used twice, none dropped)
        M = matchpairs(cost, 1e6);
        perms(ix(M(:, 1)), k) = ix(M(:, 2));
    end
end

assert(all(sort(perms) == (1:N)', 'all'), 'A spin is not a valid permutation');
save(fullfile(out_dir, 'step5_spin_perms.mat'), 'perms');

%andddd spin #drwho


%% Correlate SC and FC effect maps, test against spins

% Each pair compares the SC effect map with the FC effect map for the same
% measure. Strength and participation are paired with both FC signs
pairs = {'SC_strength',      'FCpos_strength';
         'SC_strength',      'FCneg_strength';
         'SC_efficiency',    'FCpos_efficiency';
         'SC_participation', 'FCpos_participation';
         'SC_participation', 'FCneg_participation'};
n_pairs = size(pairs, 1);

r_obs   = zeros(n_pairs, 1);
p_param = zeros(n_pairs, 1);
p_spin  = zeros(n_pairs, 1);
r_null  = zeros(n_spin, n_pairs);

for j = 1:n_pairs
    x = eff.(pairs{j, 1}).d;       % SC effect map (gets spun)
    y = eff.(pairs{j, 2}).d;       % FC effect map (held fixed)

    % Spearman correlation, robust to outlier regions and only
    % assumes a consistent relationship
    [r_obs(j), p_param(j)] = corr(x, y, 'Type', 'Spearman');

    % Null distribution, correlate every spun SC map with the real FC map.
    % x(perms) is N x n_spin, so corr returns all n_spin values at once
    r_null(:, j) = corr(x(perms), y, 'Type', 'Spearman');

    % Two-sided spin p, fraction of spins at least as extreme as observed
    % (+1 in numerator and denominator counts the real map as one of them)
    p_spin(j) = (1 + sum(abs(r_null(:, j)) >= abs(r_obs(j)))) / (1 + n_spin);
end

% FDR across the 5 pairs (same Benjamini-Hochberg FDR steps as before)
[ps, ord] = sort(p_spin);
qs = min(1, cummin(ps .* n_pairs ./ (1:n_pairs)', 'reverse'));
q_spin = nan(n_pairs, 1);
q_spin(ord) = qs;


%% Table of SC-FC correspondence

% p_param is the ordinary correlation p value, shown next to p_spin so the
% paper can show how much the spatial null matters
pair_name = strcat(pairs(:, 1), {' vs '}, pairs(:, 2));
T_spin = table(pair_name, r_obs, p_param, p_spin, q_spin, ...
    'VariableNames', {'Pair', 'Spearman_r', 'p_parametric', 'p_spin', 'q_spin'});
disp(T_spin)
writetable(T_spin, fullfile(out_dir, 'table5_spin_test.csv'));


%% Figure of SC vs FC effect maps with spin nulls

% Top row: each region's SC effect vs its FC effect.
% Bottom row: correlations from 1000 spins, with the observed r in red
short = {'Strength (FC+)', 'Strength (FC-)', 'Efficiency (FC+)', ...
         'Participation (FC+)', 'Participation (FC-)'};

figure('Color', 'w', 'Position', [50 50 1500 600]);
tl = tiledlayout(2, n_pairs, 'TileSpacing', 'compact', 'Padding', 'compact');

for j = 1:n_pairs
    x = eff.(pairs{j, 1}).d;
    y = eff.(pairs{j, 2}).d;

    ax = nexttile(tl, j);
    scatter(ax, x, y, 18, [0.3 0.3 0.3], 'filled', 'MarkerFaceAlpha', 0.6);
    hold(ax, 'on')
    b = polyfit(x, y, 1);                          % trend line, for display
    xl = [min(x) max(x)];
    plot(ax, xl, polyval(b, xl), 'r', 'LineWidth', 1.5);
    xline(ax, 0, ':');  yline(ax, 0, ':');
    hold(ax, 'off')
    xlabel(ax, 'SC effect (d)');
    if j == 1, ylabel(ax, 'FC effect (d)'); end
    title(ax, {short{j}, sprintf('r = %.2f, p_{spin} = %.3f', r_obs(j), p_spin(j))});
    axis(ax, 'square');

    ax = nexttile(tl, n_pairs + j);
    histogram(ax, r_null(:, j), 40, 'FaceColor', [0.7 0.7 0.7], 'EdgeColor', 'none');
    xline(ax, r_obs(j), 'r', 'LineWidth', 2);
    xlabel(ax, 'Spearman r (spun)');
    if j == 1, ylabel(ax, 'Count'); end
    axis(ax, 'square');
end

title(tl, 'Do structural and functional alterations co-localize? (219 cortical regions, 1000 spins)');
saveas(gcf, fullfile(fig_dir, 'fig2_spin_test.png'));

%% ok so things are kinda weird hi nithya heres whats happening
% overall rn to answer our question: structural and functional alterations in schizophrenia are spatially dissociated in this sample. Regions where SC changes are not the regions where FC changes
% this fits the global pattern from before, SC goes slightly up while positive FC goes down broadly
% earlier work (e.g. Skudlarski et al., 2010) described structure and
% function as decoupled in schizophrenia rather than impaired together,
% which this null test does support

% right now im kinda sick of coding stuff but I think tomorrow im gonna ask
% puxeddu if its fine with these new results to change out the last two metrics
% I had on there to test (NBS and rich clubs) for just doing the structure
% function coupling analysis since atp those other two metrics arent going
% to address anything that isnt already addressed somewhere else in the
% code. ive tried to comment stuff as best I can for now so that it makes
% sense for you but if you need me to explain anything lmk i got u 
% but the figure in this file and in the regional effect size map are
% good for the paper and the presentation, as well as the table in
% Load_FC_and_SC, the modularity scores in the
% consenses_louvain_reference_partition file, and also probably the table
% in the per_subject_nodal_measurements
