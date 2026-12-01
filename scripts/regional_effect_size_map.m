%% 4. 
%% Age-adjusted group effect for every region and measure

% For each region we fit: measure = b0 + b1*group + b2*age.
% b1 is the patient-minus-control difference with age held constant.
% Age is centered so b0 stays interpretable; it doesn't change b1.
% Effect size d = b1 / residual SD, i.e. Cohen's d after removing age.
% Sex isn't available in this dataset, so it can't be included
X_full = [ones(nS, 1), group, age_mid - mean(age_mid)];

for k = 1:numel(meas_names)
    Y = nodal.(meas_names{k})';         % subjects x regions
    d = nan(N, 1);  t = nan(N, 1);  p = nan(N, 1);

    for i = 1:N
        % Drop missing values (the isolated SC node) for this region only
        ok = ~isnan(Y(:, i));
        X  = X_full(ok, :);
        y  = Y(ok, i);

        b   = X \ y;                    % least-squares fit
        res = y - X * b;
        df  = sum(ok) - size(X, 2);
        s2  = sum(res.^2) / df;         % residual variance
        covb = s2 * inv(X' * X);        % covariance of the coefficients

        t(i) = b(2) / sqrt(covb(2, 2));
        p(i) = 2 * tcdf(-abs(t(i)), df);
        d(i) = b(2) / sqrt(s2);
    end

    % Benjamini-Hochberg false discovery rate (FDR) test across the 219 regions of the map.
    % Sort p, scale each by (number of tests / rank), then take the running
    % minimum from the largest p downward so q never decreases with rank
    [ps, ord] = sort(p);
    qs = min(1, cummin(ps .* N ./ (1:N)', 'reverse'));
    q  = nan(N, 1);
    q(ord) = qs;

    eff.(meas_names{k}) = struct('d', d, 't', t, 'p', p, 'q', q);

    fprintf('%-20s  mean d = %+.2f | p < .05: %3d | q < .05: %3d\n', ...
        meas_names{k}, mean(d, 'omitnan'), sum(p < .05), sum(q < .05));
end

save(fullfile(out_dir, 'step4_effect_maps.mat'), 'eff', 'meas_names');


%% Table of regions surviving FDR

T_sig = table();
for k = 1:numel(meas_names)
    e   = eff.(meas_names{k});
    sig = find(e.q < .05);
    [~, ord] = sort(abs(e.d(sig)), 'descend');      % strongest effects first
    sig = sig(ord);
    if isempty(sig), continue; end
    T_sig = [T_sig; table(repmat(meas_names(k), numel(sig), 1), labels(sig), ...
        e.d(sig), e.t(sig), e.p(sig), e.q(sig), ...
        'VariableNames', {'Measure', 'Region', 'd', 't', 'p', 'q'})]; %#ok<AGROW>
end
disp(T_sig)
writetable(T_sig, fullfile(out_dir, 'table4_fdr_regions.csv'));


%% Surfaces and vertex-to-region mapping for brain maps

% The .annot file tells us which region every surface vertex belongs to.
% vert_reg{h}(v) = row of 'labels' for vertex v (NaN for medial wall /
% unknown), so any 219-value map can be painted onto the surface
surf_v = cell(1, 2);  surf_f = cell(1, 2);  vert_reg = cell(1, 2);
for h = 1:2
    [surf_v{h}, f] = read_surf(fullfile(bert_dir, [hemis{h} '.inflated']));
    surf_f{h} = f + 1;                   % FreeSurfer faces are 0-based %im freeeeesurfin'

    [~, vlab, ctab] = read_annotation(fullfile(bert_dir, ...
        [hemis{h} '.' annot_name '.annot']));
    reg = nan(size(vlab));
    for k = 1:ctab.numEntries
        idx = find(strcmp(labels, [hemis{h} '_' strtrim(ctab.struct_names{k})]));
        if ~isempty(idx), reg(vlab == ctab.table(k, 5)) = idx; end
    end
    vert_reg{h} = reg;
end


%% Figure of effect-size maps on the cortex

% Layout: rows = strength / efficiency / participation,
% columns = SC, FC+, FC- (each shown as left and right lateral views).
% FC- has no efficiency (shortest paths aren't defined for negative weights)
layout = {'SC_strength',      'FCpos_strength',      'FCneg_strength'
          'SC_efficiency',    'FCpos_efficiency',    '';
          'SC_participation', 'FCpos_participation', 'FCneg_participation'};
row_name = {'Strength', 'Efficiency', 'Participation'};
col_name = {'SC', 'FC (positive)', 'FC (negative)'};

% Diverging colormap: blue = lower in SCHZ, red = higher, white = no change.
% One shared, symmetric color scale so every map is directly comparable
nc   = 128;
cmap = [[linspace(0.15, 1, nc)', linspace(0.35, 1, nc)', ones(nc, 1)];
        [ones(nc, 1), linspace(1, 0.25, nc)', linspace(1, 0.15, nc)']];
all_d = cell2mat(cellfun(@(m) eff.(m).d, meas_names, 'UniformOutput', false));
cmax  = ceil(max(abs(all_d(:))) * 10) / 10;

figure('Color', 'w', 'Position', [50 50 1400 750]);
tl = tiledlayout(3, 6, 'TileSpacing', 'none', 'Padding', 'compact');
views = [-90 90];                        % lateral view of LH, then RH

for r = 1:3
    for c = 1:3
        for h = 1:2
            ax = nexttile(tl);
            name = layout{r, c};
            if isempty(name)
                axis(ax, 'off');
                if h == 1, text(ax, 1, 0.5, 'n/a', 'Units', 'normalized', ...
                        'HorizontalAlignment', 'center'); end
                continue
            end

            % Map each vertex's region d value to a color; vertices with no
            % region (medial wall) are drawn gray
            dvals = eff.(name).d;
            vals  = nan(size(vert_reg{h}));
            okv   = ~isnan(vert_reg{h});
            vals(okv) = dvals(vert_reg{h}(okv));
            ci  = round((min(max(vals, -cmax), cmax) + cmax) / (2 * cmax) * (2 * nc - 1)) + 1;
            rgb = repmat(0.8, numel(vals), 3);
            rgb(okv, :) = cmap(ci(okv), :);

            patch(ax, 'Vertices', surf_v{h}, 'Faces', surf_f{h}, ...
                'FaceVertexCData', rgb, 'FaceColor', 'interp', 'EdgeColor', 'none');
            axis(ax, 'equal', 'off');
            ax.Clipping = 'off';
            view(ax, views(h), 0);
            camlight(ax, 'headlight');
            material(ax, 'dull');
            lighting(ax, 'gouraud');

            if r == 1
                hemi_name = {'Left', 'Right'};
                title(ax, sprintf('%s: %s', col_name{c}, hemi_name{h}));
            end
            if c == 1 && h == 1
                text(ax, -0.15, 0.5, row_name{r}, 'Units', 'normalized', ...
                    'Rotation', 90, 'HorizontalAlignment', 'center', 'FontWeight', 'bold');
            end
        end
    end
end

% Shared colorbar: colormap and limits set on a tile so the bar matches
colormap(ax, cmap);
clim(ax, [-cmax cmax]);
cb = colorbar(ax);
cb.Layout.Tile = 'east';
cb.Label.String = {'Cohen''s d (age-adjusted)', ...
    '\leftarrow lower in SCHZ          higher in SCHZ \rightarrow'};
title(tl, 'Regional effect sizes: schizophrenia vs controls');
saveas(gcf, fullfile(fig_dir, 'fig1_effect_size_maps.png'));

%only showing the lateral views cause it would be too much for the
%presentation to show medial as well, but the medial views are here
% either way, the brain maps show the difference between the groups,
% regions by region, where d = patients minus controls, after adjusting for age.

% red means the measure is higher in schizophrenia than in controls
% blue means the measure is lower in schizophrenia than in controls
% white means no difference
% Positive FC means the two regions activity are correlated
% negative FC means the two regions activity are anti correlated 

% FCneg keeps only the negative correlations, flipped to positive numbers 
% so BCT can use them as weights. So negative strength is the total 
% amount of anti correlation a region has