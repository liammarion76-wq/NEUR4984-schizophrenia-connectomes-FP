%% 2. 
%% Reference networks from the control group

% Participation coefficient needs a module assignment. We define modules
% from the CONTROL group average only, then apply that same partition to
% every subject. If patients were included, their altered connectivity
% would shape the modules, and the participation comparison for the
% regional effect-size maps would be messed up
W_sc = mean(SC(:, :, group == 0), 3);

% FC reference = positive part of the control-average FC (Fisher z).
% Louvain's standard modularity needs non-negative weights, and positive
% FC is what defines functional systems. Negative FC participation for the later nodal measurements per subject
% is measured against this partition
W_fc = max(mean(FCz(:, :, group == 0), 3), 0);


%% Consensus Louvain

% Louvain is stochastic: each run can return a slightly different partition.
% Consensus clustering runs it many times, records how often each pair of
% regions lands in the same module (agreement matrix), then clusters that
% agreement matrix until the runs converge on one stable partition
gamma  = 1;      % resolution: higher = more, smaller modules
n_louv = 100;    % Louvain runs per network
tau    = 0.5;    % agreement below this is treated as noise and dropped

nets     = {W_sc, W_fc};
net_name = {'SC', 'FC'};
Ci = cell(1, 2);
Q  = zeros(1, 2);

for m = 1:2
    W = nets{m};

    % Run Louvain n_louv times; each column of Call is one partition
    Call = zeros(N, n_louv);
    q    = zeros(n_louv, 1);
    for r = 1:n_louv
        [Call(:, r), q(r)] = community_louvain(W, gamma);
    end

    % Agreement: fraction of runs in which regions i and j shared a module
    Agr = agreement(Call) / n_louv;

    % Cluster the agreement matrix into one consensus partition
    Ci{m} = consensus_und(Agr, tau, n_louv);
    Q(m)  = mean(q);

    fprintf('%s: %d modules, mean Q across runs = %.3f\n', ...
        net_name{m}, max(Ci{m}), Q(m));
end

Ci_SC = Ci{1};
Ci_FC = Ci{2};

% How similar are the structural and functional modules? Normalized mutual
% information: 0 = unrelated, 1 = identical partitions
[~, nmi_sc_fc] = partition_distance(Ci_SC, Ci_FC);
fprintf('SC vs FC partition similarity (NMI) = %.3f\n', nmi_sc_fc);

save(fullfile(out_dir, 'step2_partitions.mat'), 'Ci_SC', 'Ci_FC', ...
    'gamma', 'tau', 'n_louv', 'nmi_sc_fc');

%SC: 6 modules, mean Q across runs = 0.588
%FC: 3 modules, mean Q across runs = 0.249
%SC vs FC partition similarity (NMI) = 0.172


%% Table of module sizes and anatomical makeup

% For each module: size, regions per hemisphere, and its three most common
% parent (Desikan) regions, so modules can be described as "a visual module" instead of "module 3"
% desikan regions are what freesurfer works on, but thats fine cause its also what lausenne 2008 atlas is built on
% so we have no problems 
parent = regexprep(regexprep(labels, '_\d+$', ''), '^(lh|rh)_', '');

T_mod = table();
for m = 1:2
    for k = 1:max(Ci{m})
        in = Ci{m} == k;
        [pn, ~, pidx] = unique(parent(in));
        cnt = accumarray(pidx, 1);
        [~, ord] = sort(cnt, 'descend');
        top = strjoin(pn(ord(1:min(3, numel(ord)))), ', ');

        T_mod = [T_mod; table(net_name(m), k, sum(in), sum(in & is_lh), ...
            sum(in & ~is_lh), {top}, 'VariableNames', ...
            {'Network', 'Module', 'Size', 'LH', 'RH', 'TopRegions'})]; %#ok<AGROW>
    end
end
disp(T_mod)
writetable(T_mod, fullfile(out_dir, 'table2_modules.csv'));

% SC modules are mostly hemispheric and FC modules are bilateral, which is
% like a known structure/function difference
% if we do think we want more FC modules just raise gamma to like... 1.5 or
% 2. any more than that and we have too many and its pointless, but I think
% its good if we keep gamma at 1 having 3 modules for FC isnt a bad thing
% here its a small dataset
