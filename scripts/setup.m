%% INFO
% NEUR 4984 Final Project: do SC alterations in schizophrenia co-localize
% with FC alterations?
% Liam Marion, Nithya Ramani, Bonnie Mchone
% Dataset: Vohryzek et al. (2020), 27 SCHZ + 27 CTRL, Lausanne 2008
% Scale 3 = 234 regions; all analyses use the 219 cortical regions so every
% map is on the same node set as the later spin test.


%% Setup

clearvars
clc
close all

addpath(genpath('/Users/liammarion76/MATLAB/BCT/2019_03_03_BCT/'));

project_dir = '/Users/liammarion76/PROJECTS-CLASS/NEUR 4984/final project';
data_dir    = fullfile(project_dir, 'data');
fig_dir     = fullfile(project_dir, 'figures');
out_dir     = fullfile(project_dir, 'outputs');
bert_dir    = fullfile(data_dir, 'bert4lausanne2008');
addpath(genpath(fullfile(project_dir, 'functions')));

% Dataset scales: 1 = 83, 2 = 129, 3 = 234, 4 = 463, 5 = 1015 regions.
% The atlas files use their own scale names; 234 regions = 'myaparc_125'
scale      = 3;
annot_name = 'myaparc_125';

rng_seed = 2026;     % makes Louvain, spins, and network based statistics(NBS) reproducible
rng(rng_seed)
n_spin   = 1000;     % spin-test rotations (Spin test of SC vs FC effect maps)
n_nbs    = 5000;     % NBS permutations (NBS on SC and FC)


%% Cortical region labels

% ixc{scale}  = cortical rows/columns of the full matrix (used in loading and preprocessing of SC/FC)
% llist{scale} = names of those regions, in the same order
L = load(fullfile(data_dir, 'labels_index_CORTICAL_Laus2008_all_scales.mat'));

% strtrim fixes 4 labels with a trailing space (rostralmiddlefrontal_4/_5)
labels = strtrim(L.llist{scale}(:));
N      = numel(labels);                  % 219
is_lh  = strncmp(labels, 'lh_', 3);      % spin test rotates hemispheres separately

%% 0. 
%% Region Centroids on the sphere

coords = nan(N, 3);    % NaN = not matched yet, so misses are easy to catch
hemis  = {'lh', 'rh'}; % lh = left hemisphere, rh = right hemisphere

for h = 1:2
    % Sphere vertices, rescale from radius ~100 mm to a unit sphere
    [verts, ~] = read_surf(fullfile(bert_dir, [hemis{h} '.sphere']));
    verts = verts ./ vecnorm(verts, 2, 2);

    % vlab = region code for each vertex
    % ctab.struct_names{k} = region name, ctab.table(k,5) = its code in vlab
    [~, vlab, ctab] = read_annotation(fullfile(bert_dir, ...
        [hemis{h} '.' annot_name '.annot']));

    for k = 1:ctab.numEntries
        % Match the dataset's naming, e.g. 'lh_' + 'precentral_3'
        name = [hemis{h} '_' strtrim(ctab.struct_names{k})];
        idx  = find(strcmp(labels, name));
        if isempty(idx), continue; end   % 'unknown', corpus callosum, etc.

        % Centroid = mean of the region's vertices, pushed back onto the sphere
        c = mean(verts(vlab == ctab.table(k, 5), :), 1);
        coords(idx, :) = c / norm(c);
    end
end


%% Check matching and save

missing = labels(any(isnan(coords), 2));
fprintf('%d regions, %d left / %d right, %d unmatched\n', ...
    N, sum(is_lh), sum(~is_lh), numel(missing));   % expect 219, 111 / 108, 0
disp(missing)
assert(isempty(missing), 'Some regions did not match an annotation label');
% on run, output: 219 regions, 111 left / 108 right, 0 unmatched

save(fullfile(data_dir, 'lausanne234_sphere_centroids.mat'), ...
    'coords', 'labels', 'is_lh');
% this is needed for the spin test later on
