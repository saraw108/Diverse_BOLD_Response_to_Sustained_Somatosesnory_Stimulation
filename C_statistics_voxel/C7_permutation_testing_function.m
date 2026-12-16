function C7_permutation_testing_function(perm)

% permutation statistics for 4D data following 1st level FIR and then 2nd
% level ANOVA to correct for multiple comparisons introduced by temporal dimension
% finally: report results in 4D table

% roadmap:
% 1.    calculate contrasts per permutation if necessary
% 2.    calculate distribution for comparison by looping over permuted 2nd
%       levels: keep largest (4D) cluster size --> calculate cut-off
% later:
% 3.    calculate 4D clusters for analysis of interest --> apply cut-off
% 4.    extract further info from analysis of interest and create
%       statistical output for all significant clusters:
%           - size
%           - cluster p-value (based on comparison distribution)
%           - peak voxel (x y z)
%           - peak time point (bin / s)
%           - peak F-value
%           - peak z-value


%% input: general
addpath('/path/to/D_permutation_testing');   % working dir
SPM_path = '/path/to/spm12';
addpath(SPM_path)

perm_dir = '/path/to/permutations+bsl+allinone';

cluster_forming_p = 0.001;
df2 = 31*116*2;   % (n - 1) * bins * 2
num_bins = 113;
bsl = 3; % are there baselines still in the contrasts? only for 4-8 and 8-4
bsl_contr = 0;

all_clusters = 0;   % 0 = take only the largest cluster; > 0 = minimal cluster size to contribute
per_cluster = 0;    % number of clusters to include, e.g. 6

this_sign = -1;   % positive (1) or negative (-1) clusters?
this_block = '4'; % or '8' or '4-8' or '8-4'

%% 1: contrasts for all permutations
only_perm = perm;   % run contrasts only for this permutation
perm_name = '2nd_level_bsl-3_contr_both_compare4-8_116_bins_factorial_PERMIUTATION-';

%% 2: creation of distribution from permutations
perm_p_val = 0.05;   % top x per-cent
load_dist = [''];    % e.g. 'distribution_comparison_100perms.mat'
exp_plot = 0;
plot_result = 0;
redistribute_dist = 0;   % 0 = no, 1 = yes, flatten, 2 = yes, take maximum statistics
if this_sign == 1
    save_str = ['block-' this_block '_positive_'];
else
    save_str = ['block-' this_block '_negative_'];
end

%% 3: results
within_cluster_stats = 0;
min_k_3D = [10];
save_3D_masks = 0;
% mask uncorrected results with these to have 4D error correction:
if this_sign == 1
    mask_save_dir = ['/path/to/permutations_masks/block-' this_block '_3D_masks_positive'];
else
    mask_save_dir = ['/path/to/permutations_masks/block-' this_block '_3D_masks_negative'];
end

if ~exist(mask_save_dir)
    mkdir(mask_save_dir);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% put steps here:
analysis_switch = [1 2];   % e.g. 1 2 3
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% compute:
for a = analysis_switch
    switch a

        %% create F-maps
        case 1

            cd(perm_dir);
            perms = dir('2nd*');

            if only_perm == 0

                perm_num = size(perms,1);
                disp([num2str(perm_num) ' permuted 2nd levels found. Calculating Fmaps...'])
                for p = 1:perm_num
                    this_dir = [perms(p,1).folder filesep perms(p,1).name];
                    disp(this_dir)
                    C8_contrasts_function(this_dir, num_bins, bsl, bsl_contr)
                end

            else

                this_dir = [perm_dir filesep perm_name num2str(only_perm)];
                disp(this_dir)
                C8_contrasts_function(this_dir, num_bins, bsl, bsl_contr)

            end

        %% create distribution
        case 2

            cd(perm_dir);
            perms = dir('2nd*');
            perm_num = size(perms,1);
            disp([num2str(perm_num) ' permuted 2nd levels found. Calculating distribution...'])

            if all_clusters == 0
                size_distribution = zeros(size(perms));
            else
                size_distribution = [];
            end

            for p = 1:perm_num

                this_dir = [perms(p,1).folder filesep perms(p,1).name];
                if mod(p,10) == 0
                    disp(['Currently reading the ' num2str(p) 'th permutation...'])
                end

                if all_clusters == 0
                    [maxArea_p, ~, ~, ~, ~, ~] = C9_cluster_detection_4D(this_dir, cluster_forming_p, df2, 1, num_bins, this_sign, this_block, bsl);
                    size_distribution(p,1) = maxArea_p;
                elseif per_cluster == 0
                    [~, ~, ~, ~, CC, ~] = C9_cluster_detection_4D(this_dir, cluster_forming_p, df2, all_clusters, num_bins, this_sign, this_block, bsl);
                    this_prop = regionprops(CC, "Area");
                    size_distribution = [size_distribution; [this_prop.Area]'];
                else
                    [~, ~, ~, ~, CC, ~] = C9_cluster_detection_4D(this_dir, cluster_forming_p, df2, all_clusters, num_bins, this_sign, this_block, bsl);
                    this_prop = regionprops(CC, "Area");
                    this_prop_areas = [this_prop.Area];
                    this_prop_sorted = sort(this_prop_areas, "descend");
                    size_distribution = [size_distribution; this_prop_sorted(1:per_cluster)];
                end
            end

            total_number = size(size_distribution,1);
            [size_distribution_sorted, ~] = sort(size_distribution, 1);   % so that B = A(I)
            cutoff = size_distribution_sorted(round(total_number*(1-perm_p_val)), :);
            disp(['at p-value of ' num2str(perm_p_val) ' the smallest significant cluster has a size of ' num2str(cutoff(1))])
            save(['distribution_ttests_' save_str num2str(total_number) 'perms'], 'size_distribution_sorted');

    end
end

end   % function