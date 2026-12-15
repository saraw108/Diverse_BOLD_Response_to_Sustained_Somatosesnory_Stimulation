function create_grid_from_surface(only_subject)

%% setup

addpath('/path/to/spm12');

src_dir = '/path/to/nilearn_fsavg6_sm6_fir_bsl_contr';

sjs = [only_subject];
conditions = {'4', '8'};
bins = 113;

overwrite = 0;

example_dir = '/path/to/surface_based/meeg_example';


template_path = '/path/to/surface_based/templates/fsaverage_midres_templates';
src_fold = 'from_FS_and_nilearn';


map_dir = ['/path/to/surface_based/mappings' filesep 'FSavg' num2str(fsaverage)];

if ~exist(map_dir, 'dir')
    mkdir(map_dir);
end

l_flat = gifti([template_path filesep 'flat_left.gii']);
r_flat = gifti([template_path filesep 'flat_right.gii']);

l_pos_flat = l_flat.vertices;
r_pos_flat = r_flat.vertices;

l_actually_flat = cast(find(l_pos_flat(:,3) == 0), 'single');
r_actually_flat = cast(find(r_pos_flat(:,3) == 0), 'single');
if ~exist([map_dir filesep 'actually_flat_lh.mat'], 'file') || overwrite == 1
    save([map_dir filesep 'actually_flat_lh.mat'], "l_actually_flat");
end
if ~exist([map_dir filesep 'actually_flat_rh.mat'], 'file') || overwrite == 1
    save([map_dir filesep 'actually_flat_rh.mat'], "r_actually_flat");
end

l_vertices_one_side = length(l_actually_flat);
r_vertices_one_side = length(r_actually_flat);

l_flat_xy = l_pos_flat(l_actually_flat, 1:2);
r_flat_xy = r_pos_flat(r_actually_flat, 1:2);

% Build reference grids and padding from a single bin of one subject
ref_l_g = zeros(l_vertices_one_side, 1);
ref_r_g = zeros(r_vertices_one_side, 1);
for b = 1:bins % random sj
    ref_l_g(:, b) = gifti([src_dir filesep 'sub-027/sub-027_condition1_left_bin-' sprintf('%03d', b-1) '_vs_bsl_beta_data.gii']).cdata(l_actually_flat);
    ref_r_g(:, b) = gifti([src_dir filesep 'sub-027/sub-027_condition1_right_bin-' sprintf('%03d', b-1) '_vs_bsl_beta_data.gii']).cdata(r_actually_flat);
end

[l_first_grid, ~, ~, ~, forward_map_l, ~] = perfectMapping(l_flat_xy(:,1), l_flat_xy(:,2), ref_l_g);
[r_first_grid, ~, ~, ~, forward_map_r, ~] = perfectMapping(r_flat_xy(:,1), r_flat_xy(:,2), ref_r_g);
if ~exist([map_dir filesep 'mapping_l.mat'], 'file') || overwrite == 1
    save([map_dir filesep 'mapping_l'], '-struct', 'forward_map_l');
end
if ~exist([map_dir filesep 'mapping_r.mat'], 'file') || overwrite == 1
    save([map_dir filesep 'mapping_r'], '-struct', 'forward_map_r');
end

% Pad reference grids so both hemispheres match, recording per-hemi padding
nDims = max(ndims(l_first_grid), ndims(r_first_grid));
all_padding = zeros(2, nDims);

for s = 1:nDims
    cur_l = size(l_first_grid);
    cur_r = size(r_first_grid);

    if cur_l(s) == cur_r(s)
        continue;
    elseif cur_l(s) > cur_r(s)
        pad_size = cur_r;
        pad_size(s) = cur_l(s) - cur_r(s);
        padding = NaN(pad_size);
        r_first_grid = cat(s, r_first_grid, padding);
        all_padding(2, s) = cur_l(s) - cur_r(s);
    else
        pad_size = cur_l;
        pad_size(s) = cur_r(s) - cur_l(s);
        padding = NaN(pad_size);
        l_first_grid = cat(s, l_first_grid, padding);
        all_padding(1, s) = cur_r(s) - cur_l(s);
    end
end
if ~exist([map_dir filesep 'all_padding.mat'], 'file') || overwrite == 1
    save([map_dir filesep 'all_padding.mat'], "all_padding");
end

l_mask = ~isnan(l_first_grid);
r_mask = ~isnan(r_first_grid);
explicit = cat(2, l_mask, r_mask);

% Load a reference NIfTI to reuse its metadata template
info_old = niftiinfo([example_dir filesep 'image_image_sub-30' filesep 'condition_condition_1.nii']);

%% Process each subject
for sj = sjs

    sj_str = ['sub-' sprintf('%03d', sj)];

    disp(['Processing subject ', sj_str]);

    temp_dir = [src_dir filesep sj_str];

    data_dir = [temp_dir filesep src_fold];
    if ~exist(data_dir, 'dir')
        mkdir(data_dir);
    end

    for cond = 1:numel(conditions)

        l_g = zeros(l_vertices_one_side, bins);
        r_g = zeros(r_vertices_one_side, bins);
        for b = 1:bins
            l_g(:, b) = gifti([temp_dir filesep sj_str '_condition' num2str(cond) '_left_bin-'  sprintf('%03d', b-1) '_vs_bsl_beta_data.gii']).cdata(l_actually_flat);
            r_g(:, b) = gifti([temp_dir filesep sj_str '_condition' num2str(cond) '_right_bin-' sprintf('%03d', b-1) '_vs_bsl_beta_data.gii']).cdata(r_actually_flat);
        end

        [l_grid_data, ~, ~, ~, ~, ~] = perfectMapping(l_flat_xy(:,1), l_flat_xy(:,2), l_g);
        [r_grid_data, ~, ~, ~, ~, ~] = perfectMapping(r_flat_xy(:,1), r_flat_xy(:,2), r_g);

        for s = 1:nDims
            cur_l = size(l_grid_data);
            cur_r = size(r_grid_data);

            if cur_l(s) == cur_r(s)
                continue;
            elseif cur_l(s) > cur_r(s)
                pad_size = cur_r;
                pad_size(s) = cur_l(s) - cur_r(s);
                padding = NaN(pad_size);
                r_grid_data = cat(s, r_grid_data, padding);
            else
                pad_size = cur_l;
                pad_size(s) = cur_r(s) - cur_l(s);
                padding = NaN(pad_size);
                l_grid_data = cat(s, l_grid_data, padding);
            end
        end

        new_data = cast(cat(2, l_grid_data, r_grid_data), 'single');
        new_dim = size(new_data);

        info = info_old;
        info.Filename       = [data_dir filesep 'flat_' sj_str '_' conditions{cond} '_both-hemi.nii'];
        info.Filemoddate    = char(datetime);
        info.ImageSize      = new_dim;
        info.PixelDimensions = [1, 1, 180];
        info.TimeUnits      = 'Millisecond';
        info.Transform.T    = [1 0 0 0; 0 1 0 0; 0 0 180 0; -120 -160 0 1];
        info.Qfactor        = -1;
        info.raw.qoffset_x  = -120;
        info.raw.qoffset_y  = -160;
        info.raw.qoffset_z  = 0;
        info.raw.srow_x     = [1 0 0 -120];
        info.raw.srow_y     = [0 1 0 -160];
        info.raw.srow_z     = [0 0 180 0];
        info.raw.dim        = [1, new_dim, 1, 1, 180];
        info.raw.pixdim     = [0, 1, 1, 180, 0, 0, 0, 0];

        if ~exist(info.Filename, 'file') || overwrite == 1
            niftiwrite(new_data, info.Filename, info);
            disp(['saved: flat_' sj_str '_' conditions{cond} '_both-hemi.nii'])
        else
            disp(['skipped (exists): flat_' sj_str '_' conditions{cond} '_both-hemi.nii'])
        end

    end
end

exp_info = info;
exp_info.Filename = [map_dir 'explicit_mask.nii'];
if ~exist(exp_info.Filename, 'file') || overwrite == 1
    niftiwrite(cast(explicit, 'single'), exp_info.Filename, exp_info);
    disp('saved explicit mask')
end

disp('done.');
end