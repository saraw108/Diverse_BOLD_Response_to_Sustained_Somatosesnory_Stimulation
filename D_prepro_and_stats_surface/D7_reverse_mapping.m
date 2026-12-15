% backproject results to surface


%% paths / vars
result_dir = '/path/to/2nd_level_SURFACE_grid_ttest_4';
sub_fold   = 'negative_clustFWE';
result_file = 'negative_significant_at_clustFWE.nii';

template_path = '/path/to/fsaverage_midres_templates';
example_dir = '/path/to/meeg_example';

bins = 113;

%% load / prep
result = niftiread([result_dir filesep result_file]);

result_size = size(result);

result_l = result(:, 1:result_size(2)/2, :);
result_r = result(:, (result_size(2)/2)+1:end, :);

result_l(isnan(result_l)) = 0;
result_r(isnan(result_r)) = 0;

figure()
imagesc(result_r(:,:,70))

load('/path/to/surface_based/all_padding.mat');

load('/path/to/surface_based/mappings/FSavg6/mapping_l.mat');
load('/path/to/surface_based/mappings/FSavg6/mapping_r.mat');
reverse_map_l = @(grid_in) reverseTransformPerfect(grid_in, forward_map_l);
reverse_map_r = @(grid_in) reverseTransformPerfect(grid_in, forward_map_r);

load('/path/to/surface_based/mappings/FSavg6/actually_flat_lh.mat');
load('/path/to/surface_based/mappings/FSavg6/actually_flat_rh.mat');

tmplt_l = gifti([template_path filesep 'pial_left.gii']).vertices;
tmplt_r = gifti([template_path filesep 'pial_right.gii']).vertices;
faces   = gifti([template_path filesep 'pial_right.gii']).faces;
info_l  = niftiinfo([example_dir filesep 'sub-001_8_lh.nii']);
info_r  = niftiinfo([example_dir filesep 'sub-001_8_rh.nii']);

%% remove padding
size_l = size(result_l);
size_r = size(result_r);
for side = 1:size(all_padding,1)
    idx = cell(1, 3);
    if side == 1
        dims = size_l;
    else
        dims = size_r;
    end
    for s = 1:size(all_padding,2)
        if all_padding(side,s) > 0
            idx{s} = 1:(dims(s) - all_padding(side,s));
        else
            idx{s} = ':';
        end
    end
    if side == 1
        result_l_no_pad = result_l(idx{:});
    else
        result_r_no_pad = result_r(idx{:});
    end
end

%% backproject to vertices
backpro_l = reverse_map_l(result_l_no_pad);
backpro_r = reverse_map_r(result_r_no_pad);

%% put vertices back where they came from
final_l = zeros([size(tmplt_l,1), 1, 1, bins]);
final_r = zeros([size(tmplt_l,1), 1, 1, bins]);

final_l(l_actually_flat,:,:,:) = backpro_l;
final_r(r_actually_flat,:,:,:) = backpro_r;

%% save
if ~exist([result_dir filesep sub_fold])
    mkdir([result_dir filesep sub_fold]);
end

info_l.Filename = [result_dir filesep sub_fold filesep 'surface_l.nii'];
info_r.Filename = [result_dir filesep sub_fold filesep 'surface_r.nii'];

info_l.ImageSize(1)   = size(tmplt_l,1);
info_r.ImageSize(1)   = size(tmplt_r,1);
info_l.raw.dim(2)     = size(tmplt_l,1);
info_r.raw.dim(2)     = size(tmplt_r,1);

niftiwrite(cast(final_l, 'single'), [result_dir filesep sub_fold filesep 'surface_l.nii'], info_l);
niftiwrite(cast(final_r, 'single'), [result_dir filesep sub_fold filesep 'surface_r.nii'], info_r);

for t = 1:size(backpro_l,2)
    niftiwrite(squeeze(final_l(:,1,1,t)), [result_dir filesep sub_fold filesep 'surface_l_bin-' num2str(t) '.nii']);
    niftiwrite(squeeze(final_r(:,1,1,t)), [result_dir filesep sub_fold filesep 'surface_r_bin-' num2str(t) '.nii']);
end

%% reverse transform function:
function grid_out = reverseTransformPerfect(grid_in, forward_map)
if ndims(grid_in) == 2
    [n_rows, n_cols] = size(grid_in);
    n_time = 1;
    grid_in = reshape(grid_in, [n_rows, n_cols, 1]);
else
    [n_rows, n_cols, n_time] = size(grid_in);
end

N = forward_map.n_vertices;
grid_out = zeros(N, n_time);

for i = 1:N
    row = forward_map.vertex_to_cell(i, 1);
    col = forward_map.vertex_to_cell(i, 2);

    if n_time == 1
        grid_out(i) = grid_in(row, col);
    else
        grid_out(i, :) = squeeze(grid_in(row, col, :))';
    end
end
end