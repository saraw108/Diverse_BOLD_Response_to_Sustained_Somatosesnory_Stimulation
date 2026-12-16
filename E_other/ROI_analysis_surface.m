% ROI-based extraction of stats

addpath('/path/to/spm25');
addpath('/path/to/analysis/lifehacks');

table_dir = '/path/to/surface_tables';

block = '8';
this_sign = 'positive_clustFWE';

save_name = ['somato_ROIs_block-' block '_' this_sign '_'];

bins = 113;
bin_size = 0.18;
df = 31;   % for inverse t stats, just read from spm

template_path = '/path/to/fsaverage_midres_templates';
result_dir = ['/path/to/2nd_level_SURFACE_grid_ttest_' block '_FS-nilearn/' this_sign];

%% load template and atlas

tmplt_l = gifti([template_path filesep 'pial_left.gii']);    % has .vertices and .faces
nVerts_l = size(tmplt_l.vertices, 1);
tmplt_r = gifti([template_path filesep 'pial_right.gii']);
nVerts_r = size(tmplt_r.vertices, 1);

atlas_path = '/path/to/fsaverage/label';
atlas_file_l = 'lh.mne.HCPMMP1.fsaverage6.label.gii';
atlas_file_r = 'rh.mne.HCPMMP1.fsaverage6.label.gii';

atlas_l = gifti([atlas_path filesep atlas_file_l]);
atlas_r = gifti([atlas_path filesep atlas_file_r]);

%% load & prepare data

data_l = reshape(niftiread([result_dir filesep 'surface_l.nii']), [nVerts_l bins]);
data_r = reshape(niftiread([result_dir filesep 'surface_r.nii']), [nVerts_r bins]);

mask1D_l = zeros(size(data_l,1),1);
mask1D_r = zeros(size(data_r,1),1);
mask1D_l(sum(abs(data_l), 2) > 0) = 1;
mask1D_r(sum(abs(data_r), 2) > 0) = 1;

mask2D_l = zeros(size(data_l));
mask2D_l(abs(data_l)>0) = 1;
mask2D_r = zeros(size(data_r));
mask2D_r(abs(data_r)>0) = 1;

%% get stats

included_regions = {};
max_vox = [];
percent_covered = [];
X_Y_Z = [];
v_index = [];
peak_time = [];
first_time = [];
last_time = [];
peak_t = [];
peak_p = [];
counter = 0;

%% loop left
for r = [ 9 51 52 101 102 100]   % somato ROIs left

    otherwise_empty = zeros(size(data_l));

    overlap = zeros(nVerts_l, 1);
    overlap(atlas_l.cdata == r) = 1;

    overlap = overlap.*cast(mask1D_l>0, 'double');
    overlap2D = repmat(overlap, [1,bins]);
    overlap2D = overlap2D.*cast(mask2D_l>0, 'double');

    otherwise_empty(overlap2D>0) = data_l(overlap2D>0);

    num_vox_per_bin = squeeze(sum(overlap2D, 1));
    [this_max_vox, vis_max] = max(num_vox_per_bin);
    this_percent_covered = (this_max_vox*100)/sum(atlas_l.cdata==r, 'all');

    if this_max_vox < 1
        continue;
    else

        max_vox = [max_vox; this_max_vox];
        percent_covered = [percent_covered; this_percent_covered];

        [peakVal, peakVox] = max(otherwise_empty, [], 'all');
        [X, T] = ind2sub(size(data_l), peakVox);
        v_index = [v_index; X];

        [~,T1] = ind2sub(size(data_l), find(otherwise_empty, 1, 'first'));
        [~,T2] = ind2sub(size(data_l), find(otherwise_empty, 1, 'last'));

        included_regions = {included_regions{:}, atlas_l.labels.name{r+1}};
        coordsMNI = tmplt_l.vertices(X,:);
        X_Y_Z = [X_Y_Z; round(coordsMNI)];
        first_time = [first_time; (T1-1)*0.18];
        peak_time = [peak_time; (T-1)*0.18];
        last_time = [last_time; (T2-1)*0.18];
        peak_t = [peak_t; peakVal];
        peak_p = [peak_p; round(1-tcdf(peakVal,df),5)];

    end
end

region_names = included_regions';
result_table_l = table(region_names, max_vox, percent_covered, X_Y_Z, first_time, peak_time, last_time, peak_t, peak_p, v_index)

writetable(result_table_l, [table_dir filesep save_name 'lh.txt']);

included_regions = {};
max_vox = [];
percent_covered = [];
X_Y_Z = [];
v_index = [];
peak_time = [];
first_time = [];
last_time = [];
peak_t = [];
peak_p = [];
counter = 0;

for r = [ 9 51 52 101 102 100]   % somato ROIs right

    otherwise_empty = zeros(size(data_r));

    overlap = zeros(nVerts_r, 1);
    overlap(atlas_r.cdata == r) = 1;

    overlap = overlap.*cast(mask1D_r>0, 'double');
    overlap2D = repmat(overlap, [1,bins]);
    overlap2D = overlap2D.*cast(mask2D_r>0, 'double');

    otherwise_empty(overlap2D>0) = data_r(overlap2D>0);

    num_vox_per_bin = squeeze(sum(overlap2D, 1));
    [this_max_vox, vis_max] = max(num_vox_per_bin);
    this_percent_covered = (this_max_vox*100)/sum(atlas_r.cdata==r, 'all');

    if this_max_vox < 1
        continue;
    else

        max_vox = [max_vox; this_max_vox];
        percent_covered = [percent_covered; this_percent_covered];

        otherwise_empty(overlap2D>0) = data_r(overlap2D>0);

        [peakVal, peakVox] = max(otherwise_empty, [], 'all');
        [X, T] = ind2sub(size(data_r), peakVox);
        v_index = [v_index; X];

        [~,T1] = ind2sub(size(data_r), find(otherwise_empty, 1, 'first'));
        [~,T2] = ind2sub(size(data_r), find(otherwise_empty, 1, 'last'));

        included_regions = {included_regions{:}, atlas_r.labels.name{r+1}};
        coordsMNI = tmplt_r.vertices(X,:);
        X_Y_Z = [X_Y_Z; round(coordsMNI)];
        first_time = [first_time; (T1-1)*0.18];
        peak_time = [peak_time; (T-1)*0.18];
        last_time = [last_time; (T2-1)*0.18];
        peak_t = [peak_t; peakVal];
        peak_p = [peak_p; round(1-tcdf(peakVal,df),5)];

    end
end

region_names = included_regions';
result_table_r = table(region_names, max_vox, percent_covered, X_Y_Z, first_time, peak_time, last_time, peak_t, peak_p, v_index)

writetable(result_table_r, [table_dir filesep save_name 'rh.txt']);