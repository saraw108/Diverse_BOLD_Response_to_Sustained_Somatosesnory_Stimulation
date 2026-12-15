%% input

SPM_path = '/path/to/spm12';
addpath(SPM_path)

src_dir     = '/path/to/nilearn_fsavg6_sm6_fir_bsl_contr';
interm_dirs = {'from_FS_and_nilearn'};   % intermediate folder(s) between sub-0xx and nifti; use {} if none
out_name    = '2nd_level_SURFACE_grid_ttest_cond-x'; % cond 4 or 8
out_root    = '/path/to/Data';

cond        = '8';                       % cond
sub_pattern = 'sub-*';
nii_fmt     = 'flat_%s_%s_both-hemi.nii';
mask_file   = '';

exclude_subs = {};


%% get folders
out_dir = fullfile(out_root, out_name);
if ~exist(out_dir, 'dir')
    mkdir(out_dir);
end

sub_dirs = dir(fullfile(src_dir, sub_pattern));
sub_dirs = sub_dirs([sub_dirs.isdir]);
sub_ids  = {sub_dirs.name};
sub_ids  = sub_ids(~ismember(sub_ids, exclude_subs));
sub_ids  = sort(sub_ids);

fprintf('Found %d subjects in %s\n', numel(sub_ids), src_dir);
if isempty(sub_ids)
    error('No subject folders matched "%s" under "%s".', sub_pattern, src_dir);
end


%% get data
scans = cell(numel(sub_ids), 1);
for k = 1:numel(sub_ids)
    sub_id  = sub_ids{k};
    nii_name = sprintf(nii_fmt, sub_id, cond);
    scans{k} = fullfile(src_dir, sub_id, interm_dirs{:}, nii_name);
    if ~exist(scans{k}, 'file')
        warning('Missing file for %s:\n   %s', sub_id, scans{k});
    end
end


%% batching
matlabbatch = {};

matlabbatch{1}.spm.stats.factorial_design.dir                = {out_dir};
matlabbatch{1}.spm.stats.factorial_design.des.t1.scans       = scans;
matlabbatch{1}.spm.stats.factorial_design.cov                = struct('c', {}, 'cname', {}, 'iCFI', {}, 'iCC', {});
matlabbatch{1}.spm.stats.factorial_design.multi_cov          = struct('files', {}, 'iCFI', {}, 'iCC', {});
matlabbatch{1}.spm.stats.factorial_design.masking.tm.tm_none = 1;
matlabbatch{1}.spm.stats.factorial_design.masking.im         = 1;
matlabbatch{1}.spm.stats.factorial_design.masking.em         = {mask_file};
matlabbatch{1}.spm.stats.factorial_design.globalc.g_omit     = 1;
matlabbatch{1}.spm.stats.factorial_design.globalm.gmsca.gmsca_no = 1;
matlabbatch{1}.spm.stats.factorial_design.globalm.glonorm    = 1;

matlabbatch{2}.spm.stats.fmri_est.spmmat           = {fullfile(out_dir, 'SPM.mat')};
matlabbatch{2}.spm.stats.fmri_est.write_residuals  = 0;
matlabbatch{2}.spm.stats.fmri_est.method.Classical = 1;


%% execute
spm('defaults', 'EEG');
spm_jobman('run', matlabbatch);