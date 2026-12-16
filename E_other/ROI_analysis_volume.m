% ROI analysis for SEBs

working_dir = '/path/to/ROI_analysis';
addpath('/path/to/spm25');

result_dir = '/path/to/2nd_level_wbsl-3_bothinone_compare4-8_116_bins_factorial';

atlas_path = '/path/to/HCPex_v1.1';
regions = load([atlas_path filesep 'HCPex_2mm_List.mat']).ROI;
atlas_name = 'rmyMNI_HCPex_2mm.nii';

reslice = 0;
template = [result_dir filesep 'spmT_0001.nii'];
info = niftiinfo(template);

this_block = '8';
this_sign = 1;
num_bins = 113;
bsl = 3;

df2 = 31*(num_bins+bsl)*2;

write_mask = 1;
if strcmp(this_block, '4+8') || strcmp(this_block, '8+4')
    if this_sign == 1
        mask_dir1 = ['/path/to/permutations+bsl_masks/block-4_3D_masks_positive'];
        mask_dir2 = ['/path/to/permutations+bsl_masks/block-8_3D_masks_positive'];
    else
        mask_dir1 = ['/path/to/permutations+bsl_masks/block-4_3D_masks_negative'];
        mask_dir2 = ['/path/to/permutations+bsl_masks/block-8_3D_masks_negative'];
    end
elseif this_sign == 1
    mask_dir = ['/path/to/permutations+bsl_masks/block-' this_block '_3D_masks_positive'];
elseif this_sign == -1
    mask_dir = ['/path/to/permutations+bsl_masks/block-' this_block '_3D_masks_negative'];
else
    mask_dir = ['/path/to/permutations+bsl_masks/block-' this_block '_3D_masks'];
end


%% reslice
if reslice == 1

    images = {template, [atlas_path filesep atlas_name]};

    matlabbatch{1}.spm.spatial.realign.write.data = images';

    matlabbatch{1}.spm.spatial.realign.write.roptions.which  = [1 0];
    matlabbatch{1}.spm.spatial.realign.write.roptions.interp = 0;
    matlabbatch{1}.spm.spatial.realign.write.roptions.wrap   = [0 0 0];
    matlabbatch{1}.spm.spatial.realign.write.roptions.mask   = 1;
    matlabbatch{1}.spm.spatial.realign.write.roptions.prefix = 'rmyMNI_';

    spm('defaults', 'FMRI');
    spm_jobman('run', matlabbatch);
    clear matlabbatch

    % update prefix
    atlas_name = ['rmyMNI_' atlas_name];
end

%% prepare
% create single 3D mask by OR operation on all the separate 3D masks
file_4D = zeros([info.ImageSize(1:3) num_bins]);

if this_sign == -1 && strcmp(this_block, '4')
    con_nums = 1:num_bins;

elseif this_sign == 1 && strcmp(this_block, '4')
    con_nums = (num_bins+1):num_bins*2;

elseif this_sign == -1 && strcmp(this_block, '8')
    con_nums = (num_bins*2+1):num_bins*3;

elseif this_sign == 1 && strcmp(this_block, '8')
    con_nums = (num_bins*3+1):num_bins*4;

elseif strcmp(this_block, '8-4')
    con_nums = (num_bins*4+1):(num_bins*5+bsl);

elseif strcmp(this_block, '4-8')
    con_nums = (num_bins*5+bsl+1):(num_bins*6+bsl*2);

elseif strcmp(this_block, '4+8') || strcmp(this_block, '8+4')
    if this_sign == -1
        con_nums = (num_bins*6+bsl*2+1):(num_bins*7+bsl*2);
    elseif this_sign == 1
        con_nums = (num_bins*7+bsl*2+1):(num_bins*8+bsl*2);
    end
end

if write_mask == 1
    images = {};
    expression = '(';
end

counter = 0;
counter1 = 0;

for b = con_nums

    if write_mask == 1 && strcmp(this_block, '4+8') || strcmp(this_block, '8+4')

        images = {images{:}, [mask_dir1 filesep 'mask_3D_3clusters_bin-' num2str(counter) '.nii']};
        images = {images{:}, [mask_dir2 filesep 'mask_3D_3clusters_bin-' num2str(counter) '.nii']};

        counter = counter + 1;

        counter1 = counter1 + 1;
        expression = [expression 'i' num2str(counter1) ' '];

        if counter<length(con_nums)
            expression = [expression '+ '];
        end

        counter1 = counter1 + 1;
        expression = [expression 'i' num2str(counter1) ' '];

        if counter<length(con_nums)
            expression = [expression '+ '];
        end

    elseif write_mask == 1

        counter = counter + 1;

        images = {images{:}, [mask_dir filesep 'mask_3D_3clusters_bin-' num2str(counter) '.nii']};
        expression = [expression 'i' num2str(counter) ' '];
        if counter<length(con_nums)
            expression = [expression '+ '];
        end
    end

    if b < 10
        f_str = [result_dir filesep 'spmT_000' num2str(b) '.nii'];
    elseif b < 100
        f_str = [result_dir filesep 'spmT_00' num2str(b) '.nii'];
    else
        f_str = [result_dir filesep 'spmT_0' num2str(b) '.nii'];
    end
    file_4D(:,:,:,counter) = niftiread(f_str);

    if write_mask == 1 && strcmp(this_block, '4+8') || strcmp(this_block, '8+4')

        m_str1 = [mask_dir1 filesep 'mask_3D_3clusters_bin-' num2str(counter) '.nii'];
        mask_4D1(:,:,:,counter) = niftiread(m_str1);

        m_str2 = [mask_dir2 filesep 'mask_3D_3clusters_bin-' num2str(counter) '.nii'];
        mask_4D2(:,:,:,counter) = niftiread(m_str2);

    else

        m_str = [mask_dir filesep 'mask_3D_3clusters_bin-' num2str(counter) '.nii'];
        mask_4D(:,:,:,counter) = niftiread(m_str);

    end

end

info = niftiinfo(f_str);

if write_mask == 1

    expression = [expression ')>0'];

    matlabbatch{1}.spm.util.imcalc.input            = images';
    matlabbatch{1}.spm.util.imcalc.output           = ['combined_3Dmask_' num2str(this_sign) '_' this_block];
    matlabbatch{1}.spm.util.imcalc.outdir           = {working_dir};
    matlabbatch{1}.spm.util.imcalc.expression       = expression;
    matlabbatch{1}.spm.util.imcalc.var              = struct('name', {}, 'value', {});
    matlabbatch{1}.spm.util.imcalc.options.dmtx     = 0;
    matlabbatch{1}.spm.util.imcalc.options.mask     = 0;
    matlabbatch{1}.spm.util.imcalc.options.interp   = 0;
    matlabbatch{1}.spm.util.imcalc.options.dtype    = 4;

    spm('defaults', 'FMRI');
    spm_jobman('run', matlabbatch);
    clear matlabbatch
end

mask_3d = niftiread([working_dir filesep 'combined_3Dmask_' num2str(this_sign) '_' this_block '.nii']);
atlas = niftiread([atlas_path filesep atlas_name]);

included_regions = {};
max_vox = [];
percent_covered = [];
X_Y_Z = [];
A_B_C = [];
peak_time = [];
first_time = [];
last_time = [];
peak_t = [];
peak_p = [];
counter = 0;

%% loop
for r = [30 27:28 50:52 210 207:208 230:232]   % somato ROIs

    otherwise_empty = zeros([info.ImageSize(1:3) length(con_nums)]);
    overlap = zeros([info.ImageSize(1:3)]);
    overlap(atlas == r) = 1;
    overlap = overlap.*cast(mask_3d>0, 'double');
    overlap4D = repmat(overlap, [1,1,1,length(con_nums)]);
    overlap4D = overlap4D.*cast(mask_4D>0, 'double');

    num_vox_per_bin = squeeze(sum(overlap4D>0, [1,2,3]));
    [this_max_vox, vis_max] = max(num_vox_per_bin);
    this_percent_covered = (this_max_vox*100)/sum(atlas==r, 'all');

    for_visuals = cast(reshape(overlap4D(:, :, :, vis_max)>0, [info.ImageSize(1:3)]), 'single');

    if this_max_vox < 1
        continue;
    else

        max_vox = [max_vox; this_max_vox];
        percent_covered = [percent_covered; this_percent_covered];

        otherwise_empty(overlap4D>0) = file_4D(overlap4D>0);

        [peakVal, peakVox] = max(otherwise_empty, [], 'all');
        [X, Y, Z, T] = ind2sub(size(file_4D), peakVox);
        A_B_C = [A_B_C; X, Y, Z];

        [~,~,~,T1] = ind2sub(size(file_4D), find(otherwise_empty, 1, 'first'));
        [~,~,~,T2] = ind2sub(size(file_4D), find(otherwise_empty, 1, 'last'));

        included_regions = {included_regions{:}, regions(r).Nom_L};
        coordsMNI = ([X-1, Y-1, Z-1, 1] * info.Transform.T);
        X_Y_Z = [X_Y_Z; coordsMNI(1:3)];   % spm starts indexing at 0, apparently
        first_time = [first_time; (T1-1)*0.18];
        peak_time = [peak_time; (T-1)*0.18];
        last_time = [last_time; (T2-1)*0.18];
        peak_t = [peak_t; peakVal];
        peak_p = [peak_p; 1-tcdf(peakVal, df2)];

    end
end

region_names = included_regions';
result_table = table(region_names, max_vox, percent_covered, X_Y_Z, first_time, peak_time, last_time, peak_t, peak_p, A_B_C)

writetable(result_table, [working_dir filesep 'somato_ROI_results_' num2str(this_sign) '_' this_block]);