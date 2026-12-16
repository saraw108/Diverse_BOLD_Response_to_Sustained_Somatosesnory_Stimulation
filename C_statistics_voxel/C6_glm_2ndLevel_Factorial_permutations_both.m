function C6_glm_2ndLevel_Factorial_permutations_both(src_dir, SJin, outputfolder, dir_1st, con_images, p, bsl, perm_bsl)

% This function performs a second level statistical analysis by performing
% a Flexible Factorial Design over the specified con_images

% target directory that will contain the created job.mat file


tgt_dir      = [src_dir filesep outputfolder];

% Create tgt_dir
if ~exist(tgt_dir, 'dir')
    mkdir(tgt_dir)
end

matlabbatch{1}.spm.stats.factorial_design.des.fd.fact(1).name = 'L';
matlabbatch{1}.spm.stats.factorial_design.des.fd.fact(1).levels = 2;
matlabbatch{1}.spm.stats.factorial_design.des.fd.fact(1).dept = 0;
matlabbatch{1}.spm.stats.factorial_design.des.fd.fact(1).variance = 0;
matlabbatch{1}.spm.stats.factorial_design.des.fd.fact(1).gmsca = 0;
matlabbatch{1}.spm.stats.factorial_design.des.fd.fact(1).ancova = 0;

matlabbatch{1}.spm.stats.factorial_design.des.fd.fact(2).name = 'B';
matlabbatch{1}.spm.stats.factorial_design.des.fd.fact(2).levels = length(con_images);
matlabbatch{1}.spm.stats.factorial_design.des.fd.fact(2).dept = 0;
matlabbatch{1}.spm.stats.factorial_design.des.fd.fact(2).variance = 0;
matlabbatch{1}.spm.stats.factorial_design.des.fd.fact(2).gmsca = 0;
matlabbatch{1}.spm.stats.factorial_design.des.fd.fact(2).ancova = 0;

% prepare permutation
rng(100*numel(SJin)+p); % a little set-off to not get only the first permutations, which would be default 
% (call me supersticious, I like it better that way, feels more random)

if perm_bsl == 0
	baseline1 = [1:bsl];
	baseline2 = [(length(con_images)+1):(length(con_images)+bsl)];
	to_be_permuted1 = [(bsl+1):length(con_images)];
	to_be_permuted2 = [(length(con_images)+bsl+1):(length(con_images)*2)];
else
	baseline1 = [];
	baseline2 = [];
	to_be_permuted1 = con_images;
	to_be_permuted2 = con_images+length(con_images);
end

[C, L] = ndgrid(con_images, [1:2]);
levels = [L(:), C(:)];
% levels = [con_images];

counter = 0;

for dir = 1:numel(dir_1st)

    permuted1 = to_be_permuted1(randperm(length(to_be_permuted1)));
    permuted2 = to_be_permuted2(randperm(length(to_be_permuted2)));

    for con = [baseline1 permuted1 baseline2 permuted2]

		counter = counter + 1;

        if con < 10
            filt            = [['con_000' num2str(con)] '*\.nii$'];
        elseif con < 100
			filt            = [['con_00' num2str(con)] '*\.nii$'];
		else
            filt            = [['con_0'  num2str(con)] '*\.nii$'];
        end

        fNames = [];

		for sj = 1:numel(SJin)
			temp_dir      = fullfile(src_dir, SJin{sj}, dir_1st{dir});
            cd(temp_dir)
            f             = spm_select('List', temp_dir, filt);
            fs            = cellstr([repmat([temp_dir filesep], 1, 1) f repmat(',1', 1, 1)]);
            fNames          = [fNames; fs];
        end

    	matlabbatch{1}.spm.stats.factorial_design.des.fd.icell(counter).levels = levels(counter,:);
    	matlabbatch{1}.spm.stats.factorial_design.des.fd.icell(counter).scans = fNames;

    end
end

matlabbatch{1}.spm.stats.factorial_design.dir = {tgt_dir};
matlabbatch{1}.spm.stats.factorial_design.des.fd.contrasts = 0;
matlabbatch{1}.spm.stats.factorial_design.cov = struct('c', {}, 'cname', {}, 'iCFI', {}, 'iCC', {});
matlabbatch{1}.spm.stats.factorial_design.multi_cov = struct('files', {}, 'iCFI', {}, 'iCC', {});
matlabbatch{1}.spm.stats.factorial_design.masking.tm.tm_none = 1;
matlabbatch{1}.spm.stats.factorial_design.masking.im = 1;
matlabbatch{1}.spm.stats.factorial_design.masking.em = {''};
matlabbatch{1}.spm.stats.factorial_design.globalc.g_omit = 1;
matlabbatch{1}.spm.stats.factorial_design.globalm.gmsca.gmsca_no = 1;
matlabbatch{1}.spm.stats.factorial_design.globalm.glonorm = 1;

%  Model Estimation
matlabbatch{2}.spm.stats.fmri_est.spmmat = {fullfile(tgt_dir, 'SPM.mat')};
matlabbatch{2}.spm.stats.fmri_est.write_residuals = 0;
matlabbatch{2}.spm.stats.fmri_est.method.Classical = 1;

spm('defaults', 'FMRI');
spm_jobman('run', matlabbatch);

% clear job variable
clear matlabbatch

