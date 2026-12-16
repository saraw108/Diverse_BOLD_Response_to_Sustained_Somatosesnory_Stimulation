function C3_glm_2ndLevel_Factorial_both(src_dir, SJin, outputfolder, dir_1st, con_images)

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

% Combine into a 45 x 2 matrix
[C, L] = ndgrid(con_images, [1:2]);
levels = [L(:), C(:)];

read_cons = [con_images con_images+length(con_images)];

counter = 0;

for dir = 1:numel(dir_1st)
    for con = read_cons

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

