function C0_task_based_batch_BIDS_2nd_permutations(p)

%#####################################################
%#################### INPUT ##########################
%#####################################################

clear runs

%%
SPM_path = '/path/to/spm25';
addpath(SPM_path)
addpath(genpath('/path/to/hMRI-toolbox'))
addpath('/path/to/C_statistical_analysis-main')

% data source directory
src_dir = '/path/to/Data';

% subject identifiers
cd(src_dir)
clear SJs
pb = dir('sub*');
for i = 1:length(pb)
    SJs(1, i) = {pb(i).name};
end

display('Subjects found:')
SJs
display('Subjects to exclude:')
excludeSJ = []

% ---------------------------------------------------------------------
% 2nd level factorial over different conditions (permutations)
% ---------------------------------------------------------------------
bin_size_c = 0.18;
bsl_c      = 3;
both_bsl   = 3;
perm_bsl   = 0;
con_images_c = 1:round((16.02 + 4*2*0.54)/bin_size_c) + both_bsl;
perm_dir = 'permutations+bsl+allinone';
outputfolder_2nd_c = [perm_dir filesep '2nd_level_bsl-' num2str(bsl_c) '_contr_both_compare4-8_' num2str(round((16.02 + 4*2*0.54)/bin_size_c) + bsl_c) '_bins_factorial_PERMIUTATION-' num2str(p)];
dir_1st_c          = {['FIR_REO_bsl-' num2str(bsl_c) '_contr_block-both_' num2str(round((16.02 + 4*2*0.54)/bin_size_c) + bsl_c) '_bins_ofSize-' num2str(bin_size_c*1000) 'ms']};

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

SJin = SJs;
SJin(excludeSJ) = [];

% call function
C6_glm_2ndLevel_Factorial_permutations_both(src_dir, SJin, outputfolder_2nd_c, dir_1st_c, con_images_c, p, both_bsl, perm_bsl);

end