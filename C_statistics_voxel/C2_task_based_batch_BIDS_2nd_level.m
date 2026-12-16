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
logDir  = '/path/to/Logs';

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
% 2nd level factorial over different conditions
% ---------------------------------------------------------------------
bin_size_c = 0.18;
bsl_c      = 3;
both       = 1;
both_bsl   = 3;
con_images_c = 1:round((16.02 + 4*2*0.54)/bin_size_c) + both_bsl;
outputfolder_2nd_c = ['2nd_level_wbsl-' num2str(bsl_c) '_bothinone_compare4-8_' num2str(round((16.02 + 4*2*0.54)/bin_size_c)+bsl_c) '_bins_factorial'];
dir_1st_c          = {['FIR_REO_bsl-' num2str(bsl_c) '_block-both_' num2str(round((16.02 + 4*2*0.54)/bin_size_c)+bsl_c) '_bins_ofSize-' num2str(bin_size_c*1000) 'ms']};

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% call function
C3_glm_2ndLevel_Factorial_both(src_dir, SJin, outputfolder_2nd_c, dir_1st_c, con_images_c);

