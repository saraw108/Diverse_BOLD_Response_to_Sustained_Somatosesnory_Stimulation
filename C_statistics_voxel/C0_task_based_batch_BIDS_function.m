function C0_task_based_batch_BIDS_function(only_subject)

%#####################################################
%#################### INPUT ##########################
%#####################################################

clear runs

%%
SPM_path = '/path/to/spm25';
addpath(SPM_path)
addpath(genpath('/path/to/hMRI-toolbox'))
addpath(genpath('/path/to/decoding_toolbox'))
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
excludeSJ = [1:33]
disp(only_subject)
excludeSJ(only_subject) = [];

%% things

% load logs
for s = 1:numel(SJs)
    if ismember(s, excludeSJ)
        continue;
    else
        cd(logDir)
        oruns = dir(['LogFile_subject-' num2str(s) '_*.tsv']);
        identifier = 0;
        for r = 1:expected_runs
            this_log = tdfread([logDir filesep oruns(r).name]);
            block(s,r) = str2num(oruns(r).name(regexp(oruns(r).name, 'block-') + 6));
        end
    end
end

%% analysis setup

just_contrasts = 0;
bsl    = 3;
bsl_c  = 0;   % contrast against this baseline or implicit? --> later contrast on 2nd level
SEBs_FIR = 1;
scaling = 'None';   % 'None' or 'Scaling' 
if SEBs_FIR == 1
    prefix_FIR = 's4wSEBdr';
    tr_fir = 0.06;
    bin_FIR = 0.18;   % in sec; equals x data points
else
    prefix_FIR = 's8wr';
    tr_fir = tr;
    bin_FIR = tr;
end
total_FIR = 16.02 + str2num('4') * 2 * 0.54 + bin_FIR * bsl;   % in secs; needs to represent every TR ideally, based on shorter condition
condnamesFIR = {'4', '8'};
outputfolder_1st_FIR = ['FIR_REO_bsl-' num2str(bsl) '_block-both_' num2str(round(total_FIR/bin_FIR)) '_bins_ofSize-' num2str(round(bin_FIR*1000)) 'ms'];

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% function call:
C1_1st_level_FIR_2cond(src_dir, SJs, excludeSJ, outputfolder_1st_FIR, prefix_FIR, total_FIR, bin_FIR, condnamesFIR, tr_fir, runs, logDir, block, SEBs_FIR, just_contrasts, scaling, bsl_c * bsl);
