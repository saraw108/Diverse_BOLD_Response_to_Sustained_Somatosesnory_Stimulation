function B0_SEBs_Batch_function(only_subject)

%%
SPM_path = '/path/to/spm25';
addpath(SPM_path)
addpath(genpath('/path/to/hMRI-toolbox'))
addpath(genpath('/path/to/niftiiTools'))
addpath('/path/to/task-based_fMRI_preprocessing-main')
addpath('/path/to/createSEBs')
addpath(genpath('/path/to/DPABI_V5.1_201201'))

% data source directory
src_dir = '/path/to/Data';

% subject identifiers
cd(src_dir)
pb = dir('sub*');
for i = 1:length(pb)
    SJs(1, i) = {pb(i).name};
end

excludeRuns = [];

excludeSJ = [1:32];
excludeSJ(only_subject) = [];

disp(num2str(only_subject))

for sb = 1:numel(SJs)
    cd([src_dir filesep SJs{sb} filesep 'func']);
    rd = dir('sub*.nii');
    for r = 1:length(rd)
        if ismember(r, excludeRuns)
            continue;
        else
            runs(sb, r) = {rd(r).name};
        end
    end
end

% anatomy identifier
ana = 'anat';

% unzip
zip_files = dir(fullfile(src_dir, '**', ['sub-', '*.gz']));
if ~isempty(zip_files)
    for z = 1:size(zip_files, 1)
        gunzip([zip_files(z).folder filesep zip_files(z).name]);
        delete([zip_files(z).folder filesep zip_files(z).name]);
    end
end

nifti_files = dir(fullfile(src_dir, '**', ['sub-', '*bold.nii']));
anat_files  = dir(fullfile(src_dir, '**', ['sub-', '*T1w.nii']));

% anatomical masks
mni_wm_mask     = '/path/to/wm_mask_eroded.nii';
mni_csf_mask    = '/path/to/csf_mask_eroded.nii';
full_brain_mask = '/path/to/full_brain_mask.nii';

% analysis steps to perform
% 1 realignment | 2 detrending | 3 SEBs | 4 coregistration | 5 segmentation | 6 normalization | 7 smoothing
analysis_switch = [1 2 3 4 5 6 7];
start_prefix = '';

% metadata from JSON (first file is assumed representative)
json_files = dir(fullfile(src_dir, '**', ['task', '*json']));
if isequal(size(json_files), [0, 1])
    json_files = dir(fullfile(src_dir, '**', ['sub-', '*bold.json']));
end

json_file      = [json_files(1).folder, filesep, json_files(1).name];
TR_json        = get_metadata_val(json_file, 'RepetitionTime') / 1000;
slice_timing   = get_metadata_val(json_file, 'SliceTiming');
n_slices_json  = length(slice_timing);
[~, y]         = sort(slice_timing);

TR       = TR_json;
n_slices = n_slices_json;

%% step-specific parameters

% 1 realignment

% 2 detrending

% 3 reorder: Somatosensory evoked BOLD
runs_to_SEB      = [1 2 3 4 5 6 7 8];
log_folder       = '/path/to/Logs';
column_of_matrix = 4;
new_tr           = 0.06;
baseline         = 9; % how many data points to reorder in reverse

% 4 coregister
corrPrefix = '';

% 5 segmentation

% 6 normalization
vox_size = [3 3 3];

% 7 smooth
kernel_size = [4 4 4];

%% execution

currPrefix = start_prefix;

for n = analysis_switch

    switch n

        case 1 % realignment (all runs)
            for sj = 1:numel(SJs)
                if ismember(sj, excludeSJ)
                    continue;
                else
                    sj_dir = [src_dir filesep SJs{sj}];
                    if exist([src_dir filesep SJs{sj} filesep 'func' filesep runs{sj, 1}])
                        display(['Step 1, realignment: ' SJs{sj} ', ' runs{sj, 1}'])
                        funcPath = [src_dir filesep SJs{sj} filesep 'func'];
                        run_dir  = fullfile(funcPath);
                        counter  = 0;
                        for r = 1:size(runs, 2)
                            if ismember(r, excludeRuns)
                                continue;
                            else

                                counter = counter + 1;
                                run_files{counter} = spm_select('List', run_dir, ['^' currPrefix runs{sj, r}]);
                            end
                        end
                        B1_Realignment_all_runs(sj_dir, run_files);
                    else
                        display('###########################################################')
                        display(['############### ' SJs{sj} ', ' runs{sj, r} ' does not exist ###########'])
                    end
                end
            end
            currPrefix = ['r' currPrefix];


        case 2 % detrending
            for sj = 1:numel(SJs)
                if ismember(sj, excludeSJ)
                    continue;
                else
                    display(['Step 2, Detrending: ' SJs{sj}])
                    for r = 1:size(runs, 2)
                        if exist([src_dir filesep SJs{sj} filesep 'func' filesep runs{sj, r}])

                            funcPath = [src_dir filesep SJs{sj}];
                            run_dir  = fullfile(funcPath, 'func');
                            f = spm_select('List', run_dir, ['^' currPrefix runs{sj, r}]);
                            V = spm_vol([run_dir filesep f(1,:)]);
                            files = {};
                            for i = 1:(size(V, 1))
                                files{i} = [run_dir filesep strtrim(f(1,:)) ',' int2str(i)];
                            end
                            fileset{r} = char(files);
                        else
                            display('###########################################################')
                            display(['############### ' SJs{sj} ', ' runs{sj, r} ' does not exist ###########'])
                        end
                    end
                    if exist('fileset')
                        B2_detrending_lmgs(fileset);
                        clear fileset files
                    end
                    display([SJs{sj} ', is done'])
                end
            end

            currPrefix = ['d' currPrefix];


        case 3 % SEBs
            for sj = 1:numel(SJs)
                if ismember(sj, excludeSJ)
                    continue;
                else
                    for r = runs_to_SEB
                        example_run = runs{sj, r};

                        json_files = dir(fullfile(src_dir, '**', [example_run(1:(length(example_run) - 4)), '*json']));
                        if isequal(size(json_files), [0, 1])
                            json_files = dir(fullfile(src_dir, '**', example_run));
                        end
                        json_file     = [json_files(1).folder, filesep, json_files(1).name];
                        TR_json       = get_metadata_val(json_file, 'RepetitionTime') / 1000;
                        slice_timing  = get_metadata_val(json_file, 'SliceTiming');
                        n_slices_json = length(slice_timing);
                        [~, y]        = sort(slice_timing);

                        slice_order = y';
                        if exist([src_dir filesep SJs{sj} filesep 'func' filesep runs{sj, r}])
                            display(['Step 3, SEB ' SJs{sj} ', ' runs{sj, r}'])
                            run_dir = fullfile(src_dir, SJs{sj}, 'func');
                            cd(log_folder)
                            logs = dir(['DesignMat_subject-' num2str(sj) '_run-' num2str(r) '*']);
                            DesignMat   = load([log_folder filesep logs(end).name]);
                            DesignMat   = DesignMat.DesignMat;
                            multi_fact  = str2num(logs(end).name(regexp(logs(end).name, 'multi-') + 6));
                            stim_length = str2num(logs(end).name(regexp(logs(end).name, 'block-') + 6));

                            wait_vol = 8 * multi_fact + stim_length * 2;
                            B3_calculate_SEBS(run_dir, ['^' currPrefix runs{sj, r}], ['^' currPrefix runs{sj, r}], n_slices, DesignMat, multi_fact, slice_order, wait_vol, column_of_matrix, new_tr, baseline);
                        else
                            display('###########################################################')
                            display(['############### ' SJs{sj} ', ' runs{sj, r} ' does not exist ###########'])
                        end
                    end
                end
            end
            currPrefix = [num2str(unused) 'SEB' currPrefix];


        case 4 % coregistration
            for sj = 1:numel(SJs)
                if ismember(sj, excludeSJ)
                    continue;
                else
                    if exist([src_dir filesep SJs{sj} filesep 'func'])
                        display(['Step 4, coregistration: ' SJs{sj}])
                        funcPath   = [src_dir filesep SJs{sj}];
                        func_dir   = fullfile(funcPath, 'func');
                        struct_dir = fullfile(funcPath, ana);

                        B4_coregister_est(func_dir, struct_dir, sj, '^s.*\.nii', runs, corrPrefix);
                    else
                        display('###########################################################')
                        display(['############### ' SJs{sj} 's functional data do not exist ###########'])
                    end
                end
            end

        case 5 % segmentation
            for sj = 1:numel(SJs)
                if ismember(sj, excludeSJ)
                    continue;
                elseif exist([src_dir filesep SJs{sj} filesep ana]) == 7
                    display(['Step 5, segmentation: ' SJs{sj}])
                    struct_dir = fullfile(src_dir, SJs{sj}, ana);
                    B5_segmentation(struct_dir, SJs{sj}, SPM_path, '^s.*\.nii');
                else
                    display('###########################################################')
                    display(['############### ' SJs{sj} ', ' ana ' does not exist ###########'])
                end
            end

        case 6 % normalization
            for sj = 1:numel(SJs)
                if ismember(sj, excludeSJ)
                    continue;
                else
                    for r = 1:size(runs, 2)
                        if exist([src_dir filesep SJs{sj} filesep 'func'])
                            display(['Step 6, normalization: ' SJs{sj}])
                            funcPath   = [src_dir filesep SJs{sj}];
                            struct_dir = fullfile(funcPath, ana);
                            data_dir   = fullfile(funcPath, 'func');

                            B6_normalization_run(data_dir, struct_dir, sj, runs, vox_size, currPrefix, r);
                        else
                            display('###########################################################')
                            display(['############### ' SJs{sj} ', ' runs{sj, r} ' does not exist ###########'])
                        end
                    end
                end
            end
            currPrefix = ['w' currPrefix];


        case 7 % smoothing
            for sj = 1:numel(SJs)
                if ismember(sj, excludeSJ)
                    continue;
                else
                    for r = 1:size(runs, 2)
                        if exist([src_dir filesep SJs{sj} filesep 'func' filesep runs{sj, r}])
                            display(['Step 7, smoothing: ' SJs{sj} ', ' runs{sj, r}'])
                            funcPath = [src_dir filesep SJs{sj}];
                            run_dir  = fullfile(funcPath, 'func');

                            B7_smoothing_run(run_dir, SJs{sj}, ['^' currPrefix runs{sj, r}], kernel_size);
                            display([SJs{sj} ', ' runs{sj, r} ' is done'])
                        else
                            display('###########################################################')
                            display(['############### ' SJs{sj} ', ' runs{sj, r} ' does not exist ###########'])
                        end
                    end
                end
            end
            currPrefix = ['s' num2str(unique(kernel_size)) currPrefix];

    end

end

end