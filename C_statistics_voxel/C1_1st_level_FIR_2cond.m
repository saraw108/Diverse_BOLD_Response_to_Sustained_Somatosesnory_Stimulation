function C1_1st_level_FIR_2cond(src_dir, SJs, excludeSJ, fir_out, currPrefix, total_FIR, bin_FIR, condnames, TR, runs, log_folder, block, SEBs, just_contrasts, scaling, bsl_c)

data_dir = src_dir;

%% Loop over Subjects
for sj = 1:numel(SJs)

    if ismember(sj, excludeSJ)
        continue;
    else
        sj_dir = fullfile(data_dir, SJs{sj});

        % SPM defaults
        spm('defaults','fmri');
        global defaults;
        global UFp;
        spm_jobman('initcfg');

        % Output directory (as subdirectory of the subject directory)
        tgt_dir = fullfile(sj_dir, fir_out);
        if ~exist(tgt_dir, 'dir')
            mkdir(tgt_dir)
        end

        if just_contrasts == 0

            % ---------------------------------------------------------------------
            % Setting FIR parameters
            % ---------------------------------------------------------------------
            jobs{1}.stats{1}.fmri_spec.dir = cellstr(tgt_dir);

            % Timing parameters
            jobs{1}.stats{1}.fmri_spec.timing.units   = 'secs';
            jobs{1}.stats{1}.fmri_spec.timing.RT      = TR;
            jobs{1}.stats{1}.fmri_spec.timing.fmri_t  = 36;
            jobs{1}.stats{1}.fmri_spec.timing.fmri_t0 = 1;

            % FIR specification
            jobs{1}.stats{1}.fmri_spec.bases.fir.length = total_FIR;
            jobs{1}.stats{1}.fmri_spec.bases.fir.order  = round(total_FIR/bin_FIR);

            % Other specifications
            jobs{1}.stats{1}.fmri_spec.fact   = struct('name', {}, 'levels', {});
            jobs{1}.stats{1}.fmri_spec.volt   = 1;
            jobs{1}.stats{1}.fmri_spec.global = scaling;
            jobs{1}.stats{1}.fmri_spec.mask   = {''};
            jobs{1}.stats{1}.fmri_spec.cvi    = 'None';

            % ---------------------------------------------------------------------
            % Specify the design / conditions / onsets
            % ---------------------------------------------------------------------

            nifti_dir = fullfile(sj_dir, 'func');

            counter = 0;

            for r = 1:size(runs,2)

                counter = counter + 1;
                if SEBs == 1
                    onsets = 0;
                else
                    cd(log_folder);
                    this_logs = dir(['LogFile_subject-' num2str(sj) '_run-' num2str(r) '*.tsv']);
                    this_log = tdfread(this_logs(end).name);
                    onsets = round(this_log.TriggerTime(this_log.CatchTrial == 0));
                end

                % High-pass filter cut-off (Hz)
                jobs{1}.stats{1}.fmri_spec.sess(counter).hpf = 128;

                % Data (EPIs/images) for the current session
                filename = fullfile(nifti_dir, [currPrefix runs{sj,r}]);
                f = spm_select('expand', filename);
                jobs{1}.stats{1}.fmri_spec.sess(counter).scans = cellstr(f);

                jobs{1}.stats{1}.fmri_spec.sess(counter).cond(1).name     = num2str(block(sj,r));
                jobs{1}.stats{1}.fmri_spec.sess(counter).cond(1).onset    = onsets;
                jobs{1}.stats{1}.fmri_spec.sess(counter).cond(1).duration = 0;
                jobs{1}.stats{1}.fmri_spec.sess(counter).cond(1).tmod     = 0;
                jobs{1}.stats{1}.fmri_spec.sess(counter).cond(1).pmod     = struct('name', {}, 'param', {}, 'poly', {});

            end

            % Create model
            fprintf('Creating GLM\n')
            spm_jobman('run', jobs);
            clear jobs

            % Model estimation
            load(fullfile(tgt_dir, 'SPM.mat'));
            fprintf('Estimating GLM\n');
            cd(tgt_dir);
            SPM = spm_spm(SPM);
            clear SPM;

        end

        %% Contrasts
        cnames = condnames;
        cvecs  = zeros(round(total_FIR/bin_FIR), 1);

        matlabbatch{1}.spm.stats.con.spmmat = {[tgt_dir filesep 'SPM.mat']};

        numRuns = size(runs,2);
        numCons = numel(cnames);

        if bsl_c > 0

            for c = 1:numCons
                for b = bsl_c:round(total_FIR/bin_FIR)

                    total_cons = [];

                    if b == bsl_c
                        convec = cvecs;
                        convec(1:bsl_c) = 1/bsl_c;

                        for r = 1:numRuns
                            if block(sj,r) == str2num(cnames{c})
                                total_cons = [total_cons; convec];
                            else
                                total_cons = [total_cons; -convec];
                            end
                        end

                        matlabbatch{1}.spm.stats.con.consess{(round(total_FIR/bin_FIR)-bsl_c+1)*(c-1)+(b-bsl_c+1)}.tcon.name = ['bsl_' cnames{c} '_vs_other_bsl'];

                    else
                        convec = cvecs;
                        convec(1:bsl_c) = -1/bsl_c;
                        convec(b) = 1;

                        for r = 1:numRuns
                            if block(sj,r) == str2num(cnames{c})
                                total_cons = [total_cons; convec];
                            else
                                total_cons = [total_cons; cvecs];
                            end
                        end
                        matlabbatch{1}.spm.stats.con.consess{(round(total_FIR/bin_FIR)-bsl_c+1)*(c-1)+(b-bsl_c+1)}.tcon.name = [cnames{c} '_' num2str(b-bsl_c) '_vs_bsl'];

                    end

                    matlabbatch{1}.spm.stats.con.consess{(round(total_FIR/bin_FIR)-bsl_c+1)*(c-1)+(b-bsl_c+1)}.tcon.weights = total_cons;
                    matlabbatch{1}.spm.stats.con.consess{(round(total_FIR/bin_FIR)-bsl_c+1)*(c-1)+(b-bsl_c+1)}.tcon.sessrep = 'none';
                end
            end

        else

            for c = 1:numCons
                for b = 1:round(total_FIR/bin_FIR)

                    convec = cvecs;
                    convec(b) = 1;

                    total_cons = [];
                    for r = 1:numRuns
                        if block(sj,r) == str2num(cnames{c})
                            total_cons = [total_cons; convec];
                        else
                            total_cons = [total_cons; cvecs];
                        end
                    end

                    matlabbatch{1}.spm.stats.con.consess{round(total_FIR/bin_FIR)*(c-1)+b}.tcon.name    = [cnames{c} '_' num2str(b)];
                    matlabbatch{1}.spm.stats.con.consess{round(total_FIR/bin_FIR)*(c-1)+b}.tcon.weights = total_cons;
                    matlabbatch{1}.spm.stats.con.consess{round(total_FIR/bin_FIR)*(c-1)+b}.tcon.sessrep = 'none';
                end
            end
        end

        % Delete existing contrasts (1 = yes)
        matlabbatch{1}.spm.stats.con.delete = 1;

        % Run the job
        fprintf('Computing 1st Level Contrasts\n')
        spm('defaults', 'FMRI');
        spm_jobman('run', matlabbatch);

        clear matlabbatch
    end
end

end