% test for SEBs NORMAL SEQUENCE

cd '/path/to/block_stimuli'
addpath('/path/to/porttalk')
%% ####################################

% subject info
subj = 32;
run = 8;

multi_factor = 4;
expected_tr = 0.54;
slices = 36;
ISI = 0.18;
assurance = 0.01;

%% def trials

run_code = run_dist(run);   % create run_dist in the randomizer script

disp('------------------------------------');
disp(['subj: ' num2str(subj) ', run: ' num2str(run) ', run type: ' char(run_list(run)) ', catches: ' num2str(catches(run))]);

% stim length
if run_code == 0        % short
    stim_length = 8;    % ~4s
elseif run_code == 1    % long
    stim_length = 16;   % ~8s
end

this_catch = catches(run);
volumes = 8*multi_factor + stim_length;   % 8, 16, 24, 32
shuffle = 1;
new_tr = 0.06;   % fixed to sequence
trials = slices/multi_factor;

% jitter:
% multi --> 40 +/- 8
jitter = repelem(volumes, trials+1);   % should equal length of trials for simplicity
temp = jitter + [(repelem([0 2 4], trials/3)*multi_factor) repelem(2, 1)*multi_factor];
ITIs = temp(randperm(length(temp)));
number_volumes = sum(ITIs) + 4;   % 2 vol at the beginning + 2 at the end
disp(['number of volumes in total: ' num2str(number_volumes)]);
stim_vol = cumsum(ITIs) - ITIs(1) + 2;   % more extra vol for multi --> change to just 2 vol at beginning + 2 at end

%% ####################################

plain_indis = [1:trials repelem(99, 1)];
catch_trials = zeros(1, numel(plain_indis));

% build trial order
if shuffle == 1
    slice_ind = plain_indis(randperm(trials+1));
    catch_trials(slice_ind == 99) = 1;
    slice_ind(slice_ind == 99) = 1;
else
    slice_ind = plain_indis;
end
stim_slices = (stim_vol-1)*(trials) + slice_ind;

% initialize parallel port connection to DS7
ioObj = io64;
status = io64(ioObj);
address = hex2dec('3FF8'); % port address
data_out = 128; % parallel port pin connected to DS 7
data_last = 0;

% write log file
DesignMat = [[1:(trials+1)]'   ...    % 1. Trial number
    stim_vol' ...                     % 2. Stimulated volume
    slice_ind' ...                    % 3. Stimulated slice in stim_vol
    stim_slices' ...                  % 4. Stimulated slice
    [1:(trials+1)]'*0 ...             % 5. Index of stimulated slice
    catch_trials'];                   % 6. Is it a catch trial?

% Get datetime
dt = datestr(now, 'dd-mm-YYYY_HH-MM-SS');
save(['Logs' filesep 'DesignMat_subject-' num2str(subj) '_run-' num2str(run) '_block-' num2str(stim_length/2) '_slices-' num2str(slices) '_multi-' num2str(multi_factor) '_shuffle-' num2str(shuffle) '_' dt '.mat'], "DesignMat")
DesignMat_C = arrayfun(@num2str, DesignMat, 'UniformOutput', false);

% Create the log file to be filled during the experiment
fileID = fopen(['Logs' filesep 'LogFile_subject-' num2str(subj) '_run-' num2str(run) '_block-' num2str(stim_length/2) '_slices-' num2str(slices) '_multi-' num2str(multi_factor) '_shuffle-' num2str(shuffle) '_' dt '.tsv'], 'w');
formatSpec2 = '%s\t%s\t%s\t%s\t%s\t%s\n';  
labels = ["TrialNr" "StimVol" "StimSlice" "StimSliceInd" "TriggerTime" "CatchTrial"];   % column labels for the log file
fprintf(fileID, formatSpec2, labels);      % print column labels as first row

% Psychtoolbox setup
PsychDefaultSetup(2);
KbName('UnifyKeyNames')
fmriTrig1 = KbName('5%');
fmriTrig2 = KbName('5');
RestrictKeysForKbCheck([fmriTrig1 fmriTrig2]);
disp(['--- run type: ', char(run_list(run)), ' ---'])
disp('waiting for trigger(s)...')
commandwindow;

%% ####################################

vol_count = 0;
slicetime = zeros(1, trials+1);
triggerTime = zeros(1, trials+1);
trial_count = 0;
this_vol = -99;
catches_so_far = 0;

while vol_count < number_volumes
    [keyIsDown, timeSecs, keyCode] = PsychHID('KbCheck');
    keyCode = find(keyCode, 1);
    if keyIsDown
        if keyCode == fmriTrig1 || keyCode == fmriTrig2
            if vol_count == 0
                mri_time = GetSecs;
            end
            vol_count = vol_count + 1;

            if any(stim_vol == vol_count)
                this_vol = vol_count;
                trial_count = trial_count + 1;

                disp(['trial: ' num2str(trial_count) ', stim at slice(s) ' num2str(slice_ind(trial_count)) ' in volume ' num2str(vol_count) ' catch trial: ' num2str(catch_trials(trial_count))]);

                WaitSecs(new_tr * (slice_ind(trial_count) - 1));
                triggerTime(trial_count) = GetSecs - mri_time;

                if catch_trials(trial_count) == 1 && catches_so_far == 0
                    catches_so_far = 1;

                    for i = 1:stim_length*3

                        if i == round((stim_length*3)/2) && this_catch == 1
                            disp('catch!')
                        else
                            io64(ioObj, address, data_out);   % send 128
                        end

                        WaitSecs(assurance);
                        io64(ioObj, address, data_last);   % send 0

                        tic
                        temp_now = toc;

                        if i == 1
                            KbReleaseWait;
                        end

                        while temp_now < (ISI - assurance)
                            [keyIsDown2, timeSecs, keyCode2] = PsychHID('KbCheck');
                            keyCode2 = find(keyCode2, 1);
                            if keyIsDown2
                                if keyCode2 == fmriTrig1 || keyCode2 == fmriTrig2
                                    vol_count = vol_count + 1;
                                end
                                KbReleaseWait;
                            end
                            temp_now = toc;
                        end
                    end
                else
                    for i = 1:stim_length*3

                        io64(ioObj, address, data_out);   % send 128
                        WaitSecs(assurance);
                        io64(ioObj, address, data_last);   % send 0

                        tic
                        temp_now = toc;

                        if i == 1
                            KbReleaseWait;
                        end

                        while temp_now < (ISI - assurance)

                            [keyIsDown2, timeSecs, keyCode2] = PsychHID('KbCheck');
                            keyCode2 = find(keyCode2, 1);
                            if keyIsDown2
                                if keyCode2 == fmriTrig1 || keyCode2 == fmriTrig2
                                    vol_count = vol_count + 1;
                                end
                                KbReleaseWait;
                            end
                            temp_now = toc;
                        end
                    end
                end
            end
        end
        KbReleaseWait;
    end
end

DesignMat(:,5) = triggerTime';
DesignMat_C = arrayfun(@num2str, DesignMat, 'UniformOutput', false);
for f = 1:length(slice_ind)
    fprintf(fileID, formatSpec2, DesignMat_C{f,:});
end

fclose(fileID);

disp('--- done! :) ---');
disp(['amount of catch trials: ' num2str(this_catch)]);
disp('------------------------------------');

theo_slice = (stim_vol-1)*(slices/multi_factor) + (slice_ind-1);
theo_time = theo_slice * new_tr;
result_time = theo_time - triggerTime;

plot(result_time);
hold on
plot([1:length(result_time)], repelem(-ISI-0.005, length(result_time)), "Color", 'red');
legend('difference to trigger time', 'catch trial');
ylim([-0.6, 0.1])
ylabel('seconds');
xlabel('trials');
hold off