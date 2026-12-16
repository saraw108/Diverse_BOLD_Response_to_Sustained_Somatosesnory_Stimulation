%%%% randomizer skript ---> workspace variable that defines order

sj = 32;
dt=datestr(now,'dd-mm-YYYY_HH-MM-SS');

%initialize random seed
disp('----------------');
rng("default")
rng(sj)
disp(['seed: ' num2str(sj)]);

short_block_runs = 4; %% will be coded as a 0
long_block_runs = 4; %% will be coded as 1

run_dist = [repelem(0, short_block_runs) repelem(1, long_block_runs)];
run_list = [repelem({'4er block (short)'}, short_block_runs), repelem({'8er block (long)'}, long_block_runs)];
catches = [0 0 1 1 0 0 1 1]; % half-half

new_order = randperm(short_block_runs + long_block_runs);
run_dist = run_dist(new_order);
run_list = run_list(new_order);
catches = catches(new_order);

disp(run_dist)

disp([['12345678']', ['        ']', char(run_list)]);
disp('----------------');

save(['Logs' filesep 'run_order_subject-' num2str(sj) '_' dt '.mat'], 'run_dist', 'run_list', 'catches')
