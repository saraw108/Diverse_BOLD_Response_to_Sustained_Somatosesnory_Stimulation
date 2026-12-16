% contrasts

addpath('path\to\spm25');

matlabbatch{1}.spm.stats.con.spmmat = {'path\to\2nd_level_wbsl-3_bothinone_compare4-8_116_bins_factorial\SPM.mat'};

bsl = 3;
bsl_contr = 1;
bins = 113;

if bsl_contr == 0
    cons = [zeros(bins,bsl), -eye(bins), zeros(bins,bsl), zeros(bins); 
			zeros(bins,bsl), eye(bins), zeros(bins,bsl), zeros(bins); 
    		zeros(bins,bsl), zeros(bins), zeros(bins,bsl), -eye(bins);
    		zeros(bins,bsl), zeros(bins), zeros(bins,bsl), eye(bins);
			zeros(bins,bsl) -eye(bins), zeros(bins,bsl), eye(bins); 
			zeros(bins,bsl), eye(bins), zeros(bins,bsl), -eye(bins);
            ones(1,bsl)/bsl, zeros(1,bins), zeros(1,bsl), zeros(1,bins);
            zeros(1,bsl), zeros(1,bins), ones(1,bsl)/bsl, zeros(1,bins)];
    for b = 1:bins*6
        this_b = mod(b,bins);
        if this_b == 0
            this_b = bins;
        end
        if b <= bins
            this_pref = 'negative_4';
		elseif b <= bins*2
            this_pref = 'positive_4';
		elseif b <= bins*3
            this_pref = 'negative_8';
		elseif b <= bins*4
            this_pref = 'positive_8';
		elseif b <= bins*5
            this_pref = '8_vs_4';
        elseif b <= bins*6
            this_pref = '4_vs_8';
        elseif b == bins*6+1
            this_pref = 'bsl4-8';
        else
            this_pref = 'bsl8-4';
        end
        matlabbatch{1}.spm.stats.con.consess{b}.tcon.name = [num2str(this_pref) '_bin-' num2str(this_b)];
        matlabbatch{1}.spm.stats.con.consess{b}.tcon.weights = cons(b,:);
        matlabbatch{1}.spm.stats.con.consess{b}.tcon.sessrep = 'none';
    end

else
    
    cons1 =  [-eye(bsl+bins),    zeros(bsl+bins); ... % 4er negative against baseline
              eye(bsl+bins),    zeros(bsl+bins); ... % 4er positive against baseline
              zeros(bsl+bins), -eye(bsl+bins); ...   % 8er negative against baseline
              zeros(bsl+bins),  eye(bsl+bins)]; ...   % 8er positive against baseline


    % delete all baseline only contrasts
    cons1([1:bsl (bins+bsl+1):(bins+bsl*2) (2*(bins+bsl)+1):(2*bins+bsl*3) (3*(bins+bsl)+1):(3*bins+bsl*4)], :) = [];
    % 4er negative contrasts: against baseline
    cons1(1:bins, 1:bsl) = 1/bsl;
    % 4er positive contrasts: against baseline
    cons1((bins+1):(bins*2), 1:bsl) = -1/bsl;
    % 8er negative contrasts: against baseline
    cons1((bins*2+1):(bins*3), bins+bsl+1:bins+bsl*2) = 1/bsl;
    % 8er positive contrasts: against baseline
    cons1((bins*3+1):(bins*4), bins+bsl+1:bins+bsl*2) = -1/bsl; 
    
    for b = 1:size(cons1,1)

        this_b = mod(b,bins);

        if this_b == 0
            this_b = bins;
        end

        if b <= bins
            this_pref = 'negative_4';
        elseif b <= bins*2
            this_pref = 'positive_4';
        elseif b <= bins*3
            this_pref = 'negative_8';
        else
            this_pref = 'positive_8';
        end

        matlabbatch{1}.spm.stats.con.consess{b}.tcon.name = [num2str(this_pref) '_bin-' num2str(this_b)];
        matlabbatch{1}.spm.stats.con.consess{b}.tcon.weights = cons1(b,:);
        matlabbatch{1}.spm.stats.con.consess{b}.tcon.sessrep = 'none';

    end

    cons2 =  [-eye(bsl+bins),    eye(bsl+bins); ...   % 8 vs 4
               eye(bsl+bins),   -eye(bsl+bins)];      % 4 vs 8

    for c = 1:size(cons2,1)

        this_b = mod(c,bins+bsl);

        if this_b == 0
            this_b = bins+bsl;
        end
        
        if this_b > bsl
            this_b = this_b - bsl;
            other_pref = '';
        else
            other_pref = '_bsl';
        end

        if c <= bins+bsl
            this_pref = '8_vs_4';
        else
            this_pref = '4_vs_8';
        end

        matlabbatch{1}.spm.stats.con.consess{b+c}.tcon.name = [num2str(this_pref) other_pref '_bin-' num2str(this_b)];
        matlabbatch{1}.spm.stats.con.consess{b+c}.tcon.weights = cons2(c,:);
        matlabbatch{1}.spm.stats.con.consess{b+c}.tcon.sessrep = 'none';

    end

    cons3 =  [-eye(bsl+bins)/2,    -eye(bsl+bins)/2; ... % ALL negative against baseline
        eye(bsl+bins)/2,     eye(bsl+bins)/2]; ... % ALL positive against baseline


    % delete all baseline only contrasts
    cons3([1:bsl (bins+bsl+1):(bins+bsl*2)], :) = [];
    % negative contrasts: against baseline
    cons3(1:bins, [1:bsl bins+bsl+1:bins+bsl*2]) = 1/(bsl*2);
    % positive contrasts: against baseline
    cons3((bins+1):(bins*2), bins+bsl+1:bins+bsl*2) = -1/(bsl*2);

    for d = 1:size(cons3,1)

        this_d = mod(d,bins);

        if this_d == 0
            this_d = bins;
        end

        if d <= bins
            this_pref = 'ALL_negative';
        else
            this_pref = 'ALL_positive';
        end

        matlabbatch{1}.spm.stats.con.consess{b+c+d}.tcon.name = [num2str(this_pref) other_pref '_bin-' num2str(this_d)];
        matlabbatch{1}.spm.stats.con.consess{b+c+d}.tcon.weights = cons3(d,:);
        matlabbatch{1}.spm.stats.con.consess{b+c+d}.tcon.sessrep = 'none';

    end
end
matlabbatch{1}.spm.stats.con.delete = 1;

spm('defaults', 'FMRI');
spm_jobman('run', matlabbatch);

clear matlabbatch