import os, glob
import pickle
import pandas as pd
import numpy as np
import nibabel as nib
from nilearn.glm.first_level import FirstLevelModel
from nilearn.surface import SurfaceImage
from nilearn.datasets import load_fsaverage
import argparse

n_jobs = int(os.environ.get('SLURM_CPUS_PER_TASK', 1))

fsaverage = load_fsaverage(mesh="fsaverage6")

parser = argparse.ArgumentParser()
parser.add_argument('--subject', required=True, help='e.g. sub-001')
args = parser.parse_args()
subj_id = args.subject
subj_num = int(subj_id.split('-')[1])

TR        = 0.06
BIN       = 3                     # average 3 TRs into one bin
TR_BINNED = TR * BIN              # 0.18 s
N_BINS    = 116                   # fixed window -> 20.88 s post-stimulus
FIR_DELAYS = list(range(N_BINS))

BSL_BINS = list(range(3))

LOG_DIR = '/path/to/Logs'
SRC_DIR = '/path/to/fsfast_project'
OUT_DIR = '/path/to/nilearn_fsavg6_sm6_fir_bsl_contr'
os.makedirs(OUT_DIR, exist_ok=True)
subj_out_dir = os.path.join(OUT_DIR, subj_id)
os.makedirs(subj_out_dir, exist_ok=True)

# Collect per-run surface data + condition label
run_dirs = sorted(glob.glob(os.path.join(SRC_DIR, subj_id, 'bold', '0*')))

raw = {'left': [], 'right': []}
run_cond = []
run_dur  = []

for run_dir in run_dirs:
    run_num = int(os.path.basename(run_dir))

    logs = glob.glob(os.path.join(
        LOG_DIR, f'LogFile_subject-{subj_num}_run-{run_num}_block-*_*.tsv'))
    if not logs:
        print(f'  {subj_id} run {run_num}: no log found, skipping')
        continue
    log_name = os.path.basename(sorted(logs)[-1])
    block = int(log_name.split('block-')[1].split('_')[0])

    if block == 4:
        cond, dur = 'condition1', 0.0
    elif block == 8:
        cond, dur = 'condition2', 0.0
    else:
        print(f'  {subj_id} run {run_num}: unexpected block {block}')

    data_l = nib.load(os.path.join(run_dir, 'lh.depthavg.sm6.fsaverage6.nii.gz')).get_fdata().squeeze()
    data_r = nib.load(os.path.join(run_dir, 'rh.depthavg.sm6.fsaverage6.nii.gz')).get_fdata().squeeze()

    # every run must be long enough to yield N_BINS bins
    needed_tr = N_BINS * BIN
    if data_l.shape[1] < needed_tr:
        print(f'  {subj_id} run {run_num}: only {data_l.shape[1]} TRs, '
              f'need {needed_tr} for {N_BINS} bins -> skipping')
        continue

    raw['left'].append(data_l)
    raw['right'].append(data_r)
    run_cond.append(cond)
    run_dur.append(dur)
    print(f'  {subj_id} run {run_num}: {cond}, dur={dur}, '
          f'n_tr={data_l.shape[1]} -> using first {needed_tr} TRs')

run_cond = np.array(run_cond)

# Zero-vertex mask across ALL runs (runs may have different n_tr)
mask = {}
for hemi in ['left', 'right']:
    dead = None
    for arr in raw[hemi]:
        d = np.all(arr == 0, axis=1)     # (n_vert,) dead in this run
        dead = d if dead is None else (dead & d)
    mask[hemi] = ~dead
    print(f'  {subj_id} {hemi}: masking {dead.sum()}/{dead.size} zero vertices')

# Bin (average) 3 TRs -> 1 bin, truncate to N_BINS, mask vertices
def bin_3tr(arr, n_bins):
    """arr: (n_vert, n_tr). Return (n_vert, n_bins) 3-TR-averaged."""
    a = arr[:, :n_bins * BIN]
    return a.reshape(a.shape[0], n_bins, BIN).mean(axis=2)

binned = {'left': [], 'right': []}
for hemi in ['left', 'right']:
    n_full = fsaverage["pial"].parts[hemi].n_vertices
    for arr in raw[hemi]:
        b = bin_3tr(arr, N_BINS)                       # (n_vert_full, N_BINS)
        b = b.copy()
        b[~mask[hemi]] = 0.0                           # enforce zeros on masked verts
        binned[hemi].append(b)                         # keep FULL length

# Fit one FIR model per (condition, hemisphere)
CONDS = ['condition1', 'condition2']
glms = {}

for cond in CONDS:
    idx = np.where(run_cond == cond)[0]
    if len(idx) == 0:
        print(f'WARNING: no runs for {cond}, skipping')
        continue

    for hemi in ['left', 'right']:
        imgs = []
        events = []
        for i_run in idx:
            surf_img = SurfaceImage(
                mesh={hemi: fsaverage["pial"].parts[hemi]},
                data={hemi: binned[hemi][i_run]},
            )
            imgs.append(surf_img)
            events.append(pd.DataFrame({
                'onset':      [0],
                'duration':   [run_dur[i_run]],
                'trial_type': [cond],
            }))

        glm = FirstLevelModel(
            t_r=TR_BINNED,
            hrf_model='fir',
            drift_model=None,
            fir_delays=FIR_DELAYS,
            noise_model='ols',
            standardize=None,
            signal_scaling=0,
            n_jobs=n_jobs,
            minimize_memory=False,
        )

        glm.fit(run_imgs=imgs, events=events)
        glms[(cond, hemi)] = glm

        dm = glm.design_matrices_[0]
        print(f'  {subj_id} {cond}/{hemi}: {len(idx)} runs, '
              f'{dm.shape[1]} DM cols (1 + {N_BINS} FIR + drift)')

        tag = f'{cond}_{hemi}'
        np.save(os.path.join(subj_out_dir, f'{subj_id}_{tag}_design_matrix.npy'), dm.values)
        with open(os.path.join(subj_out_dir, f'{subj_id}_{tag}_design_matrix_columns.txt'), 'w') as f:
            f.write('\n'.join(dm.columns))

        try:
            with open(os.path.join(subj_out_dir, f'{subj_id}_{tag}_glm.pkl'), 'wb') as f:
                pickle.dump(glm, f)
        except Exception as e:
            print(f'  {subj_id} {tag}: WARNING could not pickle GLM: {e}')

# Extract per-bin contrasts, back to full surface
n_vert_full = {'left':  fsaverage["pial"].parts["left"].n_vertices,
               'right': fsaverage["pial"].parts["right"].n_vertices}

w_bsl = -1.0 / len(BSL_BINS)

for (cond, hemi), glm in glms.items():
    for delay in FIR_DELAYS:
        if delay in BSL_BINS:
            continue  # no contrast for baseline bins

        col_name = f'{cond}_delay_{delay}'

        contrast_list = []
        valid = False
        for dm_i in glm.design_matrices_:
            cols_i = list(dm_i.columns)
            vec = np.zeros(len(cols_i))

            if col_name in cols_i:
                vec[cols_i.index(col_name)] = 1.0
                valid = True
                # subtract baseline bins (only those actually present)
                for k in BSL_BINS:
                    bsl_name = f'{cond}_delay_{k}'
                    if bsl_name in cols_i:
                        vec[cols_i.index(bsl_name)] += w_bsl
            # if col_name missing in this run, vec stays all-zero -> no contribution
            contrast_list.append(vec)

        if not valid:
            print(f'WARNING: {col_name} not in any run ({hemi})')
            continue

        beta_map = glm.compute_contrast(contrast_list, stat_type='t', output_type='effect_size')

        bin_id = delay - len(BSL_BINS)

        base = os.path.join(subj_out_dir, f'{subj_id}_{cond}_{hemi}_bin-{bin_id:03d}_vs_bsl')

        beta_arr = np.asarray(beta_map.data.parts[hemi]).ravel().astype(np.float32)
        beta_arr[~mask[hemi]] = np.nan          # keep the NaN convention for masked vertices

        img = nib.gifti.GiftiImage()
        img.add_gifti_data_array(nib.gifti.GiftiDataArray(beta_arr))
        nib.save(img, f'{base}_beta_data.gii')

print('done.')