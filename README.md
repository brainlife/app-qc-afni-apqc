[![Abcdspec-compliant](https://img.shields.io/badge/ABCD_Spec-v1.1-green.svg)](https://github.com/brain-life/abcd-spec)

# AFNI fMRI QC (APQC), Reynolds, Taylor & Glen 2023

Runs the AFNI quality-control protocol from the FMRI Open QC project on one functional run and its T1w:
the authors' `@SSwarper` and `afni_proc.py` commands, the APQC HTML report, and their
`gen_ss_review_table.py` thresholds, which rate the run **include**, **warn** or **exclude**.

The protocol comes from:

> Reynolds RC, Taylor PA, Glen DR (2023). Quality control practices in FMRI analysis: Philosophy, methods
> and examples using AFNI. *Front. Neurosci.* 16:1073800. https://doi.org/10.3389/fnins.2022.1073800

Their scripts are at https://github.com/afni/apaper_afniqc_frontiers (BSD 2-Clause). This App repeats
`do_05_deob`, `do_12_fs` (optional), `do_13_ssw`, `do_15_events` (task), `do_21_ap_task_NL` or
`do_22_ap_rest_NL`, and `gssrt_ap` for one participant. It is part of the brainlife.io Apps built from the
Frontiers Research Topic *Demonstrating Quality Control (QC) Procedures in fMRI*
(https://www.frontiersin.org/research-topics/33922).

## Inputs

| Input | Datatype | Use |
|---|---|---|
| `t1w` | `neuro/anat/t1w` | T1w, deobliqued, skull-stripped and warped to MNI152_2009 by `@SSwarper` |
| `func` | `neuro/func/task` | the BOLD run; its `events.tsv`, if present, makes this a task analysis |
| `freesurfer` (optional) | `neuro/freesurfer` | the paper's FreeSurfer brain mask for `@SSwarper` |

## Outputs

| Output | Datatype | Contents |
|---|---|---|
| `report` | `report/html` | the APQC HTML report (`html/index.html`), the `gen_ss_review_table.py` exclude and warn tables, and `qc_verdict.json` |
| `regressors` | `neuro/regressors` | per volume: six motion estimates, Euclidean norm, outlier fraction and the censor flag (1 kept, 0 censored) |

Both outputs carry the tag `qc-include`, `qc-warn` or `qc-exclude`, and the measures in their metadata
(`meta.qc`), so a project can be filtered by rating.

## Rating (from `gssrt_ap.tcsh`)

| Measure | Warn | Exclude |
|---|---|---|
| final DF fraction | ≤ 0.7 | ≤ 0.6 |
| censor fraction | ≥ 0.15 | ≥ 0.2 |
| fraction TRs censored (task stimuli) | ≥ 0.15 | ≥ 0.2 |
| average censored motion | ≥ 0.1 | ≥ 0.15 |
| max censored displacement | ≥ 6 | ≥ 8 |
| global correlation (GCOR) | ≥ 0.15 | ≥ 0.20 |
| TSNR average | < 150 | |
| flip guess | | DO_FLIP |

The paper also reads the APQC report by eye; the rating does not replace that.

## Mode and parameters

`mode` is `auto` (task when the run has an `events.tsv`, rest otherwise), `rest` or `task`. Defaults are the
paper's: rest uses blur 5 mm, motion censoring at 0.2 mm, outlier censoring at 5%, despiking, and
demeaned and derivative motion regressors; task uses blur 6 mm within the mask, motion censoring at 0.3 mm,
and one `dmUBLOCK(-2)` regressor per `trial_type`, each trial lasting its `reaction_time` (or its `duration`
when there is no reaction time). The paper's two contrasts (`TASK - CONTROL`, mean) are added when the
events have `TASK` and `CONTROL` trials. `blur_size`, `censor_motion`, `censor_outliers`, `final_dxyz`,
`remove_first_trs` (rest) and `duration_column` (task) can be changed.

## Example results

Test runs on brainlife.io (quartz @ IU, December 2026) on three subjects of [ds000030](https://openneuro.org/datasets/ds000030) (UCLA Consortium for Neuropsychiatric Phenomics, the source of the Open QC task data), resting state (`rest`) and the paired-associates encoding task (`pamenc`).

| Subject | Run | Rating | Why |
|---|---|---|---|
| 10506 | pamenc | warn | average censored motion 0.101 (warn at 0.1 or more) |
| 10506 | rest | exclude | 46% of volumes censored (exclude at 20% or more); final degrees-of-freedom fraction 0.43 (exclude at 0.6 or less) |
| 10517 | pamenc | include | 0.8% censored, TSNR 210 |
| 10517 | rest | include | 2.6% censored, TSNR 211 |
| 10523 | pamenc | include | 3.7% censored, TSNR 193 |
| 10523 | rest | include | no volumes censored, TSNR 189 |

Each data object shows its rating and the reasons on brainlife.io, carries a `qc-<rating>` tag, and keeps every
`gen_ss_review_table.py` value in `meta.qc`. A run takes about 6 to 10 hours, most of it `@SSwarper`.

## Running locally

```
cat > config.json <<EOF
{"t1": "t1.nii.gz", "bold": "bold.nii.gz", "events": "events.tsv", "mode": "auto"}
EOF
./main      # needs singularity; or: docker run ... afni/afni_make_build:AFNI_26.2.05 python3 run.py
```

The MNI152_2009_template_SSW template is downloaded from the AFNI site on each run and checked against its
SHA-256.

## Resources

8 cores, 32 GB, up to 12 hours (`@SSwarper` takes most of the time).
