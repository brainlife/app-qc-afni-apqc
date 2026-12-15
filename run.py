#!/usr/bin/env python3
"""AFNI QC (APQC) on brainlife.io, following Reynolds, Taylor & Glen (2023).

Reynolds RC, Taylor PA, Glen DR (2023). Quality control practices in FMRI analysis:
Philosophy, methods and examples using AFNI. Front. Neurosci. 16:1073800.
Scripts: https://github.com/afni/apaper_afniqc_frontiers (BSD 2-Clause).

Steps, as in the paper's scripts (scripts_biowulf_fmri_rest / _task):
  do_05_deob   deoblique the T1w
  do_12_fs     optional: a FreeSurfer input gives the brain mask for @SSwarper
  do_13_ssw    @SSwarper: skull strip and nonlinear warp to MNI152_2009_template_SSW
  do_15_events task only: timing_tool.py turns events.tsv into AFNI timing files
  do_2x_ap     afni_proc.py with the paper's options; writes the APQC HTML report
  gssrt_ap     gen_ss_review_table.py thresholds -> include / warn / exclude

Runs inside the AFNI container with Python's standard library only.
"""
import glob
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import urllib.request

TEMPLATE = "MNI152_2009_template_SSW.nii.gz"
TEMPLATE_URL = "https://afni.nimh.nih.gov/pub/dist/atlases/afni_atlases_dist/" + TEMPLATE
TEMPLATE_SHA256 = "1c85bc836d0ce2ce41abab5c54cae6ceb9e3c6d87ba651c5c01fab99448350cf"

# gssrt_ap.tcsh in the paper's repository. "fraction TRs censored" is the task-only
# stimulus censor fraction (the fmri_task version of the script adds it).
EXCLUDE = [
    ("final DF fraction", "LE", 0.6),
    ("censor fraction", "GE", 0.2),
    ("fraction TRs censored", "GE", 0.2),
    ("average censored motion", "GE", 0.15),
    ("max censored displacement", "GE", 8),
    ("global correlation (GCOR)", "GE", 0.20),
    ("flip guess", "EQ", "DO_FLIP"),
]
WARN = [
    ("final DF fraction", "LE", 0.7),
    ("censor fraction", "GE", 0.15),
    ("fraction TRs censored", "GE", 0.15),
    ("average censored motion", "GE", 0.1),
    ("max censored displacement", "GE", 6),
    ("global correlation (GCOR)", "GE", 0.15),
    ("TSNR average", "LT", 150),
]

# Paper defaults (do_22_ap_rest_NL.tcsh and do_21_ap_task_NL.tcsh).
DEFAULTS = {
    "rest": {"blur_size": 5, "final_dxyz": 3.0, "censor_motion": 0.2, "censor_outliers": 0.05},
    "task": {"blur_size": 6, "final_dxyz": 3.0, "censor_motion": 0.3, "censor_outliers": 0.05},
}

WORK = os.path.abspath("work")


def fail(message):
    print("ERROR: " + message, file=sys.stderr)
    sys.exit(1)


def run(cmd, cwd=None):
    print("+ " + " ".join(str(c) for c in cmd), flush=True)
    subprocess.run([str(c) for c in cmd], cwd=cwd, check=True)


def number(value, default):
    if value in (None, ""):
        return default
    try:
        return float(value)
    except (TypeError, ValueError):
        fail("config value %r is not a number" % (value,))


def subject_id(config):
    """AFNI subject id from the input's brainlife subject (letters, digits, '-' and '_' only)."""
    for item in config.get("_inputs") or []:
        sub = (item.get("meta") or {}).get("subject")
        if sub:
            return "sub-" + re.sub(r"[^A-Za-z0-9]", "", str(sub))
    return "sub-01"


def get_template():
    os.makedirs(WORK, exist_ok=True)
    path = os.path.join(WORK, TEMPLATE)
    if not os.path.exists(path):
        print("+ downloading " + TEMPLATE_URL, flush=True)
        urllib.request.urlretrieve(TEMPLATE_URL, path)
    digest = hashlib.sha256(open(path, "rb").read()).hexdigest()
    if digest != TEMPLATE_SHA256:
        os.remove(path)
        fail("%s checksum mismatch (got %s)" % (TEMPLATE, digest))
    return path


def deoblique(t1, subj):
    """do_05_deob.tcsh: recenter and deoblique the T1w header (no resampling)."""
    out = os.path.join(WORK, "deob")
    os.makedirs(out, exist_ok=True)
    run(["3dcopy", t1, "tmp"], cwd=out)
    run(["3drefit", "-oblique_recenter", "tmp+orig.HEAD"], cwd=out)
    run(["3drefit", "-deoblique", "tmp+orig.HEAD"], cwd=out)
    anat = os.path.join(out, subj + "_T1w.nii.gz")
    run(["3dcopy", "tmp+orig.HEAD", anat], cwd=out)
    for f in glob.glob(os.path.join(out, "tmp+orig.*")):
        os.remove(f)
    return anat


def freesurfer_mask(fs_dir, subj, anat):
    """do_12_fs.tcsh (SUMA step) + do_13_ssw.tcsh: whole-brain mask from FreeSurfer's aparc+aseg.

    The FreeSurfer input is read-only, so SUMA is written into a work folder of links.
    """
    fs_work = os.path.join(WORK, "fs", subj)
    os.makedirs(fs_work, exist_ok=True)
    for sub in os.listdir(fs_dir):
        link = os.path.join(fs_work, sub)
        if not os.path.exists(link):
            os.symlink(os.path.abspath(os.path.join(fs_dir, sub)), link)
    run(["@SUMA_Make_Spec_FS", "-fspath", fs_work, "-sid", subj, "-NIFTI"], cwd=fs_work)
    source = glob.glob(os.path.join(fs_work, "SUMA", "fs_parc_wb_mask.nii*"))
    if not source:
        fail("@SUMA_Make_Spec_FS did not write SUMA/fs_parc_wb_mask.nii.gz")
    mask = os.path.join(WORK, "ssw_mask_%s.nii.gz" % subj)
    run(["3dAllineate", "-1Dmatrix_apply", "IDENTITY", "-final", "NN",
         "-source", source[0], "-master", anat, "-prefix", mask])
    return mask


def sswarper(anat, subj, template, mask):
    """do_13_ssw.tcsh."""
    out = os.path.join(WORK, "ssw")
    cmd = ["@SSwarper", "-base", template, "-subid", subj, "-input", anat,
           "-cost_nl_final", "lpa", "-odir", out]
    if mask:
        cmd[5:5] = ["-mask_ss", mask]
    run(cmd)
    return out


def timing(events, config):
    """do_15_events.tcsh: one AFNI timing file per trial_type.

    The paper marries each onset to the reaction time (falling back to the duration
    column) and models it with dmUBLOCK(-2); without a reaction_time column the
    duration column is used.
    """
    header = open(events).readline().rstrip("\n").split("\t")
    for column in ("onset", "duration", "trial_type"):
        if column not in header:
            fail("events.tsv has no %r column (columns: %s)" % (column, ", ".join(header)))
    dur = config.get("duration_column") or ("reaction_time" if "reaction_time" in header else "duration")
    if dur not in header:
        fail("events.tsv has no %r column" % dur)
    out = os.path.join(WORK, "events")
    os.makedirs(out, exist_ok=True)
    run(["timing_tool.py", "-multi_timing_3col_tsv", events,
         "-tsv_labels", "onset", dur, "trial_type",
         "-tsv_def_dur_label", "duration",
         "-write_multi_timing", out + "/"])
    files = sorted(glob.glob(os.path.join(out, "times.*.txt")))
    if not files:
        fail("timing_tool.py wrote no timing files")
    labels = [os.path.basename(f)[len("times."):-len(".txt")] for f in files]
    return files, labels


def afni_proc(subj, bold, ssw, template, mode, params, stim):
    """do_22_ap_rest_NL.tcsh (rest) or do_21_ap_task_NL.tcsh (task)."""
    out = os.path.join(WORK, "ap")
    os.makedirs(out, exist_ok=True)
    warp = [os.path.join(ssw, "anatQQ.%s.nii" % subj),
            os.path.join(ssw, "anatQQ.%s.aff12.1D" % subj),
            os.path.join(ssw, "anatQQ.%s_WARP.nii" % subj)]
    blocks = ["despike"] if mode == "rest" else []
    blocks += ["tshift", "align", "tlrc", "volreg", "mask", "blur", "scale", "regress"]
    cmd = ["afni_proc.py",
           "-subj_id", subj,
           "-blocks"] + blocks + [
           "-radial_correlate_blocks", "tcat", "volreg",
           "-copy_anat", os.path.join(ssw, "anatSS.%s.nii" % subj),
           "-anat_has_skull", "no",
           "-anat_follower", "anat_w_skull", "anat", os.path.join(ssw, "anatU.%s.nii" % subj),
           "-dsets", bold]
    if mode == "rest":
        cmd += ["-tcat_remove_first_trs", str(int(params["remove_first_trs"]))]
    cmd += ["-align_unifize_epi", "local",
            "-align_opts_aea", "-cost", "lpc+ZZ", "-giant_move", "-check_flip",
            "-tlrc_base", template,
            "-tlrc_NL_warp",
            "-tlrc_NL_warped_dsets"] + warp + [
            "-volreg_align_to", "MIN_OUTLIER",
            "-volreg_align_e2a",
            "-volreg_tlrc_warp",
            "-volreg_warp_dxyz", str(params["final_dxyz"]),
            "-volreg_compute_tsnr", "yes",
            "-blur_size", str(params["blur_size"])]
    if mode == "task":
        cmd += ["-blur_in_mask", "yes"]
    cmd += ["-mask_epi_anat", "yes"]
    if mode == "task":
        files, labels = stim
        cmd += ["-regress_stim_times"] + files
        cmd += ["-regress_stim_labels"] + labels
        cmd += ["-regress_stim_types", "AM1",
                "-regress_basis_multi", "dmUBLOCK(-2)"]
    cmd += ["-regress_motion_per_run",
            "-regress_censor_motion", str(params["censor_motion"]),
            "-regress_censor_outliers", str(params["censor_outliers"])]
    if mode == "rest":
        cmd += ["-regress_apply_mot_types", "demean", "deriv",
                "-regress_est_blur_epits"]
    else:
        nthreads = subprocess.run(["afni_check_omp"], stdout=subprocess.PIPE, universal_newlines=True).stdout.strip() or "1"
        opts = ["-jobs", nthreads]
        if set(stim[1]) >= {"TASK", "CONTROL"}:   # the paper's two contrasts, for its TASK/CONTROL design
            opts += ["-num_glt", "2",
                     "-gltsym", "SYM: TASK -CONTROL", "-glt_label", "1", "T-C",
                     "-gltsym", "SYM: 0.5*TASK +0.5*CONTROL", "-glt_label", "2", "meanTC"]
        cmd += ["-regress_compute_fitts",
                "-regress_fout", "no",
                "-regress_opts_3dD"] + opts + [
                "-regress_3dD_stop",
                "-regress_reml_exec",
                "-regress_make_ideal_sum", "sum_ideal.1D"]
    cmd += ["-regress_est_blur_errts",
            "-html_review_style", "pythonic"]
    run(cmd, cwd=out)
    run(["tcsh", "-xef", "proc." + subj], cwd=out)
    return os.path.join(out, subj + ".results")


def review_values(results, subj):
    """Read out.ss_review.<subj>.txt ("label : value" lines)."""
    values = {}
    for line in open(os.path.join(results, "out.ss_review.%s.txt" % subj)):
        if ":" not in line:
            continue
        key, _, value = line.partition(":")
        values[key.strip()] = value.strip()
    return values


def check(values, rules):
    hits = []
    for label, op, limit in rules:
        if label not in values:
            continue
        raw = values[label].split()[0] if values[label] else ""
        if op == "EQ":
            ok = raw == limit
        else:
            try:
                x = float(raw)
            except ValueError:
                continue
            ok = {"LE": x <= limit, "GE": x >= limit, "LT": x < limit}[op]
        if ok:
            hits.append("%s = %s (%s %s)" % (label, raw, op, limit))
    return hits


def gssrt(results, subj):
    """The paper's gen_ss_review_table.py calls, saved next to the report."""
    infile = os.path.join(results, "out.ss_review.%s.txt" % subj)
    tables = {}
    for name, rules in (("exclude", EXCLUDE), ("warns", WARN)):
        cmd = ["gen_ss_review_table.py", "-outlier_sep", "space"]
        for label, op, limit in rules:
            cmd += ["-report_outliers", label, op, str(limit)]
        cmd += ["-infiles", infile]
        proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
        tables[name] = proc.stdout
    return tables


def load_1d(path):
    rows = []
    for line in open(path):
        line = line.split("#")[0].strip()
        if line:
            rows.append(line.split())
    return rows


def write_regressors(results, subj, out):
    """Motion estimates, Euclidean norm, outlier fraction and censor flags per volume."""
    os.makedirs(out, exist_ok=True)
    motion = load_1d(os.path.join(results, "dfile_rall.1D"))
    columns = {"rot_z_roll": [], "rot_x_pitch": [], "rot_y_yaw": [],
               "trans_z_dS": [], "trans_x_dL": [], "trans_y_dP": []}
    names = list(columns)
    for row in motion:
        for name, value in zip(names, row):
            columns[name].append(value)
    extra = [("enorm", "motion_%s_enorm.1D" % subj),
             ("outlier_fraction", "outcount_rall.1D"),
             ("censor", "censor_%s_combined_2.1D" % subj)]
    for name, filename in extra:
        path = os.path.join(results, filename)
        if os.path.exists(path):
            columns[name] = [r[0] for r in load_1d(path)]
    n = len(motion)
    keep = [k for k in columns if len(columns[k]) == n]
    with open(os.path.join(out, "regressors.tsv"), "w") as f:
        f.write("\t".join(keep) + "\n")
        for i in range(n):
            f.write("\t".join(columns[k][i] for k in keep) + "\n")
    desc = {
        "rot_z_roll": "Rotation about the inferior-superior axis (degrees), AFNI 3dvolreg 'roll'.",
        "rot_x_pitch": "Rotation about the left-right axis (degrees), AFNI 'pitch'.",
        "rot_y_yaw": "Rotation about the anterior-posterior axis (degrees), AFNI 'yaw'.",
        "trans_z_dS": "Translation along the inferior-superior axis (mm), AFNI 'dS'.",
        "trans_x_dL": "Translation along the left-right axis (mm), AFNI 'dL'.",
        "trans_y_dP": "Translation along the anterior-posterior axis (mm), AFNI 'dP'.",
        "enorm": "Euclidean norm of the motion derivatives (mm), used for motion censoring.",
        "outlier_fraction": "Fraction of brain voxels that are outliers in each volume (3dToutcount).",
        "censor": "1 = volume kept, 0 = volume censored (motion or outliers).",
    }
    json.dump({k: {"Description": desc[k]} for k in keep}, open(os.path.join(out, "regressors.json"), "w"), indent=1)


def write_report(results, subj, out, tables, verdict):
    html = os.path.join(out, "html")
    qc = os.path.join(results, "QC_" + subj)
    if not os.path.isdir(qc):
        fail("afni_proc.py wrote no APQC report (%s)" % qc)
    if os.path.exists(html):
        shutil.rmtree(html)
    shutil.copytree(qc, html)
    for name, text in tables.items():
        open(os.path.join(html, "gssrt_%s.txt" % name), "w").write(text)
    json.dump(verdict, open(os.path.join(html, "qc_verdict.json"), "w"), indent=1)
    open(os.path.join(out, "index.html"), "w").write(
        '<!doctype html><meta charset="utf-8"><meta http-equiv="refresh" content="0; url=html/index.html">'
        '<a href="html/index.html">AFNI APQC report</a>\n')


def main():
    config = json.load(open("config.json"))
    t1, bold = config.get("t1"), config.get("bold")
    if not t1 or not os.path.exists(t1):
        fail("config 't1' is missing or not a file")
    if not bold or not os.path.exists(bold):
        fail("config 'bold' is missing or not a file")
    t1, bold = os.path.abspath(t1), os.path.abspath(bold)
    events = config.get("events") or ""
    if events:
        events = os.path.abspath(events)
    has_events = bool(events) and os.path.exists(events)
    mode = config.get("mode") or "auto"
    if mode == "auto":
        mode = "task" if has_events else "rest"
    if mode not in ("rest", "task"):
        fail("config 'mode' must be auto, rest or task")
    if mode == "task" and not has_events:
        fail("mode 'task' needs an events.tsv in the functional input")
    params = dict(DEFAULTS[mode])
    for key in list(params):
        params[key] = number(config.get(key), params[key])
    params["remove_first_trs"] = number(config.get("remove_first_trs"), 0)

    subj = subject_id(config)
    os.environ.setdefault("AFNI_COMPRESSOR", "GZIP")
    os.environ.setdefault("OMP_NUM_THREADS", str(os.cpu_count() or 1))
    print("++ subject %s, mode %s, parameters %s" % (subj, mode, params), flush=True)

    template = get_template()
    anat = deoblique(t1, subj)
    fs = os.path.abspath(config["freesurfer"]) if config.get("freesurfer") else ""
    mask = freesurfer_mask(fs, subj, anat) if fs and os.path.isdir(fs) else None
    ssw = sswarper(anat, subj, template, mask)
    stim = timing(events, config) if mode == "task" else None
    results = afni_proc(subj, bold, ssw, template, mode, params, stim)

    values = review_values(results, subj)
    excluded, warned = check(values, EXCLUDE), check(values, WARN)
    rating = "exclude" if excluded else ("warn" if warned else "include")
    keep = ["final DF fraction", "censor fraction", "fraction TRs censored", "average censored motion",
            "max censored displacement", "global correlation (GCOR)", "TSNR average", "flip guess",
            "num TRs per run", "final voxel resolution", "AFNI version"]
    verdict = {"rating": rating, "mode": mode, "exclude_reasons": excluded, "warn_reasons": warned,
               "parameters": params, "values": {k: values[k] for k in keep if k in values},
               "protocol": "Reynolds, Taylor & Glen 2023 (doi:10.3389/fnins.2022.1073800)"}

    write_report(results, subj, "report", gssrt(results, subj), verdict)
    write_regressors(results, subj, "regressors")

    tags = ["qc-" + rating, "afni-apqc", mode]
    meta = {"qc": verdict}
    messages = [{"type": {"include": "success", "warn": "warning", "exclude": "error"}[rating],
                 "msg": "AFNI APQC rating: %s" % rating.upper()}]
    for reason in excluded:
        messages.append({"type": "error", "msg": "exclude: " + reason})
    for reason in warned:
        messages.append({"type": "warning", "msg": "warn: " + reason})
    product = {
        "brainlife": messages,
        "report": {"tags": tags, "meta": meta},
        "regressors": {"tags": tags, "meta": meta},
    }
    json.dump(product, open("product.json", "w"), indent=1)
    print("++ rating: %s" % rating)

    if not config.get("keep_work"):
        shutil.rmtree(WORK, ignore_errors=True)


if __name__ == "__main__":
    main()
