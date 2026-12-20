#!/usr/bin/env python3
"""Close-out lane 2 (Nov 2026): voltage time series held in two open_derived Atlas sources -> private BIDS-iEEG drafts.
Run INSIDE a batch processing. NO upload. Source files are only read; output goes to work/bids-conversion/convert/<ID>/.

colepeu  = s500-literature-101, figshare 25305238 (CC BY 4.0), Lepeu et al. 2024 Nat Commun doi:10.1038/s41467-024-50504-9.
           Human_data/EL003_EEG_Ph.npy float64 [60 bipolar SEEG channels x 288 trials x 2000 samples], Fs = 500 Hz and
           epoch -1..3 s around a single electrical pulse (notebook Human_single_stim_LL_exc.ipynb). Trial table
           EL003_con_trial.csv (Stim, Int, Condition, Block, Sleep, Hour, Date, d per channel x trial). The Date column (a real
           recording date) and the per-channel line-length features are NOT copied.
cosilva  = s500-literature-180, zenodo 18651142 (cc-by-4.0), 'Data for Laminar organization of cellular microcircuits modulating
           human interictal epileptiform discharges' (Nat Neurosci 2026, doi:10.1038/s41593-026-02258-4).
           source_data/FIG1/sample_ieds_lfp_vars.npz lfp float64 [598245 x 384] at fs_lfp = 512 Hz (one continuous 19.5-min
           Neuropixels LFP excerpt; chan_depth in um). Other figure files (spikes, IED-locked epochs, short examples) not copied.
Usage: convert_lepeu_bids.py <ID>"""
import io, json, os, shutil, sys, zipfile
import numpy as np
sys.path.insert(0, "<PATH_TO_DATA>")
from bv import wtsv, wjson, write_brainvision, signal_test, is_voltage_like, load_numpy_pickle

R = "<PATH_TO_DATA>"
O = os.environ.get("OPEN_ROOT", "<PATH_TO_DATA>")
L = os.environ.get("OUT_ROOT", "<PATH_TO_OUTPUT>")
ID = sys.argv[1]
D = f"{L}/{ID}/draft"; OUT = f"{D}/bids_draft"


def fresh():
    if os.path.exists(f"{OUT}/.nemar"):
        sys.exit("REFUSE: tree has .nemar")
    if os.path.isdir(OUT):
        shutil.move(OUT, OUT + ".old-" + str(os.getpid()))
    os.makedirs(OUT, mode=0o700)
    os.makedirs(f"{OUT}/code", exist_ok=True)
    shutil.copyfile(os.path.abspath(__file__), f"{OUT}/code/convert_lepeu_bids.py")
    open(f"{OUT}/.bidsignore", "w").write("code/\n")


def fix_interval(vhdr, fs):
    """bv.py writes SamplingInterval with %g (6 digits): 1953.125 us became 1953.12 (512.0013 Hz). Write the exact value."""
    t = open(vhdr).read(); import re
    t2 = re.sub(r"SamplingInterval=[0-9.eE+-]+", f"SamplingInterval={1e6 / fs!r}", t)
    open(vhdr, "w").write(t2)
    assert f"SamplingInterval={1e6 / fs!r}" in t2


def rt_check(back, data):
    return float(np.max(np.abs(back.astype(np.float64) - data.astype(np.float32).astype(np.float64))))


def lepeu():
    import pandas as pd
    H = f"{O}/src-literature-101/_x/Code_Lepeu_and_al_2024.zip.d/Code_Notebook/In_Vivo_human/Human_data"
    a = np.load(f"{H}/EL003_EEG_Ph.npy", mmap_mode="r")
    nch, ntr, ns = a.shape
    assert (nch, ntr, ns) == (60, 288, 2000), a.shape
    FS = 500.0
    bp = pd.read_excel(f"{H}/EL003_labels.xlsx", sheet_name="BP")
    at = pd.read_excel(f"{H}/EL003_labels.xlsx", sheet_name="atlas")
    assert len(bp) == nch
    con = pd.read_csv(f"{H}/EL003_con_trial.csv")
    # stimulation-channel index base: the stimulated pair has distance d == 0 to itself
    # (rows with Chan == Stim must all have d == 0; with a 1-based Stim, Chan == Stim - 1 would be the self rows instead)
    selfrows = con[con.Chan == con.Stim]
    base0 = bool(len(selfrows)) and bool((selfrows.d == 0).all()) and not bool((con[con.Chan == con.Stim - 1].d == 0).any())
    fresh()
    sub = "sub-EL003"; d = f"{OUT}/{sub}/ieeg"; os.makedirs(d)
    task = "singlepulse"; ent = f"{sub}_task-{task}"
    names = [str(x) for x in bp.Clinic]
    data = np.concatenate([np.asarray(a[:, t, :], dtype=np.float64) for t in range(ntr)], axis=1)
    back = write_brainvision(d, ent + "_ieeg", data, FS, names, ns, ntr, unit="n/a",
                             comment="Lepeu et al. 2024 EL003_EEG_Ph.npy: 288 discontinuous 4-s epochs (-1..3 s around a single pulse)",
                             tool="bids-conversion convert_lepeu_bids.py")
    rt = rt_check(back, data); del back
    fix_interval(f"{d}/{ent}_ieeg.vhdr", FS)
    cond = {1: "BL", 2: "Fuma", 3: "Benzo"}
    wtsv(f"{d}/{ent}_channels.tsv", ["name", "type", "units", "low_cutoff", "high_cutoff", "sampling_frequency", "reference", "group", "status", "description"],
         [[n, "SEEG", "n/a", "n/a", "n/a", FS, "bipolar", str(bp.Area[i]), "good",
           f"bipolar pair {bp.ChanP[i]}-{bp.ChanN[i]}; label {bp.label[i]}; region {bp.Region[i]} {bp.Hemisphere[i]}; lesion={bp.Lesion[i]} IEA={bp.IEA[i]} SOZ={bp.SOZ[i]} (source label table)"]
          for i, n in enumerate(names)])
    wtsv(f"{d}/{sub}_electrodes.tsv", ["name", "x", "y", "z", "size", "region", "laterality", "desikan", "destrieux", "soz"],
         [[str(r.Clinic), round(float(r.x), 4), round(float(r.y), 4), round(float(r.z), 4), "n/a", str(r.Region), str(r.Laterality), str(r.Desikan), str(r.Destrieux), int(r.SOZ)]
          for r in at.itertuples()])
    wjson(f"{d}/{sub}_electrodes.json", {"region": {"Description": "source column Region (EL003_labels.xlsx, sheet atlas)"},
          "laterality": {"Description": "source column Laterality"}, "desikan": {"Description": "source column Desikan (atlas label)"},
          "destrieux": {"Description": "source column Destrieux (atlas label)"}, "soz": {"Description": "source column SOZ (1 = seizure-onset zone contact)"}})
    wjson(f"{d}/{sub}_coordsystem.json", {"iEEGCoordinateSystem": "Other", "iEEGCoordinateUnits": "mm",
          "iEEGCoordinateSystemDescription": "x/y/z as given in the source label table EL003_labels.xlsx (sheet 'atlas'); the space is not stated in the release (values consistent with a normalized/MNI-like space)."})
    ev = []; nmiss = 0
    for t in range(ntr):
        r = con[(con.Num == t)]
        if len(r):
            r0 = r.iloc[0]
            sc = int(r0.Stim); slab = names[sc] if base0 and 0 <= sc < nch else "n/a"
            ev.append([round(t * ns / FS, 4), round(ns / FS, 4), f"single_pulse_{cond.get(int(r0.Condition), 'cond' + str(int(r0.Condition)))}",
                       t * ns, round(1.0 * FS / FS, 3), sc, slab, float(r0.Int), int(r0.Condition), int(r0.Block), int(r0.Sleep), int(r0.Hour), t])
        else:
            nmiss += 1
            ev.append([round(t * ns / FS, 4), round(ns / FS, 4), "single_pulse_unlabelled", t * ns, 1.0, "n/a", "n/a", "n/a", "n/a", "n/a", "n/a", "n/a", t])
    wtsv(f"{d}/{ent}_events.tsv", ["onset", "duration", "trial_type", "sample", "pulse_time_in_epoch", "stim_index", "stim_channel", "intensity_mA",
                                   "condition_code", "block", "sleep", "clock_hour", "trial_index"], ev)
    wjson(f"{OUT}/task-{task}_events.json", {
        "onset": {"Description": "epoch start in the concatenated run", "Units": "s"}, "duration": {"Description": "epoch length (4 s)", "Units": "s"},
        "trial_type": {"Description": "single pulse + condition label (condition code 1/2/3 mapped to BL/Fuma/Benzo following the notebook's cond_labels list ['BM','BL','Fuma','Benzo'] indexed by code; inferred, not stated in a data dictionary)"},
        "sample": {"Description": "0-based sample of the epoch start"},
        "pulse_time_in_epoch": {"Description": "time of the stimulation pulse from the epoch start (epochs span -1..3 s around the pulse, notebook)", "Units": "s"},
        "stim_index": {"Description": "source column Stim (index of the stimulated bipolar pair)"},
        "stim_channel": {"Description": "stimulated bipolar pair (channels.tsv name; source Stim used as 0-based index, verified by distance d == 0 for the stimulated pair)" if base0 else "not resolved"},
        "intensity_mA": {"Description": "source column Int (stimulation intensity)", "Units": "mA"},
        "condition_code": {"Description": "source column Condition"}, "block": {"Description": "source column Block"},
        "sleep": {"Description": "source column Sleep (0 = awake)"}, "clock_hour": {"Description": "source column Hour (hour of day)"},
        "trial_index": {"Description": "0-based trial index (axis 1 of EL003_EEG_Ph.npy, source column Num)"}})
    wjson(f"{d}/{ent}_ieeg.json", {
        "TaskName": task,
        "TaskDescription": "Single-pulse electrical stimulation of two bipolar SEEG contact pairs at varied intensities during baseline and after drug administration (Lepeu et al. 2024, probing hippocampal excitability / critical dynamics).",
        "SamplingFrequency": FS, "PowerLineFrequency": 50, "SoftwareFilters": "n/a",
        "RecordingType": "epoched", "EpochLength": ns / FS, "RecordingDuration": data.shape[1] / FS,
        "SEEGChannelCount": nch, "ECOGChannelCount": 0, "EEGChannelCount": 0, "EOGChannelCount": 0, "ECGChannelCount": 0, "EMGChannelCount": 0,
        "MiscChannelCount": 0, "TriggerChannelCount": 0, "iEEGReference": "bipolar (adjacent contacts, source label table)", "iEEGGround": "n/a",
        "ElectricalStimulation": True,
        "ElectricalStimulationParameters": "single pulses on bipolar pairs (source column Int = intensity, mA); see events.tsv",
        "SubjectArtefactDescription": "288 discontinuous 4-s epochs (-1..3 s around each pulse) concatenated in trial order; New Segment marker per epoch. Stimulation artefact present at 1 s in each epoch."})
    wtsv(f"{OUT}/participants.tsv", ["participant_id", "species", "source_code"], [[sub, "homo sapiens", "EL003"]])
    wjson(f"{OUT}/participants.json", {"species": {"Description": "species"}, "source_code": {"Description": "patient code used in the release"}})
    st = signal_test(data[:, :100000], FS)
    rep = {"runs": [dict(sub=sub, n_channels=nch, n_epochs=ntr, file_s=data.shape[1] / FS, roundtrip_max_abs_err_vs_float32=rt, stats=st,
                         voltage_like=bool(is_voltage_like(st)), trials_without_table_rows=nmiss, stim_index_base0=base0)],
           "n_subjects": 1, "n_recordings": 1, "file_hours": data.shape[1] / FS / 3600}
    fh = rep["file_hours"]
    wjson(f"{OUT}/dataset_description.json", {
        "Name": "Single-pulse electrical stimulation stereo-EEG epochs from one epilepsy patient",
        "BIDSVersion": "1.10.0", "DatasetType": "raw", "License": "CC-BY-4.0",
        "Authors": ["Gregory Lepeu"],
        "HowToAcknowledge": "Cite Lepeu G. et al. (2024) The critical dynamics of hippocampal seizures, Nature Communications, doi:10.1038/s41467-024-50504-9, and figshare doi:10.6084/m9.figshare.25305238.v1.",
        "ReferencesAndLinks": ["https://doi.org/10.6084/m9.figshare.25305238.v1", "https://doi.org/10.1038/s41467-024-50504-9"],
        "SourceDatasets": [{"DOI": "10.6084/m9.figshare.25305238.v1"}],
        "GeneratedBy": [{"Name": "convert_lepeu_bids.py", "Description": "EL003_EEG_Ph.npy -> one epoched BrainVision run"}]})
    open(f"{OUT}/README", "w").write(f"""# Single-pulse electrical stimulation stereo-EEG epochs from one epilepsy patient

Source: figshare 25305238 (doi:10.6084/m9.figshare.25305238.v1, CC BY 4.0), file Code_Lepeu_and_al_2024.zip, folder
Code_Notebook/In_Vivo_human/Human_data: EL003_EEG_Ph.npy (time series), EL003_labels.xlsx (channel table),
EL003_con_trial.csv (trial table). Paper: Lepeu G. et al. (2024) The critical dynamics of hippocampal seizures,
Nature Communications, doi:10.1038/s41467-024-50504-9. The rest of the release (Epileptor simulations, mouse data, other
patients' summary metrics and code) is not included.

One patient (EL003), 60 bipolar SEEG channels, 288 trials of single electrical pulses on two bipolar pairs at varied
intensities. Each trial is a 4-s epoch from 1 s before to 3 s after the pulse, 500 Hz (values from the authors' notebook
Human_single_stim_LL_exc.ipynb). The epochs are concatenated in trial order into one run with a New Segment marker per
epoch. Values are signed and centred on zero (voltage, not an envelope); units are not stated in the release
(channels.tsv units n/a). Total epoch time {fh:.3f} h.

events.tsv holds per trial the stimulated pair, intensity (mA), condition code, block, sleep flag and clock hour from
EL003_con_trial.csv; {nmiss} trials have no row there (marked unlabelled). Condition codes 1/2/3 are mapped to BL/Fuma/Benzo
from the notebook's label list (inferred). The trial table's recording-date column and the line-length features are not
copied. Electrode coordinates and atlas labels come from EL003_labels.xlsx (space not stated).
""")
    shutil.copyfile(f"{L}/probe3.py", f"{OUT}/code/probe3.py")
    return rep


