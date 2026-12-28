[![DOI](https://img.shields.io/badge/DOI-10.82901%2Fnemar.nm000633-blue)](https://doi.org/10.82901/nemar.nm000633)

# Single-pulse electrical stimulation stereo-EEG epochs from one epilepsy patient

Source: figshare 25305238 (doi:10.6084/m9.figshare.25305238.v1, CC BY 4.0), file Code_Lepeu_and_al_2024.zip, folder
Code_Notebook/In_Vivo_human/Human_data: EL003_EEG_Ph.npy (time series), EL003_labels.xlsx (channel table),
EL003_con_trial.csv (trial table). Paper: Lepeu G. et al. (2024) The critical dynamics of hippocampal seizures,
Nature Communications, doi:10.1038/s41467-024-50504-9. The rest of the release (Epileptor simulations, mouse data, other
patients' summary metrics and code) is not included.

One patient (EL003), 60 bipolar SEEG channels, 288 trials of single electrical pulses on two bipolar pairs at varied
intensities. Each trial is a 4-s epoch from 1 s before to 3 s after the pulse, 500 Hz (values from the authors' notebook
Human_single_stim_LL_exc.ipynb). The epochs are concatenated in trial order into one run with a New Segment marker per
epoch. Values are signed and centred on zero (voltage, not an envelope); units are not stated in the release
(channels.tsv units n/a). Total epoch time 0.320 h.

events.tsv holds per trial the stimulated pair, intensity (mA), condition code, block, sleep flag and clock hour from
EL003_con_trial.csv; 7 trials have no row there (marked unlabelled). Condition codes 1/2/3 are mapped to BL/Fuma/Benzo
from the notebook's label list (inferred). The trial table's recording-date column and the line-length features are not
copied. Electrode coordinates and atlas labels come from EL003_labels.xlsx (space not stated).

## Citation and contact

Gregory Lepeu. "Single-pulse electrical stimulation stereo-EEG epochs from one epilepsy patient". https://doi.org/10.6084/m9.figshare.25305238.v1. This deposit is a BIDS conversion of that release.

## Source and provenance
NEMAR BIDS release of figshare item 25305238 (doi:10.6084/m9.figshare.25305238.v1, Code_Lepeu_and_al_2024.zip, folder In_Vivo_human/Human_data), data of Lepeu G. et al. (2024) 'The critical dynamics of hippocampal seizures', Nature Communications, doi:10.1038/s41467-024-50504-9: https://doi.org/10.6084/m9.figshare.25305238.v1.
Licence / terms: CC BY 4.0 (figshare item licence).
Dates in `code/` and `sourcedata/` text (archive/converter stamps, not recording dates) have the day set to 01.

## Scope of this public release

- This deposit is prepared for public sharing on NEMAR under CC-BY-4.0, matching the licence of the cited Figshare V1 archive (doi:10.6084/m9.figshare.25305238.v1).
- It holds one patient (EL003) of the human data of the cited figshare V1 archive (doi:10.6084/m9.figshare.25305238.v1, Code_Lepeu_and_al_2024.zip, folder Code_Notebook/In_Vivo_human/Human_data): the files EL003_EEG_Ph.npy (time series), EL003_labels.xlsx (channel table) and EL003_con_trial.csv (trial table), converted to BIDS.
- Included paths: sub-EL003/ (the BIDS recording, channels, electrodes and events of that patient), participants.tsv/json, task-singlepulse_events.json, dataset_description.json, README.md, CHANGES, LICENSE, and code/ (convert_lepeu_bids.py, probe3.py, summary.json). No other patient's data, no summary metrics of other patients, no mouse data, simulations or code of the release, and no material obtained outside the figshare release are included; the original .npy/.xlsx/.csv files are not mirrored.
- Attribution: cite Lepeu et al. (2024), doi:10.1038/s41467-024-50504-9, and the figshare item (HowToAcknowledge).

## Ethics

Ethics Committee of the Canton Bern (ID 2018-01387); informed consent (Lepeu et al. 2024, Nature Communications, doi:10.1038/s41467-024-50504-9).

## Conversion

- Converted via `code/convert_lepeu_bids.py` from `EL003_EEG_Ph.npy`, `EL003_labels.xlsx`, and `EL003_con_trial.csv` in `Code_Lepeu_and_al_2024.zip` (`Code_Notebook/In_Vivo_human/Human_data`, Figshare V1 `doi:10.6084/m9.figshare.25305238.v1`) into one BrainVision float32 iEEG run (`sub-EL003/ieeg/`, 60 bipolar SEEG channels, 500 Hz, 288 4-s single-pulse epochs).
- In version 1.0.10, the BrainVision `.vhdr` `[Comment]` section was removed completely so the HEAD recording header carries zero free-text name findings (the earlier-commit `brainvision-comment-name` findings were strictly non-participant source citations in prior commits, not participant names).

## Licence and ethics status (2026-12-02)

- Licence recorded for this deposit: CC-BY-4.0, matching Figshare V1 archive 10.6084/m9.figshare.25305238.v1 (CC-BY-4.0).
- Ethics approvals recorded in dataset_description.json: Ethics Committee of the Canton Bern (ID 2018-01387); informed consent (Lepeu et al. 2024, Nature Communications, doi:10.1038/s41467-024-50504-9).

## At a glance

- 1 participant(s) (human sample subset EL003 from Figshare V1); 1 BrainVision iEEG recording (60 SEEG channels, 500 Hz, 288 epochs); task(s): singlepulse (conversion is BIDS-converted; details in Conversion above).

## Directory layout

- Root files: `dataset_description.json`, `README.md`, `CHANGES`, `LICENSE`, `participants.tsv`, `participants.json`, `task-singlepulse_events.json`.
- `sub-EL003/ieeg/`: 1 epoched BrainVision iEEG recording (`sub-EL003_task-singlepulse_ieeg.eeg/.vhdr/.vmrk`, 60 bipolar SEEG channels at 500 Hz, 288 4-s epochs) with `*_ieeg.json`, `*_channels.tsv`, `*_events.tsv`, `sub-EL003_electrodes.tsv`, `sub-EL003_electrodes.json`, and `sub-EL003_coordsystem.json`.
- `code/`: Conversion and inspection scripts (`convert_lepeu_bids.py`, `probe3.py`) and `summary.json`.
- `derivatives/neuralreport/`: 4-file NeuralReport quality-control summary (`report.html`, `summary.json`, `dataset_description.json`, `README.md`).
