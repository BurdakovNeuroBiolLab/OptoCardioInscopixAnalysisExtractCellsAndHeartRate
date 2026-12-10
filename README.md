# OptoCardioInscopixAnalysisExtractCellsAndHeartRate: HEKA / pupil alignment (MATLAB)

Aligns the HEKA recording (ECG, running, laser, sync channels) and the
DeepLabCut pupil tracking to the Inscopix cell traces, and plots the cell map
and traces with running, heart rate, RMSSD, laser and pupil underneath.

Its input is the Inscopix export of a recording, from IDPS or from
[OptoCardioInscopixCellFinder](https://github.com/BurdakovNeuroBiolLab/OptoCardioInscopixCellFinder) (same file names), plus the HEKA and pupil files.

## Files

All scripts are in this folder. Run `A_Parent_Align_Heka_Pupil_Inscopix`; it
calls the others.

| File | Contents |
|---|---|
| `A_Parent_Align_Heka_Pupil_Inscopix.m` | Parent script: pupil and HEKA data aligned to the Inscopix cell-trace frames |
| `plot_cellmap_and_traces.m` | Inscopix (IDPS) cell map and stacked traces |
| `select_cells_gui.m` | GUI: pick cells on the cell map, scroll through their traces with pupil, running, heart rate and laser underneath, and save the selection |
| `Extract_HekaData_GRIN.m` | HEKA data extraction |
| `pupilCircleFit.m` | DeepLabCut pupil circle fit |
| `alignPupilToHeka.m` | Pupil diameter onto the HEKA time base |
| `continuous_hrv_mouse.m` | Windowed HR / HRV from beat times (Nik and Mattia, with fixes) |
| `dfa_alpha1_local.m` | DFA alpha1 of an IBI series |
| `flag_bad_ibi.m` | Marks IBIs from missed / extra beats |
| `classifyECGBursts.m` | Labels every laser pulse train keep / misfire / reject with the ECG burst model |
| `extractBurstFeatures.m` | ECG response and quality features of each pulse train (used by `classifyECGBursts`) |
| `decideBurstLabel.m` | Turns the model's class probabilities into labels, leaning to reject |
| `ECGBurstModel.mat` | The trained ECG burst model |
| `Nik_and_Mattia_HeartRate_code_vs_Claude.md` | Comparison of the two heart-rate methods |

## Usage

Add this repository's folder to the MATLAB path, set the current folder to the
recording folder and run `A_Parent_Align_Heka_Pupil_Inscopix`
by name. Each recording folder holds exactly one of each:

- `*celltrace.csv`: cell traces (IDPS export or [OptoCardioInscopixCellFinder](https://github.com/BurdakovNeuroBiolLab/OptoCardioInscopixCellFinder))
- `*celltrace-props.csv`: IDPS cell props
- `*cellmap.tif` / `*cellmap.tiff`: cell map with white ROI outlines
- `*L.mat`: HEKA export
- `*zoompup*.csv`: DeepLabCut pupil tracking

If a folder has several cell props, traces or map files, the ones with
`cnmfe` in their name are used (`preferPattern` in
`plot_cellmap_and_traces.m`).
Files starting with `._` (macOS resource files) are ignored by every script.

## Scripts

- `A_Parent_Align_Heka_Pupil_Inscopix.m`: runs the pupil fit, the cell-trace plot and
  the HEKA extraction, puts the pupil diameter on the HEKA time base
  (`alignPupilToHeka`, column 8 of `extractedMatGRINcrop`), then bins
  `extractedMatGRINcrop` into one row per cell-trace frame (`hekaDS`, saved to
  `<traces>_hekaAligned.mat`). The GRIN synch high period is taken as the full
  Inscopix recording: its rising edge is the first frame, its falling edge the
  end of the last frame. Analogue channels are averaged per frame, run edge
  events are summed (encoder ticks per frame). Frames outside the GRIN/camera
  crop are NaN. Heart rate (`hrDS`, bpm) uses the method set in `hrMethod`:
  `'nikMattia'` (default; band-pass + `findpeaks`, no beat rejection, HR
  averaged over 3 s windows, as in preprocessMultipleMice_2) or `'claude'`
  (R peaks refined to sub-sample timing, missed / extra beats removed, HR beat
  to beat). HRV (HR, RMSSD, CVSD, CV_IBI, residual) comes from
  `continuous_hrv_mouse` (`hrvDS`), and DFA alpha1 over the whole crop
  (`alpha1Whole`). See `Nik_and_Mattia_HeartRate_code_vs_Claude.md`.
  Every laser pulse train is then labelled keep / misfire / reject by the ECG
  burst model (`classifyECGBursts`, `ECGBurstModel.mat`), as in
  `A_Batch_Laser_Blocks` of
  [OptoCardioPhotometryAnalysis](https://github.com/BurdakovNeuroBiolLab/OptoCardioPhotometryAnalysis).
  Whether the recording is opto or ctrl comes from the HEKA `*L.mat` file
  name (`ctrl` in the name means ctrl, any other `*L.mat`, e.g. `t45L.mat`,
  is opto), or set `treatment`. On
  ctrl recordings no response is expected, so a model 'misfire' counts as keep
  and a model 'keep' (an ECG change locked to the laser, most likely an
  artefact) as reject. The result is `burstTable` (one row per train, with
  onset in cell-trace time) and `laserDecisionDS` (per frame: 1 keep,
  2 misfire, 0 reject), and the laser panel colours the trains green / orange
  / red. A check figure per block shows the ECG (top) and HR (bottom) with
  all its trains (T1, T2, ... labelled with their decision),
  `trainWindowSec` = 5 s before the first and after the last train, laser
  pulses shaded; all panels share the same y axes. Set
  `classifyLaser = false` to skip this. The model needs the Statistics and
  Machine Learning and Signal Processing Toolboxes. It was trained on
  photometry recordings from the same rig (same ECG amplifier, 8 pulses at
  15 Hz per train), so it applies to the GRIN recordings unchanged.
  The static cell map + traces figure is off by default
  (`showCellMapFigure = false`), since the cell selection GUI shows the same.
  With `showCellMapFigure = true`, the `plot_cellmap_and_traces` figure gets five panels under the cell
  traces on the same time axis: running (encoder ticks/s), heart rate,
  RMSSD, laser and pupil diameter. Set `nCellsToShow` at the top to a range of cells (1 = C00, e.g.
  `1:10` or `5:20`; [] = all). The cells outside the range go to a second
  figure, "Unlikely to be cells", with their traces and outlines in colour
  and the selected cells' outlines in black.
  The main figure is saved as `<traces>_cellmap_traces.tif` (300 dpi) and
  `.svg` in the current folder (`saveFigure`).
- `select_cells_gui.m`: opens at the end of the parent script
  (`openCellSelector`), or run `select_cells_gui` in a recording folder to
  reopen it from the saved `*_hekaAligned.mat`. Left: the cell map; click an
  ROI to select or deselect it, mouse wheel zooms, drag pans. The Black /
  White sliders under the map set its contrast (Reset contrast goes back),
  and "Hide all ROIs" shows the map without outlines or labels; clicking
  still selects cells. Right, top: the
  cell traces, 10 at a time, with a scroll bar (click a trace or its name to
  select it). Right, bottom: pupil, running, heart rate and laser pulses
  (trains coloured keep / misfire / reject) on the same time axis. Each
  selected cell gets its own colour on the map and in the traces, as in the
  results viewer of
  [OptoCardioInscopixCellFinder](https://github.com/BurdakovNeuroBiolLab/OptoCardioInscopixCellFinder).
  "Finish and save..." writes `<name>.csv` (time + the selected cells'
  traces, with status and colour header rows), `<name>.mat` (the selected
  traces, names, colours and centroids with pupil, running, heart rate, HRV,
  laser decisions and the laser train table) and `<name>_figure.tif` / `.svg`
  (map with the selected ROIs, their traces and the four panels). The GUI
  stays open after saving; close it when you are done.
- `plot_cellmap_and_traces.m`: plots the cell map with colour-coded,
  labelled ROIs (left) next to the stacked traces in matching colours (right).
- `Extract_HekaData_GRIN.m`: loads the HEKA sweeps, concatenates
  channels (with a continuous time column in ms), binarises digital channels
  and crops to the period where both the GRIN and camera sync are high
  (`extractedMatGRINcrop`). Can also be run on its own.
- `pupilCircleFit.m`: circle fit to the DeepLabCut pupil points per
  video frame, with blink / poor-fit / outlier removal.
- `alignPupilToHeka.m`: the Cam Synch period (first rise to last fall)
  covers the whole pupil CSV; video frames are spread evenly over it and each
  HEKA sample takes the diameter of the frame it falls in.
