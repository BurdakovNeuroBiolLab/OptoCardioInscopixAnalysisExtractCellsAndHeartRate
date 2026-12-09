%% A_Parent_Align_Heka_Pupil_Inscopix
% Parent script: loads the pupil video data, the Inscopix cell traces and the
% HEKA recording from the MATLAB current folder, puts the pupil on the HEKA
% time base, then downsamples extractedMatGRINcrop so it has one row per
% cell-trace frame.
%
% Steps
%   1. pupilCircleFit.m           -> pupil diameter per video frame
%   2. plot_cellmap_and_traces.m  -> t (s), data, cell map outlines (its
%                                    figure only if showCellMapFigure)
%   3. Extract_HekaData_GRIN.m    -> extractedMatGRINcrop (2.5 ms)
%   4. alignPupilToHeka.m         -> pupil added as column 8, using
%                                    the Cam Synch high period
%   5. Bin the HEKA samples into the cell-trace frames
%   6. Heart rate and HRV from the ECG (hrMethod 'nikMattia' or 'claude';
%      continuous_hrv_mouse.m)
%   6b. Laser pulse trains labelled keep / misfire / reject by the ECG burst
%      model (classifyECGBursts.m, ECGBurstModel.mat), with the opto / ctrl rule
%   7. If showCellMapFigure: running, heart rate, RMSSD, laser and pupil
%      added under the traces in the plot_cellmap_and_traces figure
%
% The current folder must contain exactly one of each:
%   *zoompup*.csv (DeepLabCut pupil), *celltrace.csv, *celltrace-props.csv,
%   *cellmap.tif, and the HEKA export *L.mat. Files starting with ._ are ignored.
%
% Output (in the workspace, and saved to <traces name>_hekaAligned.mat)
%   hekaDS        (nFrames x 8), same columns as extractedMatGRINcrop except
%                 column 1 is the cell-trace time (s):
%                 1 time (s)  2 ECG  3 run  4 Laser  5 piezo  6 GRIN  7 Cam
%                 8 pupil diameter (px)
%   hekaDSTitles  column names
%   runDS         running, encoder ticks per second, per frame
%   hrDS          heart rate (bpm) per frame: beat-to-beat for hrMethod
%                 'claude', windowed for 'nikMattia'
%   hrvDS         windowed HRV per frame (struct): HR (bpm), RMSSD (ms), CVSD,
%                 CV_IBI, HRV_resid, nIBI
%   hrvMetrics    continuous_hrv_mouse output (window centres in HEKA s)
%   alpha1Whole   DFA alpha1 over all valid IBIs of the crop
%   rT            R-peak times (HEKA s)
%   laserDS       fraction of each frame the laser was on
%   laserDecisionDS  per frame: 1 keep, 2 misfire, 0 reject during a laser
%                 pulse train, NaN outside the trains
%   burstTable    one row per laser pulse train: block, train, onsetTraceS
%                 (cell-trace time), onsetHekaS, durationS, modelLabel,
%                 decision (after the ctrl rule), confidence, needsReview, reason
%   laserTreatment  'opto' or 'ctrl'
%   pupilDS       pupil diameter (px), per frame
%   t, traceNames, data   cell traces as read by plot_cellmap_and_traces
%
% Alignment
%   The GRIN synch channel is high for the whole Inscopix recording, so its
%   rising edge is the first trace frame and its falling edge the end of the
%   last frame. The trace frames are spread evenly over that period
%   (stretched slightly if the HEKA and Inscopix clocks disagree), and each
%   frame takes the HEKA samples that fall inside it. extractedMatGRINcrop
%   also requires the camera sync, so if the camera started late or stopped
%   early, frames outside the crop are NaN.

clear; clc;

%% ---------------- Settings ----------------
nCellsToShow = [];    % cells shown as traces in the final graph, by position in
                      % the props file (1 = C00), e.g. 1:10 or 5:20; [] = all.
                      % The other cells go to a second figure, "Unlikely to be
                      % cells" (their traces in colour, these cells black on the map).
durationTol = 0.02;   % warn if GRIN-high time and trace length differ by more
saveAligned = true;   % save hekaDS etc. to a .mat file in the current folder
showCellMapFigure = false;  % true = also draw the static cell map + traces
                            % figure (with the HEKA/pupil panels) and the
                            % "Unlikely to be cells" figure; the cell
                            % selection GUI shows the same and more
saveFigure  = true;   % if showCellMapFigure: save that figure as .tif and .svg
                      % in the current folder
figureDpi   = 300;    % resolution of the .tif
openCellSelector = true;  % open select_cells_gui at the end to pick cells and
                          % save them with pupil, running, heart rate and laser

% Heart rate method
%   'nikMattia' : band-pass + findpeaks, no beat rejection; HR is the
%                 windowed HR from continuous_hrv_mouse (as in
%                 preprocessMultipleMice_2). Needs the Signal Processing Toolbox.
%   'claude'    : R peaks above a threshold, refined to sub-sample timing,
%                 missed / extra beats removed; HR is beat-to-beat.
hrMethod    = 'nikMattia';
showHRCheck = false;       % true = extra figure with the detected R peaks
hrRange     = [250 900];   % bpm; plausible mouse heart rate (both methods: sets
                           % the IBI range for 'claude' and the laser model input)

% 'claude' settings (defaults for mouse)
hrThreshFrac  = 0.5;       % R-peak threshold as a fraction of the ECG 99.5th percentile
hrBaselineWin = 0.05;      % s, moving-mean window removed from the ECG
hrvWindowSec  = 10;        % s, sliding window for HRV (continuous_hrv_mouse)
hrvStepSec    = 0.25;      % s, step between HRV windows
ibiRelTol     = 0.3;       % drop IBIs > 30% away from the running median (missed /
                           % extra beats), for both HR and HRV

% 'nikMattia' settings (as in preprocessMultipleMice_2)
nmEcgBand         = [8 30];  % Hz, band-pass
nmMinProm         = 0.15;    % findpeaks MinPeakProminence (ECG units - check
                             % this suits the HEKA ECG scale)
nmMaxWidth        = 0.15;    % s, findpeaks MaxPeakWidth
nmMinPeakDistance = 0.05;    % s, findpeaks MinPeakDistance (refractory period)
nmInvertECG       = false;   % true = flip the ECG before peak detection
nmHrvWindowSec    = 3;       % s, sliding window for HR / HRV
nmHrvStepSec      = 0.25;    % s, step between windows

% Laser pulse trains: keep / misfire / reject with the ECG burst model
% (ECGBurstModel.mat, from OptoCardioPhotometryAnalysis). Needs the
% Statistics and Machine Learning and Signal Processing Toolboxes.
classifyLaser  = true;       % false = skip the laser-train classification
treatment      = '';         % 'opto', 'ctrl', or '' = from the HEKA *L.mat file
                             % name: 'ctrl' in the name -> ctrl, otherwise opto
burstModelFile = '';         % '' = ECGBurstModel.mat in this repository
blockGapSec    = 5;          % s, laser off for longer than this starts a new block
burstGapSec    = 0.3;        % s, a longer gap between pulses ends a train
preBlockSec    = 10;         % s of ECG before each block given to the model
postBlockSec   = 10;         % s of ECG after each block given to the model
trainWindowSec = 5;          % s shown either side of each train in the check figure
decisionNames  = {'keep', 'misfire', 'reject'};
decisionCodes  = [1 2 0];    % codes in laserDecisionDS / laserDecisionCrop
decisionColour = {[0 0.8 0], [1 0.6 0], [1 0.2 0.2]};

% How each HEKA column is combined within one trace frame:
%   'mean' = average (analogue; binary channels give the fraction of time high)
%   'sum'  = total (run edge events -> encoder ticks per frame)
%   'max'  = 1 if high at any point in the frame
alignMethod = {'time', 'mean', 'sum', 'mean', 'mean', 'mean', 'mean', 'mean'};
%              time    ECG     run    Laser   piezo   GRIN    Cam     pupil

%% ---------------- Put the child scripts on the path ----------------
alignRepoDir = fileparts(mfilename('fullpath'));
if ~isempty(alignRepoDir)
    addpath(alignRepoDir);
end
childScripts = {'pupilCircleFit', 'plot_cellmap_and_traces', ...
                'Extract_HekaData_GRIN', 'alignPupilToHeka', ...
                'continuous_hrv_mouse', 'dfa_alpha1_local', 'flag_bad_ibi'};
if openCellSelector
    childScripts = [childScripts, {'select_cells_gui'}];
end
if classifyLaser
    childScripts = [childScripts, {'classifyECGBursts', 'extractBurstFeatures', ...
                                   'decideBurstLabel'}];
end
for scriptLoop = 1:numel(childScripts)
    if isempty(which(childScripts{scriptLoop}))
        error(['Cannot find %s.m. Keep all this repository''s .m files in one ' ...
               'folder on the MATLAB path.'], childScripts{scriptLoop});
    end
end

% ECG burst model for the laser trains
if classifyLaser
    if isempty(burstModelFile)
        burstModelFile = fullfile(alignRepoDir, 'ECGBurstModel.mat');
        if ~isfile(burstModelFile)
            burstModelFile = which('ECGBurstModel.mat');
        end
    end
    if isempty(burstModelFile) || ~isfile(burstModelFile)
        error(['ECGBurstModel.mat not found. Keep it in this repository''s folder, ' ...
               'set burstModelFile, or set classifyLaser = false.']);
    end
    loadedModel = load(burstModelFile, 'model');
    burstModel  = loadedModel.model;
    fprintf('Loaded the ECG burst model from %s\n', burstModelFile);
end

pupilFiles = dir('*zoompup*.csv');
pupilFiles = pupilFiles(~startsWith({pupilFiles.name}, '._') & ...
                        ~endsWith({pupilFiles.name}, '_circlefit.csv'));
if isempty(pupilFiles)
    error('No pupil CSV (*zoompup*.csv) found in:\n  %s', pwd);
elseif numel(pupilFiles) > 1
    error('Found %d pupil CSVs (*zoompup*.csv) in:\n  %s\nKeep only one of:\n  %s', ...
          numel(pupilFiles), pwd, strjoin({pupilFiles.name}, sprintf('\n  ')));
end

hekaFiles = dir('*L.mat');
hekaFiles = hekaFiles(~startsWith({hekaFiles.name}, '._'));
if isempty(hekaFiles)
    error('No HEKA export (*L.mat) found in:\n  %s', pwd);
elseif numel(hekaFiles) > 1
    error('Found %d HEKA exports (*L.mat) in:\n  %s\nKeep only one of:\n  %s', ...
          numel(hekaFiles), pwd, strjoin({hekaFiles.name}, sprintf('\n  ')));
end

keepWorkspace = true;          % stops the child scripts clearing our settings

%% ---------------- 1. Pupil ----------------
% Runs first: it uses variable names (data, t, ...) that the cell-trace
% script reuses, so the results are copied to pupil* names straight away.
pupilCircleFit;                % defines diameter (cleaned, px), fname
pupilDiameter = diameter;
pupilFile     = fname;

%% ---------------- 2. Cell traces + map ----------------
plot_cellmap_and_traces;       % defines t, data, traceNames, tf, ...

%% ---------------- 3. HEKA ----------------
Extract_HekaData_GRIN;       % defines extractedMatGRIN(crop), grin/camRise/Fall, fileName
if ~exist('extractedMatGRINcrop', 'var')
    error('Extract_HekaData_GRIN did not produce extractedMatGRINcrop (no *L.mat in %s?).', pwd);
end
fprintf('HEKA file: %s\n', fileName);

%% ---------------- 4. Pupil onto the HEKA time base ----------------
alignPupilToHeka;              % adds column 8 'pupil diameter'

%% ---------------- 5. Align and downsample ----------------
% HEKA time (s) of the GRIN-high period in the uncropped data, from the
% rise/fall indices found by Extract_HekaData_GRIN
hekaMs    = extractedMatGRIN(:, 1);
hekaDtMs  = median(diff(hekaMs));
grinOnS   = hekaMs(grinRise) / 1000;
grinOffS  = (hekaMs(grinFall) + hekaDtMs) / 1000;   % end of last high sample
grinDur   = grinOffS - grinOnS;

nFrames   = numel(t);
dtFrame   = median(diff(t));
traceDur  = (t(end) - t(1)) + dtFrame;
stretch   = grinDur / traceDur;

fprintf('GRIN synch high: %.2f s; cell traces: %d frames, %.2f s (stretch %.4f)\n', ...
        grinDur, nFrames, traceDur, stretch);
if abs(stretch - 1) > durationTol
    warning(['GRIN synch (%.2f s) and cell traces (%.2f s) differ by %.1f%%. ' ...
             'Check that the traces and the HEKA file are from the same recording.'], ...
            grinDur, traceDur, 100 * abs(stretch - 1));
end

% Frame start times in HEKA seconds, plus the end of the last frame
binStart = grinOnS + (t(:) - t(1)) * stretch;
binEnd   = grinOffS;
hekaT    = extractedMatGRINcrop(:, 1) / 1000;          % crop samples, HEKA s

% Frame j collects the HEKA samples in [binStart(j), binStart(j+1))
binIdx = discretize(hekaT, [binStart(:); binEnd]);
nCols  = size(extractedMatGRINcrop, 2);
hekaDS = nan(nFrames, nCols);
hekaDS(:, 1) = t(:);
for c = 2:nCols
    x  = extractedMatGRINcrop(:, c);
    ok = ~isnan(binIdx) & ~isnan(x);
    n  = accumarray(binIdx(ok), 1, [nFrames 1]);
    switch alignMethod{c}
        case 'mean'
            v = accumarray(binIdx(ok), x(ok), [nFrames 1]) ./ n;
        case 'sum'
            v = accumarray(binIdx(ok), x(ok), [nFrames 1]);
        case 'max'
            v = accumarray(binIdx(ok), x(ok), [nFrames 1], @max);
        otherwise
            error('Unknown alignMethod ''%s'' for column %d.', alignMethod{c}, c);
    end
    v(n == 0) = NaN;               % frames with no HEKA samples
    hekaDS(:, c) = v;
end
hekaDSTitles = ['time (s)', outTitles(2:end)];

nEmpty = nnz(isnan(hekaDS(:, 2)));
if nEmpty > 0
    warning(['%d of %d trace frames have no HEKA samples: they fall outside ' ...
             'extractedMatGRINcrop (camera sync shorter than GRIN synch).'], nEmpty, nFrames);
end

%% ---------------- 6. Heart rate and HRV from the ECG ----------------
% R peaks are found in the full-rate ECG of the crop with the method set in
% hrMethod, then heart rate and windowed HRV are sampled at the centre of
% each trace frame.
hekaFs      = 1000 / hekaDtMs;                             % Hz
ecg         = extractedMatGRINcrop(:, strcmp(outTitles, 'ECG'));
nCrop       = numel(hekaT);
ibiRangeSec = sort(60 ./ hrRange);

switch hrMethod
    case 'claude'
        % R peaks above a threshold, refined to sub-sample precision;
        % missed / extra beats removed; HR is beat-to-beat.
        ecgHP = ecg - movmean(ecg, max(3, round(hrBaselineWin * hekaFs)), 'omitnan');
        if abs(localPrctile(ecgHP, 0.1)) > abs(localPrctile(ecgHP, 99.9))
            ecgHP = -ecgHP;                                % R peaks point down
        end
        hrThresh  = hrThreshFrac * localPrctile(ecgHP, 99.5);
        candPeaks = find(ecgHP(2:end-1) > hrThresh & ecgHP(2:end-1) >= ecgHP(1:end-2) & ...
                         ecgHP(2:end-1) > ecgHP(3:end)) + 1;
        % Refractory period: of two peaks closer than 60/maxBpm, keep the larger
        minGap = round(60 / hrRange(2) * hekaFs);
        rIdx = zeros(numel(candPeaks), 1);
        nR   = 0;
        for peakLoop = 1:numel(candPeaks)
            if nR > 0 && candPeaks(peakLoop) - rIdx(nR) < minGap
                if ecgHP(candPeaks(peakLoop)) > ecgHP(rIdx(nR))
                    rIdx(nR) = candPeaks(peakLoop);
                end
            else
                nR = nR + 1;
                rIdx(nR) = candPeaks(peakLoop);
            end
        end
        rIdx = rIdx(1:nR);
        % Parabolic interpolation through each peak and its two neighbours: the
        % peak time is only known to +/- half a sample (1.25 ms at 400 Hz), which
        % would otherwise add several bpm of jitter to beat-to-beat HR and a
        % floor of ~1.8 ms to RMSSD.
        pkShift   = zeros(nR, 1);
        innerPeak = rIdx > 1 & rIdx < numel(ecgHP);
        ecgBefore = ecgHP(rIdx(innerPeak) - 1);
        ecgPeak   = ecgHP(rIdx(innerPeak));
        ecgAfter  = ecgHP(rIdx(innerPeak) + 1);
        peakShift = 0.5 * (ecgBefore - ecgAfter) ./ (ecgBefore - 2 * ecgPeak + ecgAfter);
        peakShift(~isfinite(peakShift)) = 0;
        pkShift(innerPeak) = max(-0.5, min(0.5, peakShift));
        rT     = hekaT(rIdx) + pkShift / hekaFs;               % HEKA s
        beatT  = (rT(1:end-1) + rT(2:end)) / 2;                % HEKA s
        beatHR = 60 ./ diff(rT);                               % bpm
        okHR   = ~flag_bad_ibi(diff(rT), ibiRangeSec, ibiRelTol, 21);

        hrvWinUsed   = hrvWindowSec;
        hrvStepUsed  = hrvStepSec;
        hrvRejectArg = {ibiRangeSec, ibiRelTol};

    case 'nikMattia'
        % Band-pass the ECG, find R peaks with findpeaks, no beat rejection.
        % HR is the windowed HR from continuous_hrv_mouse.
        if nmInvertECG
            ecg = -ecg;
        end
        ecgHP = bandpass(ecg, nmEcgBand, hekaFs);
        [~, peakLocsSec] = findpeaks(ecgHP, hekaFs, 'MaxPeakWidth', nmMaxWidth, ...
            'MinPeakProminence', nmMinProm, 'MinPeakDistance', nmMinPeakDistance);
        peakLocsSec = peakLocsSec(:);
        rIdx     = round(peakLocsSec * hekaFs) + 1;            % sample in the crop
        nR       = numel(rIdx);
        hrThresh = NaN;                                        % no fixed threshold
        rT       = hekaT(1) + peakLocsSec;                     % HEKA s
        beatT    = (rT(1:end-1) + rT(2:end)) / 2;              % HEKA s
        beatHR   = 60 ./ diff(rT);                             % bpm
        okHR     = true(size(beatHR));                         % no beat rejection

        hrvWinUsed   = nmHrvWindowSec;
        hrvStepUsed  = nmHrvStepSec;
        hrvRejectArg = {};

    otherwise
        error('Unknown hrMethod ''%s''. Use ''claude'' or ''nikMattia''.', hrMethod);
end

frameEnd = [binStart(2:end); binEnd];
frameMid = (binStart + frameEnd) / 2;
outsideCrop = isnan(hekaDS(:, 2));

% Windowed HRV, per trace frame
hrvFields  = {'HR', 'RMSSD', 'CVSD', 'CV_IBI', 'HRV_resid', 'nIBI'};
hrvDS      = struct();
for fieldLoop = 1:numel(hrvFields)
    hrvDS.(hrvFields{fieldLoop}) = nan(nFrames, 1);
end
hrvMetrics = struct();
if nR >= 3 && rT(end) - rT(1) > hrvWinUsed
    hrvMetrics = continuous_hrv_mouse(rT, hrvWinUsed, hrvStepUsed, hrvRejectArg{:});
    for fieldLoop = 1:numel(hrvFields)
        frameValues = interp1(hrvMetrics.t, hrvMetrics.(hrvFields{fieldLoop}), ...
                              frameMid, 'linear', NaN);
        frameValues(outsideCrop) = NaN;
        hrvDS.(hrvFields{fieldLoop}) = frameValues;
    end
    hrvDS.RMSSD = 1000 * hrvDS.RMSSD;                      % s -> ms
else
    warning('Recording shorter than the HRV window (%g s); HRV not computed.', hrvWinUsed);
end

% Heart rate per trace frame (hrDS) and per crop sample (hrCrop, used by
% the laser-train model). 'claude': beat-to-beat; 'nikMattia': windowed.
if strcmp(hrMethod, 'claude')
    if nnz(okHR) >= 2
        hrDS   = interp1(beatT(okHR), beatHR(okHR), frameMid, 'linear', NaN);
        hrCrop = interp1(beatT(okHR), beatHR(okHR), hekaT, 'linear', NaN);
    else
        hrDS   = nan(nFrames, 1);
        hrCrop = nan(nCrop, 1);
        warning('Fewer than 2 heart beats detected; check hrThreshFrac / hrRange.');
    end
else
    hrDS = hrvDS.HR;
    if isfield(hrvMetrics, 'HR')
        hrCrop = interp1(hrvMetrics.t, hrvMetrics.HR, hekaT, 'linear', NaN);
    else
        hrCrop = nan(nCrop, 1);
    end
end
hrDS(outsideCrop) = NaN;
fprintf('Heart rate (%s): %d R peaks, median %.0f bpm (%d IBIs dropped)\n', ...
        hrMethod, nR, median(beatHR(okHR)), nnz(~okHR));

% DFA alpha1 once over the whole crop (too few beats per window to be
% reliable). Uses the valid IBIs only, joined across rejected ones.
ibiValid    = diff(rT);
ibiValid    = ibiValid(okHR);
alpha1Whole = dfa_alpha1_local(ibiValid);
fprintf('HRV: %g s windows, median RMSSD %.2f ms; DFA alpha1 (whole crop) %.2f\n', ...
        hrvWinUsed, median(hrvDS.RMSSD, 'omitnan'), alpha1Whole);

%% ---------------- 6b. Laser pulse trains: keep / misfire / reject ----------
% Same steps as C_Align_Laser_Blocks + A_Batch_Laser_Blocks in
% OptoCardioPhotometryAnalysis: find the laser blocks and the pulse trains
% in each, cut the raw ECG, laser and HR around every block, and let the
% ECG burst model (classifyECGBursts) label every train. On ctrl days a
% model 'misfire' counts as keep and a model 'keep' (likely a laser
% artefact) as reject.
burstTable        = table();
laserDecisionCrop = nan(nCrop, 1);   % per crop sample: 1 keep, 2 misfire, 0 reject
laserDecisionDS   = nan(nFrames, 1); % per trace frame, same codes
laserTreatment    = '';
if classifyLaser
    sampleSec = hekaDtMs / 1000;

    % Opto or ctrl: from the setting, else the HEKA *L.mat file name
    laserTreatment = treatment;
    if isempty(laserTreatment)
        % 'ctrl' in the file name -> ctrl; any other *L.mat (e.g. t45L.mat) -> opto
        if contains(lower(fileName), 'ctrl')
            laserTreatment = 'ctrl';
        else
            laserTreatment = 'opto';
        end
        fprintf('Laser treatment from %s: %s\n', fileName, laserTreatment);
    end
    if ~ismember(laserTreatment, {'opto', 'ctrl'})
        error('Unknown treatment ''%s''. Use ''opto'' or ''ctrl''.', laserTreatment);
    end

    % Laser pulses in the crop
    laserCrop  = extractedMatGRINcrop(:, strcmp(outTitles, 'Laser'));
    laserEdges = diff(laserCrop);
    pulseRise  = find(laserEdges == 1) + 1;         % first high sample of each pulse
    pulseFall  = find(laserEdges == -1);            % last high sample of each pulse
    if ~isempty(pulseRise)
        pulseFall = pulseFall(pulseFall >= pulseRise(1));
        if numel(pulseFall) < numel(pulseRise)      % laser still on at the end
            pulseFall(end + 1) = nCrop;
        end
        pulseFall = pulseFall(1:numel(pulseRise));
    end

    if isempty(pulseRise)
        warning('No laser pulses in the crop; trains not classified.');
    else
        % Blocks: laser off for longer than blockGapSec starts a new block
        pulseGapSec = (pulseRise(2:end) - pulseFall(1:end-1)) * sampleSec;
        newBlock    = [true; pulseGapSec > blockGapSec];
        lastOfBlock = [newBlock(2:end); true];
        blockOnIdx  = pulseRise(newBlock);
        blockOffIdx = pulseFall(lastOfBlock);
        nBlocks     = numel(blockOnIdx);
        blockDurS   = (blockOffIdx - blockOnIdx + 1) * sampleSec;

        % Trains: a gap between pulses longer than burstGapSec starts a new train
        blockFirstPulse  = find(newBlock);
        blockLastPulse   = find(lastOfBlock);
        blockBurstOnsetS = cell(nBlocks, 1);
        burstStartIdx    = cell(nBlocks, 1);
        burstEndIdx      = cell(nBlocks, 1);
        for blockLoop = 1:nBlocks
            pulseNums  = blockFirstPulse(blockLoop):blockLastPulse(blockLoop);
            burstStart = [true; pulseGapSec(pulseNums(1:end-1)) > burstGapSec];
            burstEnd   = [burstStart(2:end); true];
            burstStartIdx{blockLoop} = pulseRise(pulseNums(burstStart));
            burstEndIdx{blockLoop}   = pulseFall(pulseNums(burstEnd));
            blockBurstOnsetS{blockLoop} = ...
                (burstStartIdx{blockLoop}(:) - blockOnIdx(blockLoop)) * sampleSec;
        end
        fprintf('Laser (%s): %d pulses, %d blocks, trains per block %s\n', ...
                laserTreatment, numel(pulseRise), nBlocks, ...
                mat2str(cellfun(@numel, blockBurstOnsetS)'));

        % Cut raw ECG, laser and HR around every block (NaN outside the crop)
        preSamples  = round(preBlockSec / sampleSec);
        postSamples = round((max(blockDurS) + postBlockSec) / sampleSec);
        winOffsets  = -preSamples:postSamples;
        blockTimeS  = winOffsets * sampleSec;
        blockSignals = struct('ecg', extractedMatGRINcrop(:, strcmp(outTitles, 'ECG')), ...
                              'laser', laserCrop, 'HR', hrCrop);
        signalNames = fieldnames(blockSignals);
        blockMats   = struct();
        for signalLoop = 1:numel(signalNames)
            fullTrace = blockSignals.(signalNames{signalLoop});
            cutMat    = nan(nBlocks, numel(winOffsets));
            for blockLoop = 1:nBlocks
                winIdx  = blockOnIdx(blockLoop) + winOffsets;
                inRange = winIdx >= 1 & winIdx <= nCrop;
                cutMat(blockLoop, inRange) = fullTrace(winIdx(inRange));
            end
            blockMats.(signalNames{signalLoop}) = cutMat;
        end

        % Same table layout as ECGRejectMat, which the model was trained on
        [~, hekaBase] = fileparts(fileName);
        dayTable = table(repmat({hekaBase}, nBlocks, 1), repmat({hekaBase}, nBlocks, 1), ...
            repmat({laserTreatment}, nBlocks, 1), (1:nBlocks)', blockBurstOnsetS, ...
            blockMats.ecg, blockMats.laser, blockMats.HR, ...
            'VariableNames', {'mouse', 'day', 'treatment', 'block', 'burstOnsetS', ...
                              'ecg', 'laser', 'HR'});
        modelInput  = struct('ECGRejectMat', dayTable, 'ECGRejectTimeS', blockTimeS);
        modelLabels = classifyECGBursts(modelInput, burstModel, '');

        % One row per train: model label and the decision for this recording
        nTrains     = sum(cellfun(@numel, blockBurstOnsetS));
        trainRow    = 0;
        blockCol    = zeros(nTrains, 1);    trainCol    = zeros(nTrains, 1);
        onsetHekaS  = zeros(nTrains, 1);    onsetTraceS = zeros(nTrains, 1);
        durationS   = zeros(nTrains, 1);
        modelLabel  = strings(nTrains, 1);  decision    = strings(nTrains, 1);
        confidence  = nan(nTrains, 1);      needsReview = false(nTrains, 1);
        reason      = strings(nTrains, 1);
        trainStartIdx = zeros(nTrains, 1);  trainEndIdx = zeros(nTrains, 1);
        for blockLoop = 1:nBlocks
            for trainLoop = 1:numel(blockBurstOnsetS{blockLoop})
                trainRow = trainRow + 1;
                startIdx = burstStartIdx{blockLoop}(trainLoop);
                endIdx   = burstEndIdx{blockLoop}(trainLoop);
                trainStartIdx(trainRow) = startIdx;
                trainEndIdx(trainRow)   = endIdx;
                blockCol(trainRow)    = blockLoop;
                trainCol(trainRow)    = trainLoop;
                onsetHekaS(trainRow)  = hekaT(startIdx);
                onsetTraceS(trainRow) = t(1) + (hekaT(startIdx) - grinOnS) / stretch;
                durationS(trainRow)   = (endIdx - startIdx + 1) * sampleSec;

                labelRow = find(modelLabels.block == blockLoop & ...
                                modelLabels.burst == trainLoop, 1);
                if isempty(labelRow)
                    modelLabel(trainRow) = "reject";
                    reason(trainRow)     = "train not classified by the model";
                else
                    modelLabel(trainRow)  = string(modelLabels.predLabel(labelRow));
                    confidence(trainRow)  = modelLabels.confidence(labelRow);
                    needsReview(trainRow) = modelLabels.needsReview(labelRow);
                    reason(trainRow)      = modelLabels.reason(labelRow);
                end

                % ctrl: misfire -> keep, keep (likely artefact) -> reject
                decision(trainRow) = modelLabel(trainRow);
                if strcmp(laserTreatment, 'ctrl') && modelLabel(trainRow) == "misfire"
                    decision(trainRow) = "keep";
                    reason(trainRow)   = "ctrl day, misfire counted as keep: " + reason(trainRow);
                elseif strcmp(laserTreatment, 'ctrl') && modelLabel(trainRow) == "keep"
                    decision(trainRow) = "reject";
                    reason(trainRow)   = "ctrl day, laser-locked ECG change (likely " + ...
                                         "artefact) rejected: " + reason(trainRow);
                end

                switch decision(trainRow)
                    case "keep",    decisionCode = 1;
                    case "misfire", decisionCode = 2;
                    otherwise,      decisionCode = 0;
                end
                laserDecisionCrop(startIdx:endIdx) = decisionCode;
            end
        end
        burstTable = table(blockCol, trainCol, onsetTraceS, onsetHekaS, durationS, ...
            modelLabel, decision, confidence, needsReview, reason, 'VariableNames', ...
            {'block', 'train', 'onsetTraceS', 'onsetHekaS', 'durationS', 'modelLabel', ...
             'decision', 'confidence', 'needsReview', 'reason'});
        fprintf('Trains: %d keep, %d misfire, %d reject (%d flagged for review)\n', ...
                sum(decision == "keep"), sum(decision == "misfire"), ...
                sum(decision == "reject"), sum(needsReview));

        % Per trace frame: the most common decision of the train samples in it
        inTrain = ~isnan(binIdx) & ~isnan(laserDecisionCrop);
        if any(inTrain)
            laserDecisionDS = accumarray(binIdx(inTrain), laserDecisionCrop(inTrain), ...
                                         [nFrames 1], @mode, NaN);
        end

        % Check figures: one per block, ECG panel on top and HR panel below,
        % from trainWindowSec before its first train to trainWindowSec after
        % its last. Every train is drawn in its decision
        % colour and labelled T1, T2, ...; laser pulses shaded blue. All
        % panels share the same ECG / HR y axes.
        ecgCrop       = extractedMatGRINcrop(:, strcmp(outTitles, 'ECG'));
        windowSamples = round(trainWindowSec / sampleSec);
        decisionText  = cellstr(decision);
        rowTraces     = {ecgCrop, hrCrop};
        rowNames      = {'ECG', 'HR (bpm)'};
        nRowTypes     = numel(rowTraces);
        blockWinIdx   = cell(nBlocks, 1);
        for blockLoop = 1:nBlocks
            blockTrains = find(blockCol == blockLoop);
            blockWinIdx{blockLoop} = ...
                (max(1, min(trainStartIdx(blockTrains)) - windowSamples) : ...
                 min(nCrop, max(trainEndIdx(blockTrains)) + windowSamples))';
        end
        % Common y limits over every block window
        allWinIdx = unique(vertcat(blockWinIdx{:}));
        rowLims   = zeros(nRowTypes, 2);
        for rowLoop = 1:nRowTypes
            rowValues = rowTraces{rowLoop}(allWinIdx);
            rowLims(rowLoop, :) = [min(rowValues) max(rowValues)];
            if ~all(isfinite(rowLims(rowLoop, :)))
                rowLims(rowLoop, :) = [-1 1];
            elseif diff(rowLims(rowLoop, :)) == 0
                rowLims(rowLoop, :) = rowLims(rowLoop, 1) + [-1 1];
            end
        end
        for blockLoop = 1:nBlocks
            figure('Name', sprintf('Laser block %d (%s)', blockLoop, laserTreatment), ...
                   'Position', [30 + 25 * (blockLoop - 1), 500 - 25 * (blockLoop - 1), 1400, 400]);
            trainLayout = tiledlayout(nRowTypes, 1, ...
                                      'TileSpacing', 'compact', 'Padding', 'compact');
            title(trainLayout, sprintf(['Block %d (%s): keep green, misfire orange, ' ...
                  'reject red; %g s either side'], blockLoop, laserTreatment, trainWindowSec))
            xlabel(trainLayout, 'Time from first train (s)')
            winIdx      = blockWinIdx{blockLoop};
            blockTrains = find(blockCol == blockLoop);
            blockStart  = min(trainStartIdx(blockTrains));
            winTime     = (winIdx - blockStart) * sampleSec;   % 0 = first train
            pulseEdges  = diff([false; laserCrop(winIdx) > 0; false]);
            onStarts    = find(pulseEdges == 1);
            onEnds      = find(pulseEdges == -1) - 1;
            for rowLoop = 1:nRowTypes
                nexttile(trainLayout, rowLoop);
                traceWin = rowTraces{rowLoop}(winIdx);
                hold on
                for pulseLoop = 1:numel(onStarts)
                    patch(winTime([onStarts(pulseLoop) onEnds(pulseLoop) ...
                                   onEnds(pulseLoop) onStarts(pulseLoop)]), ...
                          rowLims(rowLoop, [1 1 2 2]), [0.3 0.6 1], 'EdgeColor', 'none', ...
                          'FaceAlpha', 0.25);
                end
                plot(winTime, traceWin, '-', 'Color', [0.45 0.45 0.45])
                for trainLoop = blockTrains(:)'
                    colourIdx = find(strcmp(decisionNames, decisionText{trainLoop}), 1);
                    inTrain   = winIdx >= trainStartIdx(trainLoop) & ...
                                winIdx <= trainEndIdx(trainLoop);
                    trainPart = traceWin;
                    trainPart(~inTrain) = NaN;
                    plot(winTime, trainPart, '-', 'Color', decisionColour{colourIdx}, ...
                         'LineWidth', 1.2)
                    if rowLoop == 1                  % train label above it
                        text(mean(winTime(inTrain)), rowLims(1, 2), ...
                             sprintf('T%d %s', trainCol(trainLoop), decisionText{trainLoop}), ...
                             'Color', decisionColour{colourIdx}, 'FontSize', 8, ...
                             'FontWeight', 'bold', 'HorizontalAlignment', 'center', ...
                             'VerticalAlignment', 'bottom', 'Clipping', 'off');
                    end
                end
                hold off
                xlim(winTime([1 end]))
                ylim(rowLims(rowLoop, :))
                set(gca, 'FontSize', 8)
                ylabel(rowNames{rowLoop})
            end
        end
    end
end

runDS   = hekaDS(:, 3) ./ ((frameEnd - binStart) / stretch); % encoder ticks per s
laserDS = hekaDS(:, 4);                                    % fraction of frame on
pupilDS = hekaDS(:, 8);                                    % pupil diameter (px)

%% ---------------- 7. Add running, HR, RMSSD, laser and pupil to the figure
% Same figure as plot_cellmap_and_traces; the traces panel is shortened and
% five panels on the same time axis are added beneath it.
if showCellMapFigure
    trPos  = get(axTr, 'Position');                % [left bottom width height]
    panelH = 0.05; panelGap = 0.012;
    nBelow = 5;
    belowTop = trPos(2) + nBelow * (panelH + panelGap);
    set(axTr, 'Position', [trPos(1) belowTop trPos(3) trPos(2) + trPos(4) - belowTop]);
    xlabel(axTr, '');
    set(axTr, 'XTickLabel', []);

    belowY    = {runDS, hrDS, hrvDS.RMSSD, laserDS, pupilDS};
    belowName = {'Run (ticks/s)', 'HR (bpm)', 'RMSSD (ms)', 'Laser', 'Pupil (px)'};
    belowCol  = {[0.3 0.8 1], [1 0.35 0.35], [1 0.55 0.8], [0.4 1 0.4], [1 0.8 0.3]};
    laserPanel = 4;
    axBelow   = gobjects(nBelow, 1);
    for p = 1:nBelow
        y0 = belowTop - p * (panelH + panelGap);
        axBelow(p) = axes(fig, 'Position', [trPos(1) y0 trPos(3) panelH]);
        if p == laserPanel
            laserBaseCol = belowCol{p};
            if any(~isnan(laserDecisionDS))
                laserBaseCol = [0.6 0.6 0.6];          % grey, so the decision colours stand out
            end
            stairs(axBelow(p), t, belowY{p}, 'Color', laserBaseCol, 'LineWidth', 1);
            if any(~isnan(laserDecisionDS))
                % Laser trains coloured by decision: keep / misfire / reject
                hold(axBelow(p), 'on');
                for decisionLoop = 1:numel(decisionNames)
                    laserByDecision = belowY{p};
                    laserByDecision(laserDecisionDS ~= decisionCodes(decisionLoop)) = NaN;
                    stairs(axBelow(p), t, laserByDecision, ...
                           'Color', decisionColour{decisionLoop}, 'LineWidth', 1.5);
                end
                hold(axBelow(p), 'off');
            end
            ylim(axBelow(p), [-0.1 1.1]);
        else
            plot(axBelow(p), t, belowY{p}, 'Color', belowCol{p}, 'LineWidth', 1);
        end
        set(axBelow(p), 'Color', 'k', 'XColor', 'w', 'YColor', 'w', 'TickDir', 'out', ...
            'FontSize', 7, 'Box', 'off');
        ylabel(axBelow(p), belowName{p}, 'Color', belowCol{p}, 'FontSize', 8);
        if p < nBelow
            set(axBelow(p), 'XTickLabel', []);
        end
    end
    xlabel(axBelow(end), 'Time (s)', 'Color', 'w');
    linkaxes([axTr; axBelow], 'x');
    xlim(axTr, [t(1) t(end)]);
end

%% ---------------- Optional: ECG peak check ----------------
if showHRCheck
    figure('Name', 'ECG R-peak detection', 'Position', [100 100 1200 400]);
    plot(hekaT - grinOnS, ecgHP, 'k'); hold on
    plot(rT - grinOnS, ecgHP(rIdx), 'r.', 'MarkerSize', 10);
    if ~isnan(hrThresh), yline(hrThresh, 'b--'); end
    hold off
    xlabel('Time from GRIN start (s)'); ylabel(sprintf('ECG (%s filtered)', hrMethod));
end

%% ---------------- Save data and figure ----------------
% Cell map and ROI outlines from plot_cellmap_and_traces, for select_cells_gui
% (now, or later from the saved file). The map is stored as uint8 to keep
% the file small.
cellMapData = struct('bg', uint8(round(bg * 255)), 'wy', wy, 'wx', wx, 'owner', owner, ...
    'cxI', cxI, 'cyI', cyI, 'sizeAll', sizeAll, 'imageScale', imageScale, ...
    'traceCol', traceCol, 'cellIdx', okIdx, 'mapFile', mapFile);
cellMapData.names  = cellstr(cellNameAll);
cellMapData.status = cellstr(statusAll);

if saveAligned
    [~, tracesBase] = fileparts(traceFile);
    alignedFile = fullfile(pwd, [tracesBase '_hekaAligned.mat']);
    hekaFile = fileName;
    save(alignedFile, 'hekaDS', 'hekaDSTitles', 'runDS', 'hrDS', 'laserDS', ...
         'pupilDS', 'hrvDS', 'hrvMetrics', 'alpha1Whole', 'hrMethod', 'hrvWinUsed', ...
         'burstTable', 'laserDecisionDS', 'laserTreatment', ...
         'decisionNames', 'decisionCodes', 'decisionColour', 'cellMapData', ...
         't', 'data', 'traceNames', 'binStart', 'stretch', ...
         'alignMethod', 'rT', 'pupilHekaT', 'hekaFile', 'traceFile', 'pupilFile');
    fprintf('Saved %s\n', alignedFile);
end

if saveFigure && showCellMapFigure
    [~, tracesBase] = fileparts(traceFile);
    figBase = fullfile(pwd, [tracesBase '_cellmap_traces']);
    set(fig, 'InvertHardcopy', 'off', 'PaperPositionMode', 'auto');  % keep black background
    print(fig, [figBase '.tif'], '-dtiff', sprintf('-r%d', figureDpi));
    set(fig, 'Renderer', 'painters');      % vector lines and text in the .svg
    print(fig, [figBase '.svg'], '-dsvg');
    fprintf('Saved %s.tif and .svg\n', figBase);
end

%% ---------------- Cell selection GUI ----------------
if openCellSelector
    guiInput = struct('cellMapData', cellMapData, 't', t, 'data', data, ...
        'traceFile', traceFile, 'hekaFile', fileName, 'pupilDS', pupilDS, ...
        'runDS', runDS, 'hrDS', hrDS, 'hrvDS', hrvDS, 'laserDS', laserDS, ...
        'laserDecisionDS', laserDecisionDS, 'hrMethod', hrMethod, ...
        'laserTreatment', laserTreatment, 'decisionCodes', decisionCodes);
    guiInput.burstTable     = burstTable;
    guiInput.decisionNames  = decisionNames;
    guiInput.decisionColour = decisionColour;
    select_cells_gui(guiInput);
end

%% ---------------- Helper ----------------
function v = localPrctile(x, p)
% Percentile without the Statistics Toolbox
x = sort(x(~isnan(x(:))));
if isempty(x), v = 0; return; end
v = x(max(1, min(numel(x), round(p / 100 * numel(x)))));
end
