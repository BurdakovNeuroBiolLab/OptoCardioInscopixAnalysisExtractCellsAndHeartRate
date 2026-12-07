%% Extract_HekaData_GRIN
% Loads HEKA-exported sweeps (*L.mat), concatenates them per channel,
% binarises the digital channels, turns the run channel into edge events,
% and crops everything to the period where both the GRIN and camera sync
% signals are running.
%
% Run on its own, or from A_Parent_Align_Heka_Pupil_Inscopix, which then
% does the heart rate, HRV and laser-train classification.
%
% Outputs (photometry channels are dropped):
%   extractedMatGRIN     (nSamples x 7)
%   extractedMatGRINcrop (cropped to the GRIN/camera overlap)
%   Columns: 1 time (ms, continuous)   5 piezo (raw)
%            2 ECG (raw)               6 GRIN synch (binarised)
%            3 run (edge events)       7 Cam Synch (binarised)
%            4 Laser (binarised)
%   outTitles            column names
%   grinRise, grinFall, camRise, camFall   sync on/off samples (uncropped)
%   cropStart, cropEnd   first and last sample of the crop (uncropped)
%   fileName             the HEKA file
% Channel 9 of the export is not used.
% Last updated 07.12.2026

%% Settings
nChannels = 9;         % channels per sweep in the HEKA export

cutTheFront    = 0;    % 1 = drop the first cutTheFrontVal samples
cutTheFrontVal = 5000;

sampleInterval = 2.5;  % ms, expected HEKA sample interval. Used to tell
                       % whether the export's timestamps are in s or ms.

limitLength = 0;       % 1 = keep only the first superLength samples
superLength = 100000;

% Column order of superRigMatMaster (column 1 = timestamps)
rawTitles = {'time', 'ECG', 'run', 'Laser', 'phot1 Raw', 'phot2 Raw', 'piezo', 'GRIN synch', 'Cam Synch'};
colTime      = 1;   % HEKA timestamps (ms)
colECG       = 2;   % raw
colRun       = 3;   % rotary encoder -> edge events
colLaser     = 4;   % binarised
colPhot1     = 5;   % raw, not kept in output
colPhot2     = 6;   % raw, not kept in output
colPiezo     = 7;   % raw
colGRINSynch = 8;   % binarised
colCamSynch  = 9;   % binarised

% superRig columns kept in extractedMatGRIN, in output order
keepCh    = [colTime colECG colRun colLaser colPiezo colGRINSynch colCamSynch];
outTitles = rawTitles(keepCh);
outGRIN   = find(keepCh == colGRINSynch);   % column in extractedMatGRIN
outCam    = find(keepCh == colCamSynch);

%% Find files, skipping macOS '._' resource files
fileNames = dir('*L.mat');
fileNames = fileNames(~startsWith({fileNames.name}, '._'));

filesToProcess = 1;    % change to 1:numel(fileNames) to process every file

for fileLoop = filesToProcess

    fileName = fileNames(fileLoop).name;
    fprintf('Processing file %d: %s\n', fileLoop, fileName);

    %% Load sweeps (column 1 of each = timestamp, 2.5 ms/sample)
    rawCell = struct2cell(load(fileName));

    % Remove the last sweep (one cell per channel) if it is incomplete
    if size(rawCell{end}, 1) ~= size(rawCell{1}, 1)
        rawCell(end-nChannels+1:end) = [];
    end

    %% Concatenate sweeps into one column per channel
    % Timestamps are taken from the first channel of each sweep and made
    % continuous: each sweep starts one sample interval after the last
    % timestamp of the previous sweep.
    timeCol = cellfun(@(sweepData) sweepData(:, 1), rawCell(1:nChannels:end), ...
                      'UniformOutput', false);
    % The export's timestamps can be in s or ms: compare the spacing of the
    % first sweep with sampleInterval, and convert everything to ms.
    nativeDt = median(diff(timeCol{1}));
    if abs(nativeDt * 1000 - sampleInterval) <= 0.1 * sampleInterval
        timeToMs = 1000;
        fprintf('  HEKA timestamps are in s (%.4g s per sample); converted to ms\n', nativeDt);
    elseif abs(nativeDt - sampleInterval) <= 0.1 * sampleInterval
        timeToMs = 1;
        fprintf('  HEKA timestamps are in ms (%.4g ms per sample)\n', nativeDt);
    else
        error(['%s: timestamps are %.4g apart, which is neither %g ms nor %g s. ' ...
               'Check sampleInterval.'], fileName, nativeDt, sampleInterval, sampleInterval / 1000);
    end
    for sweepLoop = 2:numel(timeCol)
        timeCol{sweepLoop} = timeCol{sweepLoop} - timeCol{sweepLoop}(1) ...
                             + timeCol{sweepLoop-1}(end) + nativeDt;
    end
    timeCol = cellfun(@(sweepTimes) sweepTimes * timeToMs, timeCol, 'UniformOutput', false);
    channelCols = cell(1, nChannels);
    for channelLoop = 1:nChannels
        channelCols{channelLoop} = vertcat(rawCell{channelLoop:nChannels:end});
        channelCols{channelLoop} = channelCols{channelLoop}(:, 2:end);
    end
    superRigMatMaster = [vertcat(timeCol{:}) channelCols{:}];

    if limitLength
        superRigMatMaster = superRigMatMaster(1:superLength, :);
    end

    if contains(fileName, 'absLevelCheck') || cutTheFront
        disp('Cutting first section')
        superRigMatMaster(1:cutTheFrontVal, :) = [];
    end

    timeVec = superRigMatMaster(:, colTime);

    %% Figure 1: all raw HEKA traces (time column not plotted)
    figure('Renderer', 'painters', 'Position', [0 350 400 700]);
    for channelLoop = 1:nChannels
        subplot(nChannels, 1, channelLoop);
        plot(timeVec, superRigMatMaster(:, channelLoop + 1), '-k')
    end
    xlabel('Time (ms)')

    %% Process channels (analogue stay raw, digital are binarised)
    processedMat = superRigMatMaster(:, 1:numel(rawTitles));

    % NOTE: the threshold is half the range, not the midpoint between min
    % and max. It only equals the midpoint if the channel's minimum is ~0.
    digitalCh  = [colRun colLaser colGRINSynch colCamSynch];
    rawDigital = superRigMatMaster(:, digitalCh);
    supThresh  = (max(rawDigital) - min(rawDigital)) / 2;
    processedMat(:, digitalCh) = rawDigital > supThresh;

    % Run (rotary encoder): mark every state change
    processedMat(:, colRun) = [abs(diff(processedMat(:, colRun))); NaN];

    % Drop the photometry channels
    extractedMatGRIN = processedMat(:, keepCh);

    %% Crop to the period where both GRIN and camera sync are running
    % Start = whichever signal rises second (first rising edge)
    % End   = whichever signal falls first  (last falling edge)
    [grinRise, grinFall] = syncOnOff(extractedMatGRIN(:, outGRIN), 'GRIN synch');
    [camRise,  camFall]  = syncOnOff(extractedMatGRIN(:, outCam),  'Cam Synch');

    cropStart = max(grinRise, camRise);
    cropEnd   = min(grinFall, camFall);
    if cropStart >= cropEnd
        error('GRIN and camera sync signals do not overlap in %s', fileName);
    end
    fprintf('  Crop: samples %d to %d (%d samples)\n', ...
        cropStart, cropEnd, cropEnd - cropStart + 1);

    extractedMatGRINcrop = extractedMatGRIN(cropStart:cropEnd, :);
    timeCrop = extractedMatGRINcrop(:, 1);

    %% Figure 2: all output traces, full (black) with crop (blue) overlaid
    figure;
    plotCols = find(keepCh ~= colTime);
    nPlot    = numel(plotCols);
    axPlots  = gobjects(nPlot, 1);
    for plotLoop = 1:nPlot
        plotCol = plotCols(plotLoop);
        axPlots(plotLoop) = subplot(nPlot, 1, plotLoop);
        plot(timeVec, extractedMatGRIN(:, plotCol), '-k')
        hold on
        plot(timeCrop, extractedMatGRINcrop(:, plotCol), '-b')
        hold off
        ylabel(outTitles{plotCol})
    end
    xlabel('Time (ms)')
    linkaxes(axPlots, 'x')

end

%% Local functions
function [riseIdx, fallIdx] = syncOnOff(syncTrace, traceName)
% First sample of the first rising edge and last high sample before the
% last falling edge of a binarised sync signal.
syncSteps = diff(syncTrace);
riseIdx   = find(syncSteps == 1, 1, 'first') + 1;
fallIdx   = find(syncSteps == -1, 1, 'last');
if isempty(riseIdx) || isempty(fallIdx)
    error('%s has no complete rise and fall', traceName);
end
end
