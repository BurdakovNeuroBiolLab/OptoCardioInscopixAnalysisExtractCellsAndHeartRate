function select_cells_gui(guiData)
%SELECT_CELLS_GUI  Pick cells on the Inscopix cell map and save them with
% the aligned pupil, running, heart rate and laser data.
%
%   select_cells_gui            % in a recording folder: loads *_hekaAligned.mat
%   select_cells_gui(guiData)   % called by A_Parent_Align_Heka_Pupil_Inscopix
%
% Layout
%   Left          cell map with the ROI outlines. Click an ROI to select or
%                 deselect it; mouse wheel zooms, drag pans. The Black / White
%                 sliders under the map set its contrast; "Hide all ROIs"
%                 shows the map without outlines (clicks still select cells).
%   Right, top    cell traces, 10 at a time, with a scroll bar (or the mouse
%                 wheel over the traces). Click a trace or its name to select it.
%   Right, bottom pupil, running, heart rate and laser pulses (trains coloured
%                 keep / misfire / reject) on the same time axis.
% Unselected ROIs and traces are yellow; each selected cell gets its own
% colour on the map and in the traces. The behaviour follows the results
% viewer (isx_viewer.py) of OptoCardioInscopixCellFinder.
%
% "Finish and save..." asks where to save and writes, for the selected cells:
%   <name>.csv          time (s) + one column per selected cell, with the
%                       cell status and selection colour as header rows
%   <name>.mat          selected cells' traces, names, colours and centroids,
%                       plus pupil, running, heart rate, HRV and laser
%                       decisions per frame and the laser train table
%   <name>_figure.tif / .svg   cell map (selected ROIs in colour), their
%                       traces, and pupil, running, heart rate and laser

if nargin < 1 || isempty(guiData)
    guiData = loadAlignedFile();
elseif isfield(guiData, 'cellMapData')
    guiData = alignedToGuiData(guiData);   % same fields as the *_hekaAligned.mat
end

%% ---------------- Constants (as isx_viewer.py) ----------------
unselectedColour = hexToRgb('#ffd400');
selectColours    = hexToRgb({'#00e5ff', '#ff4081', '#76ff03', '#ff9100', '#d500f9', ...
                             '#2979ff', '#ff1744', '#1de9b6', '#c6ff00', '#f50057', ...
                             '#00b0ff', '#ffab40'});
backgroundColour = hexToRgb('#111111');
greyOutline      = [0.6 0.6 0.6];
visibleTraces    = 10;      % trace rows shown at once
traceSpacing     = 1.1;     % vertical gap between normalised traces
outlineHalfWidth = 1;       % outline thickness: 2 * this + 1 pixels
maxZoom          = 40;

%% ---------------- Data ----------------
cellMap   = guiData.cellMap;
aligned   = guiData.aligned;
traceTime = guiData.t(:);
cellIdx   = cellMap.cellIdx(:)';                 % props rows offered (C00 first)
nCells    = numel(cellIdx);
nAll      = numel(cellMap.names);
cellNames = string(cellMap.names);
cellStatus = string(cellMap.status);
bgImage   = double(cellMap.bg) / 255;
[imageHeight, imageWidth] = size(bgImage);
outlineY  = cellMap.wy(:);
outlineX  = cellMap.wx(:);
outlineOwner = cellMap.owner(:);

% Traces normalised to 0-1, first cell at the top
rawTraces = guiData.data(:, 1 + cellMap.traceCol(cellIdx));
traceMin  = min(rawTraces, [], 1, 'omitnan');
traceRange = max(rawTraces, [], 1, 'omitnan') - traceMin;
traceRange(traceRange == 0) = 1;
normTraces = (rawTraces - traceMin) ./ traceRange;
rowOffsets = (nCells - 1:-1:0) * traceSpacing;
rowOfCell  = zeros(nAll, 1);
rowOfCell(cellIdx) = 1:nCells;

% Outline pixels thickened once; linear indices per thickness offset
[offsetX, offsetY] = meshgrid(-outlineHalfWidth:outlineHalfWidth);
outlineLin = zeros(numel(outlineX), numel(offsetX));
for offsetLoop = 1:numel(offsetX)
    shiftedY = min(max(outlineY + offsetY(offsetLoop), 1), imageHeight);
    shiftedX = min(max(outlineX + offsetX(offsetLoop), 1), imageWidth);
    outlineLin(:, offsetLoop) = sub2ind([imageHeight imageWidth], shiftedY, shiftedX);
end
offered = ismember(outlineOwner, cellIdx);       % outlines of cells in the GUI

% The map TIFF has the ROI outlines burnt in (white, with anti-aliased grey
% edges; the white was replaced by a flat grey). Paint over them from the
% surrounding pixels, so hidden ROIs leave no trace on the map.
bgImage = removeOutlines(bgImage, outlineY, outlineX, outlineHalfWidth + 2);

% Filled ROI interiors, so a click anywhere inside an ROI selects it
roiLabel = roiInteriors([imageHeight imageWidth], outlineY, outlineX, ...
                        outlineOwner .* offered);

% Selection state: colour number per props row (0 = not selected)
selectionColourIdx = zeros(nAll, 1);
firstRow  = 1;                                    % top visible trace row
mapZoom   = 1;
mapCentre = [imageWidth imageHeight] / 2;
dragState = [];
contrastLow  = 0;     % map value shown as black (0-1 of the stretched cell map)
contrastHigh = 1;     % map value shown as white
hideAllRois  = false; % true = map without any ROI outlines or labels

%% ---------------- Figure and controls ----------------
fig = figure('Name', 'Select cells', 'NumberTitle', 'off', 'Color', backgroundColour, ...
             'Units', 'pixels', ...
             'MenuBar', 'none', 'ToolBar', 'none', 'Position', [40 60 1500 880], ...
             'WindowScrollWheelFcn', @onScroll, 'WindowButtonDownFcn', @onButtonDown, ...
             'WindowButtonMotionFcn', @onMotion, 'WindowButtonUpFcn', @onButtonUp, ...
             'InvertHardcopy', 'off');

controlY = 0.955; controlH = 0.035;
uicontrol(fig, 'Style', 'pushbutton', 'String', 'Clear selection', 'Units', 'normalized', ...
          'Position', [0.01 controlY 0.07 controlH], 'Callback', @(~, ~) clearSelection());
showUnselectedBox = uicontrol(fig, 'Style', 'checkbox', 'String', 'Show unselected ROIs', ...
          'Value', 1, 'Units', 'normalized', 'Position', [0.085 controlY 0.09 controlH], ...
          'BackgroundColor', backgroundColour, 'ForegroundColor', 'w', ...
          'Callback', @(~, ~) drawMap());
uicontrol(fig, 'Style', 'pushbutton', 'String', 'Zoom +', 'Units', 'normalized', ...
          'Position', [0.18 controlY 0.045 controlH], 'Callback', @(~, ~) zoomBy(1.5, []));
uicontrol(fig, 'Style', 'pushbutton', 'String', 'Zoom -', 'Units', 'normalized', ...
          'Position', [0.228 controlY 0.045 controlH], 'Callback', @(~, ~) zoomBy(1 / 1.5, []));
uicontrol(fig, 'Style', 'pushbutton', 'String', 'Fit', 'Units', 'normalized', ...
          'Position', [0.276 controlY 0.035 controlH], 'Callback', @(~, ~) zoomFit());
uicontrol(fig, 'Style', 'pushbutton', 'String', 'Finish and save...', 'Units', 'normalized', ...
          'FontWeight', 'bold', 'Position', [0.32 controlY 0.09 controlH], ...
          'Callback', @(~, ~) finishAndSave());
statusText = uicontrol(fig, 'Style', 'text', 'String', '', 'Units', 'normalized', ...
          'HorizontalAlignment', 'left', 'Position', [0.42 controlY 0.57 controlH * 0.8], ...
          'BackgroundColor', backgroundColour, 'ForegroundColor', [0.85 0.85 0.85]);

% Left: cell map
axMap = axes(fig, 'Position', [0.01 0.07 0.44 0.87]);
mapImage = image(axMap, buildMapRgb(true, true));
axis(axMap, 'image', 'off');
hold(axMap, 'on');
mapLabels = gobjects(0);
[~, mapName, mapExt] = fileparts(cellMap.mapFile);
title(axMap, sprintf('%s   (click: select, wheel: zoom, drag: pan)', [mapName mapExt]), ...
      'Color', 'w', 'Interpreter', 'none', 'FontSize', 9);

% Under the map: contrast and hiding the ROIs
mapControlY = 0.015; mapControlH = 0.03;
uicontrol(fig, 'Style', 'text', 'String', 'Black', 'Units', 'normalized', ...
          'Position', [0.01 mapControlY 0.03 mapControlH * 0.8], ...
          'BackgroundColor', backgroundColour, 'ForegroundColor', 'w');
blackSlider = uicontrol(fig, 'Style', 'slider', 'Min', 0, 'Max', 1, 'Value', contrastLow, ...
          'Units', 'normalized', 'Position', [0.04 mapControlY 0.1 mapControlH * 0.8], ...
          'TooltipString', 'Map value shown as black', 'Callback', @(~, ~) onContrast());
uicontrol(fig, 'Style', 'text', 'String', 'White', 'Units', 'normalized', ...
          'Position', [0.145 mapControlY 0.03 mapControlH * 0.8], ...
          'BackgroundColor', backgroundColour, 'ForegroundColor', 'w');
whiteSlider = uicontrol(fig, 'Style', 'slider', 'Min', 0, 'Max', 1, 'Value', contrastHigh, ...
          'Units', 'normalized', 'Position', [0.175 mapControlY 0.1 mapControlH * 0.8], ...
          'TooltipString', 'Map value shown as white', 'Callback', @(~, ~) onContrast());
uicontrol(fig, 'Style', 'pushbutton', 'String', 'Reset contrast', 'Units', 'normalized', ...
          'Position', [0.28 mapControlY 0.065 mapControlH], 'Callback', @(~, ~) resetContrast());
hideRoisBox = uicontrol(fig, 'Style', 'checkbox', 'String', 'Hide all ROIs', 'Value', 0, ...
          'Units', 'normalized', 'Position', [0.35 mapControlY 0.08 mapControlH], ...
          'BackgroundColor', backgroundColour, 'ForegroundColor', 'w', ...
          'Callback', @(src, ~) onHideRois(src));
% update the map while a slider is dragged, not only when it is released
try
    addlistener(blackSlider, 'ContinuousValueChange', @(~, ~) onContrast());
    addlistener(whiteSlider, 'ContinuousValueChange', @(~, ~) onContrast());
catch
    % older MATLAB: the map updates when the slider is released
end

% Right, top: traces with a scroll bar
axTraces = axes(fig, 'Position', [0.53 0.42 0.43 0.52], 'Color', backgroundColour, ...
                'XColor', 'w', 'YColor', 'none', 'TickDir', 'out', 'FontSize', 8, 'Box', 'off');
hold(axTraces, 'on');
traceLines  = gobjects(nCells, 1);
traceLabels = gobjects(nCells, 1);
for rowLoop = 1:nCells
    propsRow = cellIdx(rowLoop);
    traceLines(rowLoop) = plot(axTraces, traceTime, normTraces(:, rowLoop) + rowOffsets(rowLoop), ...
        'Color', unselectedColour, 'LineWidth', 0.7, ...
        'ButtonDownFcn', @(~, ~) toggleCell(propsRow));
    traceLabels(rowLoop) = text(axTraces, traceTime(1), rowOffsets(rowLoop) + 0.5, ...
        sprintf('%s ', cellNames(propsRow)), 'Color', unselectedColour, 'FontSize', 8, ...
        'FontWeight', 'bold', 'HorizontalAlignment', 'right', 'Clipping', 'off', ...
        'ButtonDownFcn', @(~, ~) toggleCell(propsRow));
end
hold(axTraces, 'off');
set(axTraces, 'XTickLabel', []);
traceSlider = uicontrol(fig, 'Style', 'slider', 'Units', 'normalized', ...
                        'Position', [0.965 0.42 0.012 0.52], 'Callback', @(src, ~) onSlider(src));

% Right, bottom: pupil, running, heart rate, laser
panelData   = {aligned.pupilDS, aligned.runDS, aligned.hrDS, aligned.laserDS};
panelNames  = {'Pupil (px)', 'Run (ticks/s)', 'HR (bpm)', 'Laser'};
panelColour = {[1 0.8 0.3], [0.3 0.8 1], [1 0.35 0.35], [0.6 0.6 0.6]};
nPanels = numel(panelData);
panelH = 0.075; panelGap = 0.012; panelBottom = 0.05;
axPanels = gobjects(nPanels, 1);
for panelLoop = 1:nPanels
    panelY = panelBottom + (nPanels - panelLoop) * (panelH + panelGap);
    axPanels(panelLoop) = axes(fig, 'Position', [0.53 panelY 0.43 panelH]);
    drawPanel(axPanels(panelLoop), panelLoop);
    if panelLoop < nPanels
        set(axPanels(panelLoop), 'XTickLabel', []);
    end
end
xlabel(axPanels(end), 'Time (s)', 'Color', 'w');
linkaxes([axTraces; axPanels], 'x');
xlim(axTraces, [traceTime(1) traceTime(end)]);

% MATLAB's own scroll-zoom / drag-pan on axes would fight the clicks above
for axHandle = [axMap; axTraces; axPanels]'
    try
        disableDefaultInteractivity(axHandle);
        axHandle.Toolbar.Visible = 'off';
    catch
        % older MATLAB: no default interactivity to turn off
    end
end

updateScroll();
setStatus(sprintf('%d cells. Click ROIs on the map or traces to select them.', nCells));

%% ======================== nested functions ========================

    function rgb = buildMapRgb(showUnselected, showOutlines)
        % Greyscale map (with the current contrast) and the outlines:
        % selected cells in their colour, the other offered cells yellow (or
        % hidden), all other outlines grey. showOutlines = false: map only.
        shownMap = min(max((bgImage - contrastLow) / (contrastHigh - contrastLow), 0), 1);
        mapR = shownMap; mapG = shownMap; mapB = shownMap;
        if ~showOutlines
            rgb = cat(3, mapR, mapG, mapB);
            return
        end
        pixelColour = repmat(greyOutline, numel(outlineX), 1);
        drawPixel = ~offered;
        isUnselected = offered & selectionColourIdx(max(outlineOwner, 1)) == 0 & outlineOwner > 0;
        if showUnselected
            pixelColour(isUnselected, :) = repmat(unselectedColour, nnz(isUnselected), 1);
            drawPixel = drawPixel | isUnselected;
        end
        isSelected = outlineOwner > 0 & selectionColourIdx(max(outlineOwner, 1)) > 0;
        pixelColour(isSelected, :) = selectColours(selectionColourIdx(outlineOwner(isSelected)), :);
        % selected outlines last, so they are drawn on top
        drawOrder = [find(drawPixel); find(isSelected)];
        for offsetLoop2 = 1:size(outlineLin, 2)
            linIdx = outlineLin(drawOrder, offsetLoop2);
            mapR(linIdx) = pixelColour(drawOrder, 1);
            mapG(linIdx) = pixelColour(drawOrder, 2);
            mapB(linIdx) = pixelColour(drawOrder, 3);
        end
        rgb = cat(3, mapR, mapG, mapB);
    end

    function drawMap()
        set(mapImage, 'CData', buildMapRgb(get(showUnselectedBox, 'Value') == 1, ~hideAllRois));
        delete(mapLabels);
        selectedRows = find(selectionColourIdx > 0);
        if hideAllRois
            selectedRows = [];                   % no labels either
        end
        mapLabels = gobjects(numel(selectedRows), 1);
        for labelLoop = 1:numel(selectedRows)
            propsRow = selectedRows(labelLoop);
            labelShift = 0.3 * cellMap.sizeAll(propsRow) * cellMap.imageScale;
            mapLabels(labelLoop) = text(axMap, cellMap.cxI(propsRow) + labelShift, ...
                cellMap.cyI(propsRow) - labelShift, cellNames(propsRow), ...
                'Color', selectColours(selectionColourIdx(propsRow), :), ...
                'FontSize', 8, 'FontWeight', 'bold', 'HitTest', 'off');
        end
    end

    function onContrast()
        newLow  = get(blackSlider, 'Value');
        newHigh = get(whiteSlider, 'Value');
        minGap  = 0.01;
        if newHigh - newLow < minGap             % keep black below white
            if newLow ~= contrastLow
                newLow = max(0, newHigh - minGap);
            else
                newHigh = min(1, newLow + minGap);
            end
            newLow = min(newLow, newHigh - minGap);
            set(blackSlider, 'Value', newLow);
            set(whiteSlider, 'Value', newHigh);
        end
        contrastLow  = newLow;
        contrastHigh = newHigh;
        drawMap();
    end

    function resetContrast()
        contrastLow = 0; contrastHigh = 1;
        set(blackSlider, 'Value', contrastLow);
        set(whiteSlider, 'Value', contrastHigh);
        drawMap();
    end

    function onHideRois(src)
        hideAllRois = get(src, 'Value') == 1;
        drawMap();
        if hideAllRois
            setStatus('ROIs hidden. Clicking on the map still selects cells.');
        else
            setStatus('ROIs shown.');
        end
    end

    function drawPanel(axPanel, panelLoop)
        panelTrace = panelData{panelLoop}(:);
        if panelLoop == nPanels
            % laser: grey, with the pulse trains coloured by their decision
            stairs(axPanel, traceTime, panelTrace, 'Color', panelColour{panelLoop}, 'LineWidth', 1);
            decisionPerFrame = aligned.laserDecisionDS(:);
            if any(~isnan(decisionPerFrame))
                hold(axPanel, 'on');
                for decisionLoop = 1:numel(aligned.decisionNames)
                    laserByDecision = panelTrace;
                    laserByDecision(decisionPerFrame ~= aligned.decisionCodes(decisionLoop)) = NaN;
                    stairs(axPanel, traceTime, laserByDecision, ...
                           'Color', aligned.decisionColour{decisionLoop}, 'LineWidth', 1.5);
                end
                hold(axPanel, 'off');
                legendText = strjoin(cellfun(@(decisionName, colourRgb) sprintf( ...
                    '\\color[rgb]{%.2f,%.2f,%.2f}%s', colourRgb, decisionName), ...
                    aligned.decisionNames, aligned.decisionColour, 'UniformOutput', false), '  ');
                text(axPanel, 1, 1, legendText, 'Units', 'normalized', 'FontSize', 7, ...
                     'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
            end
            ylim(axPanel, [-0.1 1.1]);
        else
            plot(axPanel, traceTime, panelTrace, 'Color', panelColour{panelLoop}, 'LineWidth', 1);
        end
        set(axPanel, 'Color', 'k', 'XColor', 'w', 'YColor', 'w', 'TickDir', 'out', ...
            'FontSize', 7, 'Box', 'off');
        ylabel(axPanel, panelNames{panelLoop}, 'Color', panelColour{panelLoop}, 'FontSize', 8);
    end

    function toggleCell(propsRow)
        if selectionColourIdx(propsRow) > 0
            selectionColourIdx(propsRow) = 0;
            action = 'deselected';
        else
            usedColours = selectionColourIdx(selectionColourIdx > 0);
            freeColours = setdiff(1:size(selectColours, 1), usedColours);
            if isempty(freeColours)
                selectionColourIdx(propsRow) = mod(nnz(usedColours), size(selectColours, 1)) + 1;
            else
                selectionColourIdx(propsRow) = freeColours(1);
            end
            action = 'selected';
            % bring the trace into view
            cellRow = rowOfCell(propsRow);
            if cellRow < firstRow || cellRow > firstRow + visibleTraces - 1
                firstRow = max(1, min(cellRow - 2, nCells - visibleTraces + 1));
                updateScroll();
            end
        end
        colourTrace(propsRow);
        drawMap();
        setStatus(sprintf('%s %s. %d cells selected.', cellNames(propsRow), action, ...
                          nnz(selectionColourIdx)));
    end

    function colourTrace(propsRow)
        cellRow = rowOfCell(propsRow);
        if cellRow == 0, return; end
        if selectionColourIdx(propsRow) > 0
            lineColour = selectColours(selectionColourIdx(propsRow), :);
        else
            lineColour = unselectedColour;
        end
        set(traceLines(cellRow), 'Color', lineColour);
        set(traceLabels(cellRow), 'Color', lineColour);
    end

    function clearSelection()
        selectedRows = find(selectionColourIdx > 0);
        selectionColourIdx(:) = 0;
        for clearLoop = 1:numel(selectedRows)
            colourTrace(selectedRows(clearLoop));
        end
        drawMap();
        setStatus('Selection cleared.');
    end

    % ---------------- scrolling ----------------
    function updateScroll()
        maxFirst = max(1, nCells - visibleTraces + 1);
        firstRow = min(max(1, round(firstRow)), maxFirst);
        lastRow  = min(nCells, firstRow + visibleTraces - 1);
        ylim(axTraces, [rowOffsets(lastRow) - 0.2 * traceSpacing, rowOffsets(firstRow) + traceSpacing]);
        set(traceLabels, 'Visible', 'off');
        set(traceLabels(firstRow:lastRow), 'Visible', 'on');
        if maxFirst > 1
            set(traceSlider, 'Enable', 'on', 'Min', 1, 'Max', maxFirst, ...
                'Value', maxFirst - firstRow + 1, ...
                'SliderStep', min([1 visibleTraces] / max(maxFirst - 1, 1), 1));
        else
            set(traceSlider, 'Enable', 'off');
        end
    end

    function onSlider(src)
        maxFirst = max(1, nCells - visibleTraces + 1);
        firstRow = maxFirst - round(get(src, 'Value')) + 1;
        updateScroll();
    end

    function onScroll(~, scrollEvent)
        if pointerIn(axMap)
            zoomBy(1.25 ^ (-scrollEvent.VerticalScrollCount), mapPoint());
        elseif pointerIn(axTraces) || any(arrayfun(@pointerIn, axPanels))
            firstRow = firstRow + scrollEvent.VerticalScrollCount;
            updateScroll();
        end
    end

    % ---------------- map zoom, pan and click ----------------
    function zoomBy(factor, atPoint)
        if isempty(atPoint), atPoint = mapCentre; end
        oldZoom = mapZoom;
        mapZoom = min(max(mapZoom * factor, 1), maxZoom);
        if mapZoom <= 1.0001
            zoomFit();
            return
        end
        % keep the map point under the cursor fixed
        mapCentre = atPoint + (mapCentre - atPoint) * oldZoom / mapZoom;
        applyMapView();
    end

    function zoomFit()
        mapZoom = 1;
        mapCentre = [imageWidth imageHeight] / 2;
        applyMapView();
    end

    function applyMapView()
        halfSize  = [imageWidth imageHeight] / (2 * mapZoom);
        mapCentre = min(max(mapCentre, halfSize), [imageWidth imageHeight] - halfSize);
        set(axMap, 'XLim', mapCentre(1) + [-1 1] * halfSize(1) + 0.5, ...
                   'YLim', mapCentre(2) + [-1 1] * halfSize(2) + 0.5);
    end

    function onButtonDown(~, ~)
        if ~pointerIn(axMap), return; end
        dragState = struct('startPixel', get(fig, 'CurrentPoint'), 'startCentre', mapCentre, ...
                           'moved', false);
    end

    function onMotion(~, ~)
        if isempty(dragState), return; end
        pixelShift = get(fig, 'CurrentPoint') - dragState.startPixel;
        if sum(abs(pixelShift)) > 3
            dragState.moved = true;
        end
        if dragState.moved && mapZoom > 1
            % figure units are pixels; image y runs downwards, screen y upwards
            mapCentre = dragState.startCentre + [-pixelShift(1) pixelShift(2)] * mapUnitsPerPixel();
            applyMapView();
        end
    end

    function unitsPerPixel = mapUnitsPerPixel()
        % map pixels per screen pixel ('axis image' fits the larger of the two)
        axPixels = getpixelposition(axMap);
        unitsPerPixel = max([diff(get(axMap, 'XLim')) / axPixels(3), ...
                             diff(get(axMap, 'YLim')) / axPixels(4)]);
    end

    function onButtonUp(~, ~)
        if isempty(dragState), return; end
        wasDrag = dragState.moved;
        dragState = [];
        if wasDrag || ~pointerIn(axMap), return; end
        propsRow = cellAt(mapPoint());
        if propsRow == 0
            setStatus('No ROI at that point.');
        else
            toggleCell(propsRow);
        end
    end

    function propsRow = cellAt(clickPoint)
        % Inside a filled ROI, else the nearest centroid within its radius,
        % else an outline within a few screen pixels.
        propsRow = 0;
        pixelX = round(clickPoint(1)); pixelY = round(clickPoint(2));
        if pixelX >= 1 && pixelX <= imageWidth && pixelY >= 1 && pixelY <= imageHeight
            propsRow = roiLabel(pixelY, pixelX);
            if propsRow > 0, return; end
        end
        centroidDist = hypot(cellMap.cxI(cellIdx) - clickPoint(1), cellMap.cyI(cellIdx) - clickPoint(2));
        cellRadius   = 0.5 * cellMap.sizeAll(cellIdx) * cellMap.imageScale;
        insideRadius = centroidDist(:) <= cellRadius(:);
        if any(insideRadius)
            candidates = find(insideRadius);
            [~, nearest] = min(centroidDist(candidates));
            propsRow = cellIdx(candidates(nearest));
            return
        end
        offeredPixels = find(offered & outlineOwner > 0);
        if ~isempty(offeredPixels)
            outlineDist = hypot(outlineX(offeredPixels) - clickPoint(1), ...
                                outlineY(offeredPixels) - clickPoint(2));
            [nearestDist, nearest] = min(outlineDist);
            if nearestDist / mapUnitsPerPixel() <= 6
                propsRow = outlineOwner(offeredPixels(nearest));
            end
        end
    end

    function point = mapPoint()
        currentPoint = get(axMap, 'CurrentPoint');
        point = currentPoint(1, 1:2);
    end

    function isInside = pointerIn(axHandle)
        currentPoint = get(axHandle, 'CurrentPoint');
        axXLim = get(axHandle, 'XLim'); axYLim = get(axHandle, 'YLim');
        isInside = currentPoint(1, 1) >= axXLim(1) && currentPoint(1, 1) <= axXLim(2) && ...
                   currentPoint(1, 2) >= axYLim(1) && currentPoint(1, 2) <= axYLim(2);
    end

    function setStatus(message)
        set(statusText, 'String', message);
    end

    % ---------------- finish and save ----------------
    function finishAndSave()
        selectedRows = find(selectionColourIdx > 0);
        selectedRows = cellIdx(ismember(cellIdx, selectedRows));   % C00 first
        if isempty(selectedRows)
            choice = questdlg('No cells are selected. Keep selecting?', 'Finish', ...
                              'Keep selecting', 'Close without saving', 'Keep selecting');
            if strcmp(choice, 'Close without saving'), delete(fig); end
            return
        end
        choice = questdlg(sprintf('%d cells selected. Save them?', numel(selectedRows)), ...
                          'Finish', 'Save', 'Keep selecting', 'Save');
        if ~strcmp(choice, 'Save'), return; end

        [traceFolder, traceBase] = fileparts(guiData.traceFile);
        defaultBase = [regexprep(traceBase, 'celltrace$', '', 'ignorecase') 'cellSelection'];
        [saveName, saveFolder] = uiputfile('*.mat', 'Save selected cells', ...
                                           fullfile(traceFolder, [defaultBase '.mat']));
        if isequal(saveName, 0), return; end
        [~, saveBase] = fileparts(saveName);
        savePath = fullfile(saveFolder, saveBase);

        setStatus('Saving...'); drawnow;
        try
            selectedTraces  = guiData.data(:, 1 + cellMap.traceCol(selectedRows));
            selectedNames   = cellNames(selectedRows);
            selectedStatus  = cellStatus(selectedRows);
            selectedColours = selectColours(selectionColourIdx(selectedRows), :);
            colourHex = arrayfun(@(rowIdx) rgbToHex(selectedColours(rowIdx, :)), ...
                                 (1:numel(selectedRows))', 'UniformOutput', false);

            % 1. CSV: time + selected traces, status and colour as header rows
            csvId = fopen([savePath '.csv'], 'w');
            if csvId < 0, error('Cannot write %s.csv', savePath); end
            fprintf(csvId, '%s\n', strjoin(['Time (s)', cellstr(selectedNames(:))'], ','));
            fprintf(csvId, '%s\n', strjoin(['Software status', cellstr(selectedStatus(:))'], ','));
            fprintf(csvId, '%s\n', strjoin(['Selection colour', colourHex(:)'], ','));
            rowFormat = ['%.6f' repmat(',%.7g', 1, numel(selectedRows)) '\n'];
            fprintf(csvId, rowFormat, [traceTime selectedTraces]');
            fclose(csvId);

            % 2. MAT: selection plus the aligned data per frame
            selection = struct();
            selection.t               = traceTime;
            selection.traces          = selectedTraces;
            selection.cellNames       = cellstr(selectedNames(:))';
            selection.softwareStatus  = cellstr(selectedStatus(:))';
            selection.propsRow        = selectedRows;
            selection.selectionColour = selectedColours;
            selection.centroidXImage  = cellMap.cxI(selectedRows)';
            selection.centroidYImage  = cellMap.cyI(selectedRows)';
            alignedFields = {'pupilDS', 'runDS', 'hrDS', 'hrvDS', 'laserDS', ...
                             'laserDecisionDS', 'burstTable', 'hrMethod', 'laserTreatment', ...
                             'decisionNames', 'decisionCodes'};
            for fieldLoop = 1:numel(alignedFields)
                if isfield(aligned, alignedFields{fieldLoop})
                    selection.(alignedFields{fieldLoop}) = aligned.(alignedFields{fieldLoop});
                end
            end
            selection.traceFile = guiData.traceFile;
            selection.hekaFile  = guiData.hekaFile;
            save([savePath '.mat'], '-struct', 'selection');

            % 3. Figure of the selected cells
            saveSelectionFigure([savePath '_figure'], selectedRows);
        catch saveError
            setStatus('Saving failed.');
            errordlg(saveError.message, 'Could not save');
            return
        end
        setStatus(sprintf('Saved %d cells to %s.csv / .mat / _figure.tif / .svg', ...
                          numel(selectedRows), savePath));
        choice = questdlg(sprintf('Saved %d cells:\n%s.csv\n%s.mat\n%s_figure.tif / .svg', ...
                          numel(selectedRows), saveBase, saveBase, saveBase), 'Saved', ...
                          'Close', 'Keep selecting', 'Close');
        if strcmp(choice, 'Close'), delete(fig); end
    end

    function saveSelectionFigure(figureBase, selectedRows)
        % Cell map with only the selected ROIs in colour, their traces, and
        % pupil, running, heart rate and laser underneath.
        nSelected = numel(selectedRows);
        outFig = figure('Visible', 'off', 'Color', 'k', 'Position', [50 50 1600 900], ...
                        'InvertHardcopy', 'off');
        outMap = axes(outFig, 'Position', [0.02 0.05 0.44 0.9]);
        image(outMap, buildMapRgb(false, true));   % current contrast, selected ROIs
        axis(outMap, 'image', 'off');
        hold(outMap, 'on');
        for labelLoop = 1:nSelected
            propsRow = selectedRows(labelLoop);
            labelShift = 0.3 * cellMap.sizeAll(propsRow) * cellMap.imageScale;
            text(outMap, cellMap.cxI(propsRow) + labelShift, cellMap.cyI(propsRow) - labelShift, ...
                 cellNames(propsRow), 'Color', selectColours(selectionColourIdx(propsRow), :), ...
                 'FontSize', 8, 'FontWeight', 'bold');
        end
        hold(outMap, 'off');
        title(outMap, [mapName mapExt], 'Color', 'w', 'Interpreter', 'none');

        outTraces = axes(outFig, 'Position', [0.53 0.42 0.45 0.53]);
        hold(outTraces, 'on');
        selectedOffsets = (nSelected - 1:-1:0) * traceSpacing;
        for traceLoop = 1:nSelected
            propsRow = selectedRows(traceLoop);
            traceColour = selectColours(selectionColourIdx(propsRow), :);
            plot(outTraces, traceTime, normTraces(:, rowOfCell(propsRow)) + selectedOffsets(traceLoop), ...
                 'Color', traceColour, 'LineWidth', 0.7);
            text(outTraces, traceTime(1), selectedOffsets(traceLoop) + 0.5, ...
                 sprintf('%s ', cellNames(propsRow)), 'Color', traceColour, 'FontSize', 7, ...
                 'FontWeight', 'bold', 'HorizontalAlignment', 'right');
        end
        hold(outTraces, 'off');
        ylim(outTraces, [-0.2 * traceSpacing, selectedOffsets(1) + traceSpacing]);
        set(outTraces, 'Color', 'k', 'XColor', 'w', 'YColor', 'none', 'TickDir', 'out', ...
            'FontSize', 8, 'Box', 'off', 'XTickLabel', []);
        outPanels = gobjects(nPanels, 1);
        for panelLoop = 1:nPanels
            panelY = panelBottom + (nPanels - panelLoop) * (panelH + panelGap);
            outPanels(panelLoop) = axes(outFig, 'Position', [0.53 panelY 0.45 panelH]);
            drawPanel(outPanels(panelLoop), panelLoop);
            if panelLoop < nPanels
                set(outPanels(panelLoop), 'XTickLabel', []);
            end
        end
        xlabel(outPanels(end), 'Time (s)', 'Color', 'w');
        linkaxes([outTraces; outPanels], 'x');
        xlim(outTraces, [traceTime(1) traceTime(end)]);

        print(outFig, [figureBase '.tif'], '-dtiff', '-r300');
        set(outFig, 'Renderer', 'painters');
        print(outFig, [figureBase '.svg'], '-dsvg');
        close(outFig);
    end
end

%% ======================== local functions ========================

function guiData = loadAlignedFile()
% Loads the *_hekaAligned.mat saved by A_Parent_Align_Heka_Pupil_Inscopix
% in the current folder.
alignedFiles = dir('*_hekaAligned.mat');
alignedFiles = alignedFiles(~startsWith({alignedFiles.name}, '._'));
if numel(alignedFiles) ~= 1
    error(['Run A_Parent_Align_Heka_Pupil_Inscopix first, or keep exactly one ' ...
           '*_hekaAligned.mat in:\n  %s'], pwd);
end
loaded = load(alignedFiles(1).name);
if ~isfield(loaded, 'cellMapData')
    error(['%s was saved by an older version of A_Parent_Align_Heka_Pupil_Inscopix ' ...
           '(no cellMapData). Run it again.'], alignedFiles(1).name);
end
guiData = alignedToGuiData(loaded);
fprintf('Loaded %s\n', alignedFiles(1).name);
end

function guiData = alignedToGuiData(loaded)
% Same struct as A_Parent_Align_Heka_Pupil_Inscopix passes in.
guiData = struct();
guiData.cellMap   = loaded.cellMapData;
guiData.t         = loaded.t;
guiData.data      = loaded.data;
guiData.traceFile = loaded.traceFile;
guiData.hekaFile  = loaded.hekaFile;
aligned = struct();
alignedFields = {'pupilDS', 'runDS', 'hrDS', 'hrvDS', 'laserDS', 'laserDecisionDS', ...
                 'burstTable', 'hrMethod', 'laserTreatment', 'decisionNames', ...
                 'decisionCodes', 'decisionColour'};
for fieldLoop = 1:numel(alignedFields)
    if isfield(loaded, alignedFields{fieldLoop})
        aligned.(alignedFields{fieldLoop}) = loaded.(alignedFields{fieldLoop});
    end
end
if ~isfield(aligned, 'laserDecisionDS')
    aligned.laserDecisionDS = nan(numel(loaded.t), 1);
end
if ~isfield(aligned, 'decisionNames')
    aligned.decisionNames  = {'keep', 'misfire', 'reject'};
    aligned.decisionCodes  = [1 2 0];
    aligned.decisionColour = {[0 0.8 0], [1 0.6 0], [1 0.2 0.2]};
end
guiData.aligned = aligned;
end

function cleanImage = removeOutlines(mapImage, outlineY, outlineX, halfWidth)
% Fill the outline pixels (and halfWidth pixels around them) inwards from
% their edges with the mean of the already known 8-neighbours.
cleanImage = mapImage;
if isempty(outlineY)
    return
end
toFill = false(size(mapImage));
toFill(sub2ind(size(mapImage), outlineY, outlineX)) = true;
toFill = conv2(double(toFill), ones(2 * halfWidth + 1), 'same') > 0;
known = ~toFill;
cleanImage(toFill) = 0;
neighbours = ones(3);
neighbours(2, 2) = 0;
for fillLoop = 1:numel(mapImage)
    if ~any(toFill(:))
        break
    end
    neighbourSum   = conv2(cleanImage .* known, neighbours, 'same');
    neighbourCount = conv2(double(known), neighbours, 'same');
    frontier = toFill & neighbourCount > 0;
    if ~any(frontier(:))                     % nothing known at all
        cleanImage(toFill) = median(mapImage(:));
        break
    end
    cleanImage(frontier) = neighbourSum(frontier) ./ neighbourCount(frontier);
    known(frontier)  = true;
    toFill(frontier) = false;
end
end

function roiLabel = roiInteriors(imageSize, outlineY, outlineX, outlineOwner)
% Image-sized label map: props row of the cell whose ROI area covers each
% pixel (0 = none), so a click anywhere inside an ROI selects it. Where ROIs
% overlap the smaller one wins, so it stays clickable.
% A cell's area is its filled outline (as _roi_interiors in isx_viewer.py)
% joined with the convex hull of its outline pixels. The hull is needed
% because an outline is often not closed for one cell: parts of it go to a
% neighbouring cell, or are too far from the centroid to be assigned, and a
% fill of an open outline leaks out and leaves only the line itself.
roiLabel = zeros(imageSize, 'uint32');
roiCells = unique(outlineOwner(outlineOwner > 0));
roiFills = cell(numel(roiCells), 1);
roiArea  = zeros(numel(roiCells), 1);
for roiLoop = 1:numel(roiCells)
    isMine = outlineOwner == roiCells(roiLoop);
    roiY = outlineY(isMine); roiX = outlineX(isMine);
    boxTop = min(roiY) - 1; boxLeft = min(roiX) - 1;
    roiBox = false(max(roiY) - boxTop + 2, max(roiX) - boxLeft + 2);
    roiBox(sub2ind(size(roiBox), roiY - boxTop + 1, roiX - boxLeft + 1)) = true;
    filledBox = fillHoles(roiBox);
    % Convex hull of the outline pixels (pixel corners, so thin ROIs count)
    cornerX = [roiX - 0.5; roiX + 0.5; roiX - 0.5; roiX + 0.5] - boxLeft + 1;
    cornerY = [roiY - 0.5; roiY - 0.5; roiY + 0.5; roiY + 0.5] - boxTop + 1;
    try
        hullIdx = convhull(cornerX, cornerY);
        [boxX, boxY] = meshgrid(1:size(roiBox, 2), 1:size(roiBox, 1));
        filledBox = filledBox | inpolygon(boxX, boxY, cornerX(hullIdx), cornerY(hullIdx));
    catch
        % too few distinct points for a hull: keep the filled outline
    end
    [fillY, fillX] = find(filledBox);
    roiFills{roiLoop} = [fillY + boxTop - 1, fillX + boxLeft - 1];
    roiArea(roiLoop)  = numel(fillY);
end
[~, largestFirst] = sort(roiArea, 'descend');
for roiLoop = largestFirst(:)'
    fillPixels = roiFills{roiLoop};
    inImage = fillPixels(:, 1) >= 1 & fillPixels(:, 1) <= imageSize(1) & ...
              fillPixels(:, 2) >= 1 & fillPixels(:, 2) <= imageSize(2);
    roiLabel(sub2ind(imageSize, fillPixels(inImage, 1), fillPixels(inImage, 2))) = roiCells(roiLoop);
end
roiLabel = double(roiLabel);
end

function filledMask = fillHoles(outlineMask)
% Fill the inside of an outline without the Image Processing Toolbox: grow
% the outside from the border (4-connected) and take everything else.
outside = false(size(outlineMask));
outside([1 end], :) = ~outlineMask([1 end], :);
outside(:, [1 end]) = outside(:, [1 end]) | ~outlineMask(:, [1 end]);
while true
    grown = outside;
    grown(2:end, :)   = grown(2:end, :)   | outside(1:end-1, :);
    grown(1:end-1, :) = grown(1:end-1, :) | outside(2:end, :);
    grown(:, 2:end)   = grown(:, 2:end)   | outside(:, 1:end-1);
    grown(:, 1:end-1) = grown(:, 1:end-1) | outside(:, 2:end);
    grown = grown & ~outlineMask;
    if isequal(grown, outside), break; end
    outside = grown;
end
filledMask = ~outside;
end

function rgb = hexToRgb(hexColours)
if ischar(hexColours), hexColours = {hexColours}; end
rgb = zeros(numel(hexColours), 3);
for colourLoop = 1:numel(hexColours)
    hexText = hexColours{colourLoop};
    rgb(colourLoop, :) = [hex2dec(hexText(2:3)) hex2dec(hexText(4:5)) hex2dec(hexText(6:7))] / 255;
end
end

function hexText = rgbToHex(rgb)
hexText = sprintf('#%02x%02x%02x', round(rgb * 255));
end
