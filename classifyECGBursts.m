function [R, B, T] = classifyECGBursts(matFile, modelFile, csvOut)
%CLASSIFYECGBURSTS  Label every laser burst as keep / misfire / reject.
%
%   [R, B, T] = classifyECGBursts()                   % ECGRejectMat.mat + ECGBurstModel.mat here
%   [R, B, T] = classifyECGBursts(matFile, modelFile, csvOut)
%
%   Inputs
%     matFile   - .mat containing ECGRejectMat (table, one row per block with
%                 ecg, laser, HR, burstOnsetS ...) and ECGRejectTimeS.
%                 burstKeep / burstMisfire are optional; if present the
%                 output reports agreement with them.
%     modelFile - model saved by trainECGBurstClassifier.
%     csvOut    - optional path for the per-burst CSV ('' to skip).
%   matFile and modelFile can also be given already loaded (structs).
%
%   Outputs
%     R - one row per burst: predLabel, confidence, needsReview, reason,
%         probabilities, key response numbers and (if available) userLabel.
%     B - one row per block: counts and an automatic block decision.
%     T - the input table with added columns burstKeepAuto, burstMisfireAuto,
%         burstConfidenceAuto, decisionAuto (same layout as burstKeep etc.).
%
%   Label definitions (from the experimenter's rules)
%     keep    - ECG amplitude and/or heart rate increase, locked to the laser
%               pulses, for at least half of the laser period, clean trace.
%     misfire - clean trace, good beat detection, no amplitude/HR increase.
%     reject  - noisy before/during/after the laser, or the increase is
%               present in < 50% of the laser period / unclear.

here = fileparts(mfilename('fullpath'));
if nargin < 1 || isempty(matFile),   matFile   = fullfile(here, 'ECGRejectMat.mat'); end
if nargin < 2 || isempty(modelFile), modelFile = fullfile(here, 'ECGBurstModel.mat'); end
if nargin < 3, csvOut = fullfile(here, 'ECGBurst_auto_labels.csv'); end

% matFile / modelFile can also be passed already loaded (as used by
% A_Batch_Laser_Blocks): a struct with ECGRejectMat and ECGRejectTimeS, and
% the model struct itself (or a struct with a model field).
if isstruct(modelFile)
    if isfield(modelFile, 'model'), model = modelFile.model; else, model = modelFile; end
else
    M = load(modelFile); model = M.model;
end
if isstruct(matFile)
    S = matFile;
else
    S = load(matFile);
end
T = S.ECGRejectMat; t = S.ECGRejectTimeS;

F = extractBurstFeatures(T, t);
X = F{:, model.features};
[~, sc] = predict(model.rf, X);
cls = model.rf.ClassNames;
P = zeros(height(F), 3);
cats = {'keep','misfire','reject'};
for k = 1:3, P(:, k) = sc(:, strcmp(cls, cats{k})); end
conf = max(P, [], 2);
if isfield(model, 'minKeep')
    [pred, leaned] = decideBurstLabel(P, model.minKeep, model.minMisfire);
else                                                   % models trained before the reject lean
    [pred, leaned] = decideBurstLabel(P, 0, 0);
end

% bursts with too much missing ECG cannot be judged
noData = F.validFrac < 0.9;
pred(noData) = 'reject'; conf(noData) = 1;

R = F(:, {'row','mouse','day','block','burst','onsetS'});
R.predLabel   = pred;
R.confidence  = round(conf, 3);
R.needsReview = conf < model.reviewBelow;
R.pKeep = round(P(:,1), 3); R.pMisfire = round(P(:,2), 3); R.pReject = round(P(:,3), 3);
R.reason = strings(height(F), 1);
for i = 1:height(F)
    if noData(i), R.reason(i) = "missing ECG data"; continue; end
    R.reason(i) = explain(F(i, :), pred(i), model.noiseThr);
    if leaned(i)
        [~, top] = max(P(i, 1:2));
        R.reason(i) = sprintf('not clearly %s (p=%.2f), rejected to be safe; ', cats{top}, P(i, top)) + R.reason(i);
    end
end
R.leanedToReject = leaned & ~noData;
R.pulsesCaptured = round(F.fracCaptured * 8);
R.ampRatio       = round(F.ampRatioMed, 2);
R.lockToLaser    = round(F.lockGain, 2);
R.hrDeltaBpm     = round(F.hrDelta, 1);
hasUser = any(~isundefined(F.userLabel));
if hasUser
    R.userLabel = F.userLabel;
    R.agree = R.predLabel == R.userLabel;
end

% -------------------- per-block summary + write back ---------------------
B = T(:, intersect({'mouse','day','treatment','block','decision'}, T.Properties.VariableNames, 'stable'));
T.burstKeepAuto = cell(height(T), 1); T.burstMisfireAuto = cell(height(T), 1);
T.burstConfidenceAuto = cell(height(T), 1); T.decisionAuto = cell(height(T), 1);
B.nKeep = zeros(height(T),1); B.nMisfire = B.nKeep; B.nReject = B.nKeep; B.nReview = B.nKeep;
for r = 1:height(T)
    ii = R.row == r;
    T.burstKeepAuto{r}       = R.predLabel(ii) == 'keep';
    T.burstMisfireAuto{r}    = R.predLabel(ii) == 'misfire';
    T.burstConfidenceAuto{r} = R.confidence(ii);
    B.nKeep(r)    = sum(R.predLabel(ii) == 'keep');
    B.nMisfire(r) = sum(R.predLabel(ii) == 'misfire');
    B.nReject(r)  = sum(R.predLabel(ii) == 'reject');
    B.nReview(r)  = sum(R.needsReview(ii));
    T.decisionAuto{r} = blockDecision(B.nKeep(r), B.nMisfire(r), sum(ii));
end
B.decisionAuto = T.decisionAuto;
if ismember('decision', B.Properties.VariableNames)
    B.Properties.VariableNames{'decision'} = 'decisionUser';
end

% -------------------- report ---------------------------------------------
fprintf('Classified %d bursts in %d blocks: %d keep, %d misfire, %d reject (%d flagged for review)\n', ...
    height(R), height(T), sum(pred=='keep'), sum(pred=='misfire'), sum(pred=='reject'), sum(R.needsReview));
if hasUser
    lab = ~isundefined(R.userLabel);
    fprintf('Agreement with user labels: %.1f%%  (on bursts the model has trained on this is optimistic;\n', ...
        100*mean(R.agree(lab)));
    accHeld = model.cv.acc; if isfield(model.cv, 'accLean'), accHeld = model.cv.accLean; end
    fprintf('  see trainECGBurstClassifier for held-out agreement: %.1f%% by session)\n', 100*accHeld);
end
if ~isempty(csvOut)
    writetable(R, csvOut);
    fprintf('Wrote %s\n', csvOut);
end
end

% =========================================================================
function d = blockDecision(nKeep, nMisfire, n)
% Mirrors how blocks were judged: any responding burst -> keep the block;
% otherwise misfire if there are clean non-responding bursts; else reject.
% (Matched 90/94 user block decisions using held-out burst predictions.)
if nKeep >= 1 %#ok<INUSD> n kept for alternative rules
    d = 'keep';
elseif nMisfire >= 1
    d = 'misfire';
else
    d = 'reject';
end
end

function s = explain(f, lab, thr)
% Human-readable justification built from the most relevant features.
resp = sprintf('captured %d/8 pulses, amp x%.1f, lock %.2f, HR %+.0f bpm', ...
    round(f.fracCaptured * 8), f.ampRatioMed, f.lockGain, f.hrDelta);
% which quality measures are outside what the user accepted as clean?
names = fieldnames(thr); bad = {};
for k = 1:numel(names)
    v = f.(names{k});
    if v > thr.(names{k}), bad{end+1} = names{k}; end %#ok<AGROW>
end
where = {};
if any(startsWith(bad, 'nearPre_')),  where{end+1} = 'right before'; end
if any(startsWith(bad, 'pre_')),      where{end+1} = 'before'; end
if any(startsWith(bad, 'nearPost_')), where{end+1} = 'right after'; end
if any(startsWith(bad, 'post_')),     where{end+1} = 'after'; end
if f.las_flatFrac > 0.05 || (f.las_clipFrac > 0.3 && f.lockGain < 0.5), where{end+1} = 'during'; end
noiseTxt = '';
if ~isempty(where)
    what = unique(regexprep(bad, '^(nearPre|nearPost|pre|post)_', ''));
    noiseTxt = sprintf('noise %s laser (%s)', strjoin(where, '/'), strjoin(prettyNames(what), ', '));
end
partial = f.fracCaptured > 0 && f.fracCaptured < 0.5 || ...
          (f.lockGain > 0.3 && f.lockGain < 0.6 && f.ampRatioMed < 1.5);
switch char(lab)
    case 'keep'
        s = "increase during laser: " + resp;
        if ~isempty(noiseTxt), s = s + "; note " + noiseTxt; end
    case 'misfire'
        s = "clean trace, no increase: " + resp;
    otherwise
        parts = {};
        if ~isempty(noiseTxt), parts{end+1} = noiseTxt; end
        if f.fracCaptured > 0 && f.fracCaptured < 0.5
            parts{end+1} = 'increase in < 50% of laser period';
        elseif partial
            parts{end+1} = 'increase unclear';
        end
        if isempty(parts), parts{end+1} = 'trace quality / response borderline'; end
        s = string(strjoin(parts, '; ')) + " [" + resp + "]";
end
end

function p = prettyNames(n)
map = containers.Map( ...
    {'rrCV','rrBadFrac','pkAmpCV','wanderRel','tileSpread','maxExcursion','flatFrac'}, ...
    {'irregular RR','missed/extra beats','variable peak height','baseline wander', ...
     'variable amplitude','large excursion','flat/saturated'});
p = cellfun(@(x) map(x), n, 'UniformOutput', false);
end
