function F = extractBurstFeatures(T, t, opts)
%EXTRACTBURSTFEATURES  Per-burst ECG quality / response features.
%
%   F = extractBurstFeatures(T, t) takes the ECGRejectMat table T (one row per
%   block) and the shared time vector t (ECGRejectTimeS, seconds from block
%   onset) and returns a table F with one row per laser burst.
%
%   Windows used for every burst (onset = first laser pulse):
%       pre   : [onset-1.0, onset)           baseline
%       laser : [onset, onset+0.5+1 period]  stimulation
%       post  : [onset+0.6, onset+1.9]       recovery
%
%   Feature groups
%     * Response  - amplitude of the ECG cycle following each laser pulse
%                   relative to baseline, phase-locking of the ECG to the
%                   pulses, beat rate during the laser vs baseline.
%     * Quality   - R-peak regularity, amplitude stability, baseline wander,
%                   clipping/flat-lining and large excursions, in each window.
%
%   The label columns (userLabel) are filled from burstKeep/burstMisfire when
%   present: misfire if burstMisfire, keep if burstKeep, otherwise reject.

if nargin < 3, opts = struct; end
fs      = getOpt(opts, 'fs', 1/median(diff(t)));
preWin  = getOpt(opts, 'preWin',  [-1.0 0]);
postWin = getOpt(opts, 'postWin', [0.6 1.9]);
ampThr  = getOpt(opts, 'pulseAmpThr', 1.35);   % pulse "elevated" if cycle ptp > thr*baseline

nTot = sum(cellfun(@numel, T.burstOnsetS));
rows = cell(nTot, 1);
n = 0;
for r = 1:height(T)
    ecg   = T.ecg(r, :);
    laser = T.laser(r, :) > 0.5;
    hr    = T.HR(r, :);
    rise  = find(diff([false laser]) == 1);        % pulse onsets (samples)
    hp    = ecg - movmedian(ecg, round(0.2*fs), 'omitnan');   % remove wander
    wander = movmedian(ecg, round(0.2*fs), 'omitnan');
    onsets = T.burstOnsetS{r};
    hasLab = ismember('burstKeep', T.Properties.VariableNames);
    for b = 1:numel(onsets)
        n = n + 1;
        on  = onsets(b);
        i0  = find(t >= on - 0.005, 1);
        pul = rise(rise >= i0 - 2 & rise <= i0 + round(0.6*fs));
        if numel(pul) < 2, pul = i0 + round((0:7) * 0.0667 * fs); end
        per = round(median(diff(pul)));               % samples per pulse cycle
        s = struct();
        s.row = r; s.mouse = string(T.mouse{r}); s.day = string(T.day{r});
        s.block = T.block(r); s.burst = b; s.onsetS = on;
        s.nPulses = numel(pul);

        iPre  = idxWin(t, on + preWin);
        iLas  = pul(1) : min(pul(end) + per - 1, numel(t));
        iPost = idxWin(t, on + postWin);
        s.validFrac = mean(~isnan(ecg([iPre iLas iPost])));

        % ---------- baseline amplitude (pulse-period tiles) --------------
        ptpPre  = tilePtp(hp(iPre),  per);
        ptpPost = tilePtp(hp(iPost), per);
        base = median([ptpPre ptpPost], 'omitnan');
        if ~(base > 0), base = NaN; end
        s.basePtp = base;
        s.prePostPtpRatio = median(ptpPost,'omitnan') / median(ptpPre,'omitnan');

        % ---------- response: per-pulse cycle amplitude ------------------
        pp = nan(1, numel(pul));
        for k = 1:numel(pul)
            seg = hp(pul(k) : min(pul(k)+per-1, numel(hp)));
            pp(k) = max(seg) - min(seg);
        end
        ratio = pp / base;
        s.ampRatioMed   = median(ratio, 'omitnan');
        s.ampRatioMean  = mean(ratio, 'omitnan');
        s.ampRatioMax   = max(ratio);
        s.fracPulsesUp  = mean(ratio > ampThr);
        s.longestRunUp  = longestRun(ratio > ampThr) / numel(ratio);
        h = floor(numel(ratio)/2);
        s.ampRatio1stHalf = median(ratio(1:h), 'omitnan');
        s.ampRatio2ndHalf = median(ratio(h+1:end), 'omitnan');
        % laser-window ptp relative to the noisiest baseline tile (robust to noisy baseline)
        s.ampVsBaseP90 = median(pp,'omitnan') / prctile([ptpPre ptpPost], 90);

        % ---------- response: phase locking to pulses -------------------
        s.lockLaser = lockIndex(hp, pul, per);
        % null: same pulse train shifted into the baseline window
        shiftS = round(-0.8 * fs);
        nullPul = pul + shiftS; nullPul = nullPul(nullPul > 0);
        s.lockPre = lockIndex(hp, nullPul, per);
        s.lockGain = s.lockLaser - s.lockPre;
        % per-pulse capture: cycle matches the laser-locked template AND is enlarged
        [cc, ~] = pulseTemplateCorr(hp, pul, per);
        cc(end+1:numel(ratio)) = 0;
        cap = cc > 0.6 & ratio > 1.2;
        s.fracCaptured     = mean(cap);
        s.longestCaptured  = longestRun(cap) / numel(cap);
        s.firstCaptured    = firstTrue(cap, numel(cap) + 1) / numel(cap);
        s.lastCaptured     = lastTrue(cap) / numel(cap);
        s.lockFirstHalf    = lockIndex(hp, pul(1:floor(end/2)), per);
        s.lockSecondHalf   = lockIndex(hp, pul(floor(end/2)+1:end), per);

        % ---------- response: spectral power at pulse frequency ---------
        fLas = fs / per;
        s.pulseFreqPowRatio = bandPow(hp(iLas), fs, fLas) / ...
            max(bandPow(hp(iPre(end-numel(iLas)+1:end)), fs, fLas), eps);

        % ---------- beats & heart rate ----------------------------------
        prom = 0.35 * base;
        [pkPre,  rrPre]  = beats(hp(iPre),  fs, prom);
        [pkLas,  ~]      = beats(hp(iLas),  fs, prom);
        [pkPost, rrPost] = beats(hp(iPost), fs, prom);
        ratePre  = numel(pkPre)  / (numel(iPre)/fs);
        rateLas  = numel(pkLas)  / (numel(iLas)/fs);
        ratePost = numel(pkPost) / (numel(iPost)/fs);
        s.beatRateRatio = rateLas / mean([ratePre ratePost]);
        s.beatsInLaserPerPulse = numel(pkLas) / numel(pul);
        s.hrPre   = mean(hr(iPre),  'omitnan');
        s.hrLaser = mean(hr(idxWin(t, on + [0.2 0.7])), 'omitnan');
        s.hrPost  = mean(hr(iPost), 'omitnan');
        s.hrDelta = s.hrLaser - s.hrPre;
        s.hrDeltaRel = s.hrDelta / s.hrPre;

        % ---------- quality: pre / post / laser --------------------------
        q = qualityStats(ecg(iPre),  hp(iPre),  wander(iPre),  rrPre,  ptpPre,  fs, base);
        s = addPrefix(s, q, 'pre_');
        q = qualityStats(ecg(iPost), hp(iPost), wander(iPost), rrPost, ptpPost, fs, base);
        s = addPrefix(s, q, 'post_');
        s.las_clipFrac  = clipFrac(ecg(iLas));
        s.las_flatFrac  = flatFrac(ecg(iLas), fs);
        s.las_wanderRel = std(wander(iLas), 'omitnan') / base;
        % ---------- quality right next to the laser ----------------------
        % large artefacts directly before/after the burst are a reject reason
        % on their own, but get diluted in the longer pre/post windows
        iNearPre  = idxWin(t, on + [-0.3 0]);
        iNearPost = idxWin(t, on + [0.5 0.9]);
        s.nearPre_maxExcursion  = (max(ecg(iNearPre))  - min(ecg(iNearPre)))  / base;
        s.nearPost_maxExcursion = (max(ecg(iNearPost)) - min(ecg(iNearPost))) / base;
        s.nearPre_maxTile  = max(tilePtp(hp(iNearPre),  per)) / base;
        s.nearPost_maxTile = max(tilePtp(hp(iNearPost), per)) / base;
        s.nearPre_wanderRel  = std(wander(iNearPre),  'omitnan') / base;
        s.nearPost_wanderRel = std(wander(iNearPost), 'omitnan') / base;
        % worst of pre/post for convenience
        s.worst_rrCV       = max(s.pre_rrCV, s.post_rrCV);
        s.worst_rrBadFrac  = max(s.pre_rrBadFrac, s.post_rrBadFrac);
        s.worst_ampCV      = max(s.pre_pkAmpCV, s.post_pkAmpCV);
        s.worst_wanderRel  = max(s.pre_wanderRel, s.post_wanderRel);
        s.worst_clip       = max([s.pre_clipFrac s.post_clipFrac s.las_clipFrac]);
        s.worst_flat       = max([s.pre_flatFrac s.post_flatFrac s.las_flatFrac]);
        s.worst_tileSpread = max(s.pre_tileSpread, s.post_tileSpread);

        % ---------- label -------------------------------------------------
        if hasLab
            if T.burstMisfire{r}(b),  s.userLabel = "misfire";
            elseif T.burstKeep{r}(b), s.userLabel = "keep";
            else,                     s.userLabel = "reject";
            end
        else
            s.userLabel = "";
        end
        rows{n} = s;
    end
end
F = struct2table([rows{1:n}]');
F.userLabel = categorical(F.userLabel, ["keep" "misfire" "reject"]);
end

% =====================================================================
function v = getOpt(o, f, d)
if isfield(o, f), v = o.(f); else, v = d; end
end

function idx = idxWin(t, w)
idx = find(t >= w(1) & t < w(2));
end

function p = tilePtp(x, L)
n = floor(numel(x) / L);
p = nan(1, n);
for k = 1:n
    seg = x((k-1)*L + (1:L));
    if mean(isnan(seg)) < 0.5, p(k) = max(seg) - min(seg); end
end
end

function L = longestRun(m)
L = 0; c = 0;
for k = 1:numel(m)
    if m(k), c = c + 1; L = max(L, c); else, c = 0; end
end
end

function k = firstTrue(m, d)
k = find(m, 1); if isempty(k), k = d; end
end

function k = lastTrue(m)
k = find(m, 1, 'last'); if isempty(k), k = 0; end
end

function [cc, tmpl] = pulseTemplateCorr(x, pul, per)
% correlation of each post-pulse cycle with the median laser-locked template
pul = pul(pul + per - 1 <= numel(x));
cc = zeros(1, numel(pul)); tmpl = [];
if numel(pul) < 3, return; end
M = zeros(per, numel(pul));
for k = 1:numel(pul), M(:, k) = x(pul(k) + (0:per-1)); end
if any(isnan(M(:))), return; end
tmpl = median(M, 2);
for k = 1:numel(pul)
    % leave-one-out template so a single big cycle can't match itself
    tk = median(M(:, setdiff(1:numel(pul), k)), 2);
    c = corrcoef(M(:, k), tk); cc(k) = c(1, 2);
end
end

function li = lockIndex(x, pul, per)
% mean pairwise correlation of the ECG segments following each pulse
pul = pul(pul + per - 1 <= numel(x));
if numel(pul) < 3, li = NaN; return; end
M = zeros(per, numel(pul));
for k = 1:numel(pul), M(:, k) = x(pul(k) + (0:per-1)); end
if any(isnan(M(:))), li = NaN; return; end
C = corr(M);
li = mean(C(triu(true(size(C)), 1)));
end

function p = bandPow(x, fs, f0)
x = x(~isnan(x)); x = x - mean(x);
if numel(x) < 16, p = NaN; return; end
nfft = 2^nextpow2(numel(x) * 4);
X = abs(fft(x .* hann(numel(x))', nfft)).^2;
f = (0:nfft-1) * fs / nfft;
p = sum(X(f >= f0 - 2 & f <= f0 + 2));
end

function [pk, rr] = beats(x, fs, prom)
pk = []; rr = [];
if all(isnan(x)) || ~(prom > 0), return; end
x(isnan(x)) = 0;
[~, pk] = findpeaks(x, 'MinPeakDistance', round(0.045*fs), 'MinPeakProminence', prom);
rr = diff(pk) / fs;
end

function q = qualityStats(raw, hp, wan, rr, tiles, fs, base)
if numel(rr) >= 3
    q.rrCV = std(rr) / mean(rr);
    q.rrBadFrac = mean(rr < 0.7*median(rr) | rr > 1.4*median(rr));
else
    q.rrCV = 1; q.rrBadFrac = 1;
end
x = hp; x(isnan(x)) = 0;
[pa, ~] = findpeaks(x, 'MinPeakDistance', round(0.045*fs), 'MinPeakProminence', 0.35*base);
if numel(pa) >= 3, q.pkAmpCV = std(pa) / mean(abs(pa)); else, q.pkAmpCV = 1; end
q.nBeatsPerS   = numel(pa) / (numel(hp)/fs);
q.wanderRel    = std(wan, 'omitnan') / base;
q.clipFrac     = clipFrac(raw);
q.flatFrac     = flatFrac(raw, fs);
q.tileSpread   = (prctile(tiles, 90) - prctile(tiles, 10)) / base;
q.maxExcursion = (max(raw) - min(raw)) / base;
end

function c = clipFrac(x)
% amplifier rails sit around -0.3 and +3.9 V in these recordings
c = mean(x >= 3.8 | x <= -0.15, 'omitnan');
end

function f = flatFrac(x, fs)
% fraction of samples in runs of >= 15 ms with almost no change (saturation / dropout)
d = abs(diff(x)) < 0.01;
runLen = round(0.015 * fs);
m = conv(double(d), ones(1, runLen), 'same') >= runLen;
f = mean(m);
end

function s = addPrefix(s, q, p)
fn = fieldnames(q);
for k = 1:numel(fn), s.([p fn{k}]) = q.(fn{k}); end
end
