%% make_paper_figures_spectral.m
% ==============================================================
% Publication Figures 3 and 4 (Standard Spectral Baseline Setup)
%
% Standard baseline parameters (aligned with Comment 5 convergence suite):
%   PDE:  d(psi)/dt = alpha * Lap(psi) + beta * psi * ln|psi|
%                     + gamma * psi * (ln|psi|)^N - V_ext^* * psi
%   N = 2, alpha = 1 + i, beta = -2 + 2i, gamma = 4 - 0.6i, V_ext^* = 0
%   Domain: [-15, 15]^2 (L = 30), No-flux (homogeneous Neumann) BCs
%   Solver: 2D DCT-I Cosine Spectral + 2nd-Order Strang Splitting
%   Grid:   257 x 257, dt = 0.002, T_end = 200, eps_mask = 1e-16
%   IC:     psi(r,theta,0) = tanh(r / 1.5) * exp(i * theta), psi(0,0,0) = 0
%
% Workflow:
%   1. Checks whether spectral Main (eps = 0) and Twin (eps = 1e-8)
%      result.mat files exist in dataRootDir.
%   2. If missing (or forceRerunSimulation = true), runs both trajectories
%      simultaneously (~1 min via precomputed 1D DCT-I propagator) and
%      saves standard result.mat files with checkpoints, Fs = 5 probes,
%      and sub-grid topological defect coordinates.
%   3. Generates and exports publication-grade Figure 3 and Figure 4
%      (.pdf, .png, .tif, .fig) plus diagnostic .csv/.mat tables.
% ==============================================================

clear;
clc;
close all;

%% -------------------- Mode & Path Settings --------------------
scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir)
    scriptDir = pwd;
end

% Output folder storing cached result.mat files and exported figures
dataRootDir = fullfile(scriptDir, 'spectral_T200_N257_dt2e-3');

% Set true to force re-running the spectral simulation even if .mat exists
forceRerunSimulation = false;

% DCT-I linear-step implementation:
%   'matrix' : Precomputed involutory 1D DCT-I propagator (~1 min total,
%              verified < 1e-14 against 512x512 even-extension FFT2)
%   'fft2'   : Explicit 512x512 even-extension FFT2 (~25 min total)
dctBackend = 'matrix';

% Legend style for Figure 4(a,b):
%   true  : Clean 2-item legend matching the manuscript screenshot (Fig. 4)
%   false : Full 4-item legend with threshold/mean/slope reference lines
minimalLegendStyle = true;

%% -------------------- Standard Spectral Parameters --------------------
simCfg = struct();
simCfg.N_order    = 2;
simCfg.alpha      = 1 + 1i;
simCfg.beta       = -2 + 2i;
simCfg.gamma      = 4 - 0.6i;
simCfg.V_ext_conj = 0;

simCfg.L          = 30.0;          % Domain [-15, 15]^2
simCfg.M          = 257;           % 257 x 257 grid (dx = 30/256 = 0.1171875)
simCfg.dt         = 0.002;         % Strang splitting step
simCfg.T_end      = 200.0;         % Total evolution time
simCfg.dtDiag     = 0.2;           % Diagnostic sampling interval (Fs = 5)
simCfg.epsMask    = 1e-16;         % Core zero-amplitude regularization mask
simCfg.rCore      = 1.5;           % Initial core width in tanh(r / rCore)

simCfg.epsTwin    = 1e-8;          % Multiplicative perturbation amplitude
simCfg.rngSeed    = 2026;          % Deterministic RNG seed for twin run
simCfg.probeTarget = [5.0, 2.5];   % Off-axis bulk probe target (x_p, y_p)

% Rich set of saved checkpoints (any 5 can be chosen in snapTimes below!)
simCfg.checkpointTimes = [0, 10, 25, 40, 50, 60, 65, 75, 85, ...
                          100, 125, 150, 175, 200];

%% -------------------- Paths for Main & Twin Runs --------------------
eps0Dir  = fullfile(dataRootDir, 'eps0_seed2026_L30_N257_dt0.002_T200');
eps1Dir  = fullfile(dataRootDir, 'eps1e-08_seed2026_L30_N257_dt0.002_T200');
eps0File = fullfile(eps0Dir, 'result.mat');
eps1File = fullfile(eps1Dir, 'result.mat');
outDir   = fullfile(dataRootDir, 'paper_figures');

if ~exist(outDir, 'dir')
    mkdir(outDir);
end

if forceRerunSimulation || ~isfile(eps0File) || ~isfile(eps1File)
    run_spectral_twin_study(simCfg, eps0Dir, eps1Dir, dctBackend);
else
    fprintf('Found cached spectral result.mat files (skipping simulation):\n');
    fprintf('  Main: %s\n  Twin: %s\n', eps0File, eps1File);
end

%% -------------------- Snapshot & Diagnostic Settings --------------------
% Choose any 5 times from simCfg.checkpointTimes (instant re-plot!)
snapTimes = [10, 25, 85, 100, 200];

snapTimeTolerance = 1e-6;
diagTimeTolerance = 1e-8;
manualCheckpointTimes = [];
manualX = [];
manualY = [];

% Probe-separation thresholds
noiseLevel = 1e-10;
satLevel   = 1.0;
minFitSamples = 5;

%% -------------------- Export & Graphic Settings --------------------
exportTiff = true;
tiffDPI    = 1000;
pngDPI     = 300;

fontName       = 'Times New Roman';
fontSize       = 11;
titleFontSize  = 10.5;
legendFontSize = 8.5;

snapFontSize  = 10.5;
snapTitleSize = 10.5;

curveLineWidth = 1.6;
axisLineWidth  = 0.8;
markerSize     = 3;

black = [0.10, 0.10, 0.10];
blue  = [0.00, 0.35, 0.70];
red   = [0.78, 0.15, 0.15];

%% -------------------- Load Spectral Result Files --------------------
S0 = load(eps0File);
S1 = load(eps1File);

assert(isfield(S0, 'R') && isstruct(S0.R) && isscalar(S0.R), ...
    'Main file must contain a scalar structure R.');
assert(isfield(S1, 'R') && isstruct(S1.R) && isscalar(S1.R), ...
    'Twin file must contain a scalar structure R.');

R = S0.R;
if isfield(S0, 'Q') && isstruct(S0.Q) && isscalar(S0.Q)
    Q = S0.Q;
else
    Q = struct();
end

%% -------------------- Decode Checkpoints --------------------
[checkpointTimes, checkpointFields, checkpointSource] = ...
    decode_checkpoints(R, Q, manualCheckpointTimes);

fprintf('\nCheckpoint time source: %s\n', checkpointSource);
fprintf('Available snapshot times: %s\n', mat2str(checkpointTimes(:).', 6));

nSnap = numel(snapTimes);
snapCell = cell(1, nSnap);
ampMin = Inf;
ampMax = -Inf;

for i = 1:nSnap
    snapCell{i} = snapshot_at( ...
        checkpointTimes, checkpointFields, snapTimes(i), snapTimeTolerance);
    amplitude = abs(snapCell{i});
    assert(all(isfinite(amplitude(:))), ...
        'Snapshot at t=%g contains nonfinite values.', snapTimes(i));
    ampMin = min(ampMin, min(amplitude(:)));
    ampMax = max(ampMax, max(amplitude(:)));
end

[ny, nx] = size(snapCell{1});
[xg, yg] = spatial_coordinates(Q, nx, ny, manualX, manualY);

if isfield(S0, 'defectRows')
    defectMat = as_defect_matrix(S0.defectRows);
elseif isfield(R, 'defectRows')
    defectMat = as_defect_matrix(R.defectRows);
else
    defectMat = zeros(0, 4);
end

%% =============================================================
% Figure 3: Amplitude and Phase Snapshots
% ==============================================================
fig3 = figure( ...
    'Color', 'w', ...
    'Units', 'centimeters', ...
    'Position', [2, 2, 19, 10.2], ...
    'Renderer', 'painters', ...
    'Name', 'Figure 3', ...
    'NumberTitle', 'off');

assert(nSnap == 5, 'This Figure 3 layout expects five snapshot times.');

x0     = 0.090;
colW   = 0.143;
colGap = 0.019;

rowTop = 0.580;
rowBot = 0.130;
rowH   = 0.310;

cbX = x0 + nSnap*colW + (nSnap-1)*colGap + 0.022;
cbW = 0.016;

ampSpan = ampMax - ampMin;
if ampSpan <= 0
    ampPad = max(1e-6, 0.02 * max(1, abs(ampMax)));
else
    ampPad = 0.02 * ampSpan;
end

% Include 0 at the bottom of the amplitude colorbar to show vortex cores clearly
ampRange   = [0, max(1.05, ampMax + ampPad)];
phaseRange = [-pi, pi];

amplitudeMap = parula(256);
phaseMap     = hsv(256);

ax3  = gobjects(2, nSnap);
pos3 = cell(2, nSnap);

xTicks = spatial_ticks(xg);
yTicks = spatial_ticks(yg);
snapDefectCounts = zeros(1, nSnap);

for i = 1:nSnap
    tNow = snapTimes(i);
    if ~isempty(defectMat)
        snapDefectCounts(i) = sum(abs(defectMat(:,1) - tNow) <= snapTimeTolerance);
    end

    % ---------------- Amplitude (top row) ----------------
    pos3{1,i} = [x0 + (i-1)*(colW + colGap), rowTop, colW, rowH];
    ax3(1,i) = axes('Parent', fig3, 'Units', 'normalized', 'Position', pos3{1,i});

    imagesc(ax3(1,i), xg, yg, abs(snapCell{i}));
    set(ax3(1,i), 'YDir', 'normal');
    axis(ax3(1,i), 'image');
    colormap(ax3(1,i), amplitudeMap);
    caxis(ax3(1,i), ampRange);

    set(ax3(1,i), 'XTick', xTicks, 'YTick', yTicks, 'XTickLabel', []);
    styleAxes(ax3(1,i), fontName, snapFontSize, axisLineWidth);

    if i == 1
        ylabel(ax3(1,i), '$y$', 'Interpreter', 'latex', 'FontSize', snapFontSize);
    else
        set(ax3(1,i), 'YTickLabel', []);
    end

    hold(ax3(1,i), 'on');
    draw_defects(ax3(1,i), defectMat, tNow, snapTimeTolerance, red, markerSize + 2);
    hold(ax3(1,i), 'off');

    centeredTitle(ax3(1,i), sprintf('$t=%g$', tNow), snapTitleSize);

    % ---------------- Phase (bottom row) ----------------
    pos3{2,i} = [x0 + (i-1)*(colW + colGap), rowBot, colW, rowH];
    ax3(2,i) = axes('Parent', fig3, 'Units', 'normalized', 'Position', pos3{2,i});

    imagesc(ax3(2,i), xg, yg, angle(snapCell{i}));
    set(ax3(2,i), 'YDir', 'normal');
    axis(ax3(2,i), 'image');
    colormap(ax3(2,i), phaseMap);
    caxis(ax3(2,i), phaseRange);

    set(ax3(2,i), 'XTick', xTicks, 'YTick', yTicks);
    styleAxes(ax3(2,i), fontName, snapFontSize, axisLineWidth);

    if i == 1
        ylabel(ax3(2,i), '$y$', 'Interpreter', 'latex', 'FontSize', snapFontSize);
    else
        set(ax3(2,i), 'YTickLabel', []);
    end

    xlabel(ax3(2,i), '$x$', 'Interpreter', 'latex', 'FontSize', snapFontSize);

    hold(ax3(2,i), 'on');
    draw_defects(ax3(2,i), defectMat, tNow, snapTimeTolerance, red, markerSize + 2);
    hold(ax3(2,i), 'off');
end

% ---------------- Shared Colorbars ----------------
cb1 = colorbar(ax3(1,1), 'eastoutside');
set(cb1, ...
    'Units', 'normalized', ...
    'Color', 'k', ...
    'LineWidth', axisLineWidth, ...
    'TickDirection', 'in', ...
    'FontName', fontName, ...
    'FontSize', snapFontSize, ...
    'TickLabelInterpreter', 'latex');
cb1.Limits = ampRange;
cb1.Label.Interpreter = 'latex';
cb1.Label.String = '$|\psi|$';
cb1.Label.FontSize = snapFontSize;

cb2 = colorbar(ax3(2,1), 'eastoutside');
set(cb2, ...
    'Units', 'normalized', ...
    'Color', 'k', ...
    'LineWidth', axisLineWidth, ...
    'TickDirection', 'in', ...
    'FontName', fontName, ...
    'FontSize', snapFontSize, ...
    'TickLabelInterpreter', 'latex');
cb2.Limits = phaseRange;
cb2.Ticks = [-pi, 0, pi];
cb2.TickLabels = {'$-\pi$', '$0$', '$\pi$'};
cb2.Label.Interpreter = 'latex';
cb2.Label.String = '$\arg\psi$';
cb2.Label.FontSize = snapFontSize;

for i = 1:nSnap
    set(ax3(1,i), 'Position', pos3{1,i});
    set(ax3(2,i), 'Position', pos3{2,i});
end
drawnow;

ampBox   = actualPlotBoxNormalized(ax3(1,1));
phaseBox = actualPlotBoxNormalized(ax3(2,1));

set(cb1, 'Position', [cbX, ampBox(2), cbW, ampBox(4)]);
set(cb2, 'Position', [cbX, phaseBox(2), cbW, phaseBox(4)]);

for i = 1:nSnap
    set(ax3(1,i), 'Position', pos3{1,i});
    set(ax3(2,i), 'Position', pos3{2,i});
end

axLabel = axes( ...
    'Parent', fig3, ...
    'Units', 'normalized', ...
    'Position', [0, 0, 1, 1], ...
    'XLim', [0, 1], 'YLim', [0, 1], ...
    'Visible', 'off', 'Color', 'none', 'HandleVisibility', 'off');

hAmplitudeLabel = text( ...
    axLabel, 0.022, ampBox(2) + ampBox(4)/2, 'Amplitude', ...
    'Rotation', 90, 'Interpreter', 'none', ...
    'FontName', fontName, 'FontSize', snapFontSize, ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');

hPhaseLabel = text( ...
    axLabel, 0.022, phaseBox(2) + phaseBox(4)/2, 'Phase', ...
    'Rotation', 90, 'Interpreter', 'none', ...
    'FontName', fontName, 'FontSize', snapFontSize, ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');

%% =============================================================
% Quantitative Diagnostics (Figure 4)
% ==============================================================
[tMain, probeMain] = read_probe(R, 'Main');
[tTwin, probeTwin] = read_probe(S1.R, 'Twin');

[matched, twinIndex] = ismembertol( ...
    tMain, tTwin, diagTimeTolerance, 'DataScale', 1);

tDiag  = tMain(matched);
probe0 = probeMain(matched);
probe1 = probeTwin(twinIndex(matched));

dtMain = regular_interval(tMain, 'Main diagnostic time');
Delta  = abs(probe0 - probe1);
nUse   = numel(tDiag);

% Contiguous growth window in (noiseLevel, satLevel)
admissibleMask = isfinite(Delta) & (Delta > noiseLevel) & (Delta < satLevel);
fitMask      = false(nUse, 1);
slopeFit     = NaN;
fitIntercept = NaN;
fitTimes     = [NaN, NaN];
deltaWinStart = NaN;
deltaWinEnd   = NaN;
lambdaWinEnd  = NaN;

runs = time_contiguous_runs(admissibleMask, tDiag, dtMain);
if ~isempty(runs)
    runLengths = runs(:,2) - runs(:,1) + 1;
    [bestLength, bestRun] = max(runLengths);
    if bestLength >= minFitSamples
        i1 = runs(bestRun, 1);
        i2 = runs(bestRun, 2);
        fitMask(i1:i2) = true;

        tt   = tDiag(fitMask);
        logD = log(Delta(fitMask));
        pFit = polyfit(tt, logD, 1);

        slopeFit      = pFit(1);
        fitIntercept  = pFit(2);
        fitTimes      = [tt(1), tt(end)];
        deltaWinStart = Delta(i1);
        deltaWinEnd   = Delta(i2);
    end
end

% Finite-time separation exponent: lambda_p(t) = ln[Delta(t)/Delta(tRef)] / (t - tRef)
lambdaFT         = NaN(nUse, 1);
tRef             = NaN;
deltaRef         = NaN;
lambdaWindowMean = NaN;

iRef = find(isfinite(Delta) & Delta > noiseLevel, 1, 'first');
if ~isempty(iRef)
    tRef     = tDiag(iRef);
    deltaRef = Delta(iRef);

    lambdaMask = isfinite(Delta) & (Delta > 0) & (tDiag > tRef);
    lambdaFT(lambdaMask) = ...
        (log(Delta(lambdaMask)) - log(deltaRef)) ./ (tDiag(lambdaMask) - tRef);

    selectedLambda = fitMask & isfinite(lambdaFT);
    idxMean = find(selectedLambda);
    if numel(idxMean) >= 2
        tm = tDiag(idxMean);
        lambdaWindowMean = trapz(tm, lambdaFT(idxMean)) / (tm(end) - tm(1));
        lambdaWinEnd     = lambdaFT(idxMean(end));
    end
end

% Main-probe one-sided Hann-windowed PSD
[freq, psdValue, Fs] = probe_psd(probeMain, dtMain);

% Single-defect tip positions & horizontal velocity
[Xtip, Ytip, Ttip, Vx, nSingle, nObserved] = tip_diagnostics(defectMat, dtMain);
velMask = isfinite(Xtip) & isfinite(Vx);

%% -------------------- Render Figure 4 --------------------
fig4 = figure( ...
    'Color', 'w', ...
    'Units', 'centimeters', ...
    'Position', [2, 2, 19, 15.2], ...
    'Renderer', 'painters', ...
    'Name', 'Figure 4', ...
    'NumberTitle', 'off');

axesPositions = [ ...
    0.095, 0.600, 0.240, 0.300; ...
    0.430, 0.600, 0.240, 0.300; ...
    0.095, 0.120, 0.240, 0.300; ...
    0.430, 0.120, 0.240, 0.300; ...
    0.770, 0.120, 0.200, 0.780];

timeLimits = [tDiag(1), tDiag(end)];
timeTicks  = niceTicks(timeLimits, 4);

% ---------------- (a) Twin separation ----------------
axA = axes('Parent', fig4, 'Units', 'normalized', 'Position', axesPositions(1,:));
hold(axA, 'on');

deltaPlot = Delta;
deltaPlot(deltaPlot <= 0) = NaN;
hA1 = plot(axA, tDiag, deltaPlot, '-', 'Color', black, 'LineWidth', curveLineWidth);

selectedDelta = NaN(size(Delta));
selectedDelta(fitMask) = Delta(fitMask);
hA2 = plot(axA, tDiag, selectedDelta, '-', 'Color', blue, 'LineWidth', curveLineWidth);

if ~minimalLegendStyle
    hA3 = plot(axA, timeLimits, satLevel*[1, 1], '--', 'Color', red, 'LineWidth', 1);
    hA4 = plot(axA, timeLimits, noiseLevel*[1, 1], ':', 'Color', blue, 'LineWidth', 1);
end

set(axA, 'YScale', 'log');
positiveDelta = Delta(isfinite(Delta) & Delta > 0);
if isempty(positiveDelta)
    separationLimits = [noiseLevel/10, satLevel*10];
else
    separationLimits = [ ...
        min(noiseLevel/3, min(positiveDelta)/2), ...
        max(satLevel*8, max(positiveDelta)*2.5)];
end

xlim(axA, timeLimits);
ylim(axA, separationLimits);
set(axA, 'XTick', timeTicks);

xlabel(axA, '$t$', 'Interpreter', 'latex', 'FontSize', fontSize);
ylabel(axA, '$\Delta(t)$', 'Interpreter', 'latex', 'FontSize', fontSize);
styleAxes(axA, fontName, fontSize, axisLineWidth);
panelTitle(axA, '(a) Twin separation', titleFontSize);

if minimalLegendStyle
    legend(axA, [hA1, hA2], ...
        {'Probe separation', 'Selected fit window'}, ...
        'Interpreter', 'none', 'FontName', fontName, ...
        'FontSize', legendFontSize, 'Location', 'southeast', 'Box', 'off');
else
    legend(axA, [hA1, hA2, hA3, hA4], ...
        {'Probe separation', 'Selected fit window', ...
         'Upper threshold', 'Lower threshold'}, ...
        'Interpreter', 'none', 'FontName', fontName, ...
        'FontSize', legendFontSize, 'Location', 'southeast', 'Box', 'off');
end
hold(axA, 'off');

% ---------------- (b) Finite-time separation exponent ----------------
axB = axes('Parent', fig4, 'Units', 'normalized', 'Position', axesPositions(2,:));
hold(axB, 'on');

hB = gobjects(0);
labelsB = {};

if any(isfinite(lambdaFT))
    hB(end+1) = plot(axB, tDiag, lambdaFT, '-', ...
        'Color', black, 'LineWidth', curveLineWidth);
    labelsB{end+1} = '$\lambda(t)$';

    highlightedLambda = NaN(size(lambdaFT));
    highlightedLambda(fitMask) = lambdaFT(fitMask);
    if any(isfinite(highlightedLambda))
        hB(end+1) = plot(axB, tDiag, highlightedLambda, '-', ...
            'Color', blue, 'LineWidth', curveLineWidth);
        labelsB{end+1} = 'Selected fit window';
    end

    if ~minimalLegendStyle
        if isfinite(lambdaWindowMean)
            hB(end+1) = plot(axB, fitTimes, lambdaWindowMean*[1, 1], '--', ...
                'Color', red, 'LineWidth', 1);
            labelsB{end+1} = sprintf('$\\bar{\\lambda}=%.3f$', lambdaWindowMean);
        end
        if isfinite(slopeFit)
            hB(end+1) = plot(axB, fitTimes, slopeFit*[1, 1], ':', ...
                'Color', blue, 'LineWidth', 1.3);
            labelsB{end+1} = sprintf('fit slope $=%.3f$', slopeFit);
        end
    end

    lambdaLimits = padded_limits([lambdaFT; lambdaWindowMean; slopeFit; 0], 0.12);
    ylim(axB, lambdaLimits);
    set(axB, 'YTick', niceTicks(lambdaLimits, 4));

    legend(axB, hB, labelsB, ...
        'Interpreter', 'latex', 'FontName', fontName, ...
        'FontSize', legendFontSize, 'Location', 'southeast', 'Box', 'off');
else
    ylim(axB, [-1, 1]);
    panel_message(axB, 'No reliable separation reference');
end

ylim(axB, [-1.5, 1])
set(axB, 'YTick', [-1 0 1]);

xlim(axB, timeLimits);
set(axB, 'XTick', timeTicks);
xlabel(axB, '$t$', 'Interpreter', 'latex', 'FontSize', fontSize);
ylabel(axB, '$\lambda(t)$', 'Interpreter', 'latex', 'FontSize', fontSize);
styleAxes(axB, fontName, fontSize, axisLineWidth);
panelTitle(axB, '(b) Finite-time separation exponent', titleFontSize);
hold(axB, 'off');

% ---------------- (c) Tip positions ----------------
axC = axes('Parent', fig4, 'Units', 'normalized', 'Position', axesPositions(3,:));
if isempty(Xtip)
    panel_message(axC, 'No single-defect observations');
else
    plot(axC, Xtip, Ytip, '.', 'Color', black, 'MarkerSize', markerSize + 3);
end

tipLimit  = max(abs([xg(:); yg(:)]));
tipLimit  = max(tipLimit, finite_abs_max([Xtip; Ytip]));
tipLimit  = max(1e-6, 1.03 * tipLimit);
tipLimits = [-tipLimit, tipLimit];

xlim(axC, tipLimits);
ylim(axC, tipLimits);
set(axC, 'XTick', spatial_ticks(xg), 'YTick', spatial_ticks(yg));

xlabel(axC, '$X$', 'Interpreter', 'latex', 'FontSize', fontSize);
ylabel(axC, '$Y$', 'Interpreter', 'latex', 'FontSize', fontSize);
styleAxes(axC, fontName, fontSize, axisLineWidth);
panelTitle(axC, '(c) Tip positions', titleFontSize);

text(axC, 0.04, 0.96, ...
    sprintf('%d single-defect observations', nSingle), ...
    'Units', 'normalized', 'Interpreter', 'none', ...
    'FontName', fontName, 'FontSize', legendFontSize, ...
    'VerticalAlignment', 'top');

% ---------------- (d) Phase portrait ----------------
axD = axes('Parent', fig4, 'Units', 'normalized', 'Position', axesPositions(4,:));
if any(velMask)
    plot(axD, Xtip(velMask), Vx(velMask), '.', ...
        'Color', red, 'MarkerSize', markerSize + 3);
    xlim(axD, padded_limits(Xtip(velMask), 0.12));
    ylim(axD, padded_limits(Vx(velMask), 0.12));
else
    xlim(axD, tipLimits);
    ylim(axD, [-1, 1]);
    panel_message(axD, 'Insufficient consecutive tip samples');
end

set(axD, ...
    'XTick', niceTicks(xlim(axD), 4), ...
    'YTick', niceTicks(ylim(axD), 4));
xlabel(axD, '$X$', 'Interpreter', 'latex', 'FontSize', fontSize);
ylabel(axD, '$\dot{X}$', 'Interpreter', 'latex', 'FontSize', fontSize);
styleAxes(axD, fontName, fontSize, axisLineWidth);
panelTitle(axD, '(d) Phase portrait', titleFontSize);

% ---------------- (e) Power spectrum ----------------
axE = axes('Parent', fig4, 'Units', 'normalized', 'Position', axesPositions(5,:));
psdPlot = psdValue;
psdPlot(psdPlot <= 0) = NaN;

plot(axE, freq, psdPlot, '-', 'Color', blue, 'LineWidth', 1);
set(axE, 'YScale', 'log');
xlim(axE, [0, Fs/2]);

positivePSD = psdValue(isfinite(psdValue) & psdValue > 0);
if isempty(positivePSD)
    ylim(axE, [1e-16, 1]);
    panel_message(axE, 'Zero probe spectrum');
else
    ylim(axE, [max(realmin, min(positivePSD)/3), max(positivePSD)*3]);
end

set(axE, 'XTick', niceTicks([0, Fs/2], 4));
xlabel(axE, '$f$', 'Interpreter', 'latex', 'FontSize', fontSize);
ylabel(axE, '$S(f)$', 'Interpreter', 'latex', 'FontSize', fontSize);
styleAxes(axE, fontName, fontSize, axisLineWidth);
panelTitle(axE, '(e) Power spectrum', titleFontSize);

%% -------------------- Save Plotted Diagnostic Tables --------------------
diagnosticTable = table( ...
    tDiag, probe0, probe1, Delta, fitMask, lambdaFT, ...
    'VariableNames', { ...
    't', 'MainProbe', 'TwinProbe', 'ProbeSeparation', ...
    'SelectedFitWindow', 'FiniteTimeSeparationExponent'});
writetable(diagnosticTable, fullfile(outDir, 'Fig4_separation_diagnostics.csv'));

psdTable = table(freq, psdValue, 'VariableNames', {'Frequency', 'PSD'});
writetable(psdTable, fullfile(outDir, 'Fig4_probe_PSD.csv'));

tipTable = table(Ttip, Xtip, Ytip, Vx, ...
    'VariableNames', {'t', 'X', 'Y', 'VelocityX'});
writetable(tipTable, fullfile(outDir, 'Fig4_tip_diagnostics.csv'));

save(fullfile(outDir, 'Fig4_diagnostic_parameters.mat'), ...
    'noiseLevel', 'satLevel', 'minFitSamples', ...
    'tRef', 'deltaRef', 'fitTimes', 'slopeFit', 'fitIntercept', ...
    'lambdaWindowMean', 'lambdaWinEnd', 'deltaWinStart', 'deltaWinEnd', ...
    'dtMain', 'Fs');

save(fullfile(outDir, 'Fig3_snapshot_parameters.mat'), ...
    'snapTimes', 'snapDefectCounts', 'checkpointTimes', ...
    'checkpointSource', 'xg', 'yg', 'ampRange', 'phaseRange');

%% -------------------- Final Layout Synchronization --------------------
drawnow;
for i = 1:nSnap
    set(ax3(1,i), 'Position', pos3{1,i});
    set(ax3(2,i), 'Position', pos3{2,i});
end
drawnow;

ampBox   = actualPlotBoxNormalized(ax3(1,1));
phaseBox = actualPlotBoxNormalized(ax3(2,1));

set(cb1, 'Position', [cbX, ampBox(2), cbW, ampBox(4)]);
set(cb2, 'Position', [cbX, phaseBox(2), cbW, phaseBox(4)]);
set(hAmplitudeLabel, 'Position', [0.022, ampBox(2) + ampBox(4)/2, 0]);
set(hPhaseLabel,     'Position', [0.022, phaseBox(2) + phaseBox(4)/2, 0]);
drawnow;

%% -------------------- Export Figures --------------------
export_figure(fig3, outDir, 'Fig3', exportTiff, tiffDPI, pngDPI);
export_figure(fig4, outDir, 'Fig4', exportTiff, tiffDPI, pngDPI);

%% -------------------- Ready-to-Use Manuscript Summary --------------------
fprintf('\n==============================================================\n');
fprintf('Figures 3 & 4 exported to:\n  %s\n', outDir);
fprintf('--------------------------------------------------------------\n');
fprintf('EXACT NUMBERS FOR MANUSCRIPT & RESPONSE TO COMMENT 4:\n');
fprintf('  Grid & domain      : %d x %d, L = %g ([-%g, %g]^2), dt = %g\n', ...
    nx, ny, simCfg.L, simCfg.L/2, simCfg.L/2, simCfg.dt);
fprintf('  Snapshot times     : %s\n', mat2str(snapTimes));
fprintf('  Defects per snap   : %s\n', mat2str(snapDefectCounts));
fprintf('  Reference time     : t_Ref = %g, Delta(t_Ref) = %.3e\n', ...
    tRef, deltaRef);
fprintf('  Selected window    : t in [%.1f, %.1f] (%d samples)\n', ...
    fitTimes(1), fitTimes(2), sum(fitMask));
fprintf('  Delta growth       : %.3e -> %.3f by t = %.1f\n', ...
    deltaWinStart, deltaWinEnd, fitTimes(2));
fprintf('  lambda_p(t_end)    : %.3f (at t = %.1f)\n', ...
    lambdaWinEnd, fitTimes(2));
fprintf('  Window mean lambda : %.3f (LSRE fit slope = %.3f)\n', ...
    lambdaWindowMean, slopeFit);
fprintf('  Single-defect tips : %d observations (%d finite dX/dt points)\n', ...
    nSingle, sum(velMask));
fprintf('  Probe PSD sampling : dt_diag = %g, Fs = %g\n', dtMain, Fs);
fprintf('==============================================================\n');


%% =====================================================================
%  SPECTRAL SOLVER ENGINE (2D DCT-I + 2nd-Order Strang Splitting)
% ======================================================================
function run_spectral_twin_study(cfg, eps0Dir, eps1Dir, dctBackend)
    if ~exist(eps0Dir, 'dir'), mkdir(eps0Dir); end
    if ~exist(eps1Dir, 'dir'), mkdir(eps1Dir); end

    M  = cfg.M;
    L  = cfg.L;
    dt = cfg.dt;
    nSteps     = round(cfg.T_end / dt);
    diagStride = round(cfg.dtDiag / dt);

    assert(abs(nSteps * dt - cfg.T_end) < 1e-12, ...
        'T_end must be an integer multiple of dt.');
    assert(abs(diagStride * dt - cfg.dtDiag) < 1e-12, ...
        'dtDiag must be an integer multiple of dt.');

    xg = linspace(-L/2, L/2, M);
    yg = linspace(-L/2, L/2, M);
    dx = L / (M - 1);
    [Xg, Yg] = meshgrid(xg, yg);

    % ---- Exact 1D DCT-I operator & linear half-step propagator ----
    idx = (0:M-1);
    w   = ones(1, M);
    w(1) = 0.5;
    w(end) = 0.5;
    C_dct1 = sqrt(2 / (M - 1)) * cos(pi * (idx.' * idx) / (M - 1)) .* w;
    assert(norm(C_dct1 * C_dct1 - eye(M), 'fro') < 1e-12, ...
        '1D DCT-I involution check failed.');

    k1d    = (pi / L) * idx;
    d_half = exp(-cfg.alpha * (dt / 2) * (k1d(:) .^ 2));
    E_half = C_dct1 * (d_half .* C_dct1);
    E_half_T = E_half.';

    % Even-extension FFT2 kernel (used for startup cross-check or 'fft2' mode)
    Next   = 2 * (M - 1);
    k_ext  = (pi / L) * [0:(M-1), -(M-2):-1];
    [Kxe, Kye] = meshgrid(k_ext, k_ext);
    E_fft2_half = exp(-cfg.alpha * (dt / 2) * (Kxe.^2 + Kye.^2));

    % ---- Initial condition: psi(r,theta,0) = tanh(r / 1.5) * exp(i*theta) ----
    Rg = hypot(Xg, Yg);
    Tg = atan2(Yg, Xg);
    psi0 = tanh(Rg / cfg.rCore) .* exp(1i * Tg);
    psi0(Rg == 0) = 0;

    % Cross-verify matrix DCT-I vs 512x512 even-extension FFT2 at startup
    testMat  = E_half * psi0 * E_half_T;
    testFft2 = lin_half_fft2(psi0, E_fft2_half, M);
    relDiff  = norm(testMat(:) - testFft2(:)) / norm(testFft2(:));
    assert(relDiff < 1e-13, ...
        'DCT-I backend mismatch: relDiff = %.3e', relDiff);

    % ---- Deterministic multiplicative twin perturbation ----
    rng(cfg.rngSeed, 'twister');
    pertField = (randn(M, M) + 1i * randn(M, M)) / sqrt(2);
    psi1 = psi0 .* (1 + cfg.epsTwin * pertField);
    psi1(Rg == 0) = 0;

    % Select off-axis probe node and ensure non-degenerate initial separation
    [~, ixProbe] = min(abs(xg - cfg.probeTarget(1)));
    [~, iyProbe] = min(abs(yg - cfg.probeTarget(2)));
    while abs(real(psi0(iyProbe, ixProbe)) - real(psi1(iyProbe, ixProbe))) < 5e-10
        ixProbe = min(M - 5, ixProbe + 1);
    end

    useMatrixDCT = strcmpi(dctBackend, 'matrix');

    % ---- Preallocate diagnostic arrays ----
    nDiag     = floor(nSteps / diagStride) + 1;
    timeVec   = zeros(nDiag, 1);
    probe0Vec = zeros(nDiag, 1);
    probe1Vec = zeros(nDiag, 1);

    cpTimes = sort(unique(cfg.checkpointTimes(:)));
    cpSteps = round(cpTimes / dt);
    assert(all(abs(cpSteps * dt - cpTimes) < 1e-12), ...
        'All checkpointTimes must be integer multiples of dt.');
    nCheck   = numel(cpTimes);
    cpFields = cell(nCheck, 1);

    defectBlocks = cell(nDiag, 1);

    % ---- Record t = 0 diagnostics ----
    diagIdx = 1;
    timeVec(1)   = 0;
    probe0Vec(1) = real(psi0(iyProbe, ixProbe));
    probe1Vec(1) = real(psi1(iyProbe, ixProbe));
    defectBlocks{1} = detect_phase_singularities(psi0, xg, yg, 0);

    cpHit = find(cpSteps == 0, 1);
    if ~isempty(cpHit)
        cpFields{cpHit} = psi0;
    end

    fprintf('\nStarting spectral Main + Twin simulation (%s DCT-I)...\n', ...
        dctBackend);
    fprintf('  Grid = %dx%d, L = %g, dt = %g, T_end = %g (%d steps)\n', ...
        M, M, L, dt, cfg.T_end, nSteps);
    fprintf('  Probe at (x, y) = (%.4f, %.4f), Delta(0) = %.3e\n', ...
        xg(ixProbe), yg(iyProbe), abs(probe0Vec(1) - probe1Vec(1)));

    tWall = tic;
    reportStride = round(20.0 / dt);

    % ---- Main Strang-splitting loop ----
    for step = 1:nSteps
        % 1) Linear half-step (dt / 2)
        if useMatrixDCT
            psi0 = E_half * psi0 * E_half_T;
            psi1 = E_half * psi1 * E_half_T;
        else
            psi0 = lin_half_fft2(psi0, E_fft2_half, M);
            psi1 = lin_half_fft2(psi1, E_fft2_half, M);
        end

        % 2) Exact nonlinear full-step (dt) with zero-amplitude core mask
        psi0 = nonlinear_step_log(psi0, dt, cfg);
        psi1 = nonlinear_step_log(psi1, dt, cfg);

        % 3) Linear half-step (dt / 2)
        if useMatrixDCT
            psi0 = E_half * psi0 * E_half_T;
            psi1 = E_half * psi1 * E_half_T;
        else
            psi0 = lin_half_fft2(psi0, E_fft2_half, M);
            psi1 = lin_half_fft2(psi1, E_fft2_half, M);
        end

        tNow = step * dt;

        % Save diagnostics every dtDiag (Fs = 5)
        if mod(step, diagStride) == 0
            diagIdx = diagIdx + 1;
            timeVec(diagIdx)   = tNow;
            probe0Vec(diagIdx) = real(psi0(iyProbe, ixProbe));
            probe1Vec(diagIdx) = real(psi1(iyProbe, ixProbe));
            defectBlocks{diagIdx} = ...
                detect_phase_singularities(psi0, xg, yg, tNow);
        end

        % Save full-field checkpoints
        cpHit = find(cpSteps == step, 1);
        if ~isempty(cpHit)
            cpFields{cpHit} = psi0;
        end

        if mod(step, reportStride) == 0 || step == nSteps
            fprintf('  [Spectral Twin] t = %5.1f / %g  (elapsed %.1f s)\n', ...
                tNow, cfg.T_end, toc(tWall));
        end
    end

    nonEmptyDefects = defectBlocks(~cellfun(@isempty, defectBlocks));
    if isempty(nonEmptyDefects)
        defectRows = zeros(0, 4);
    else
        defectRows = vertcat(nonEmptyDefects{:});
    end

    % ---- Pack and save standard Q and R structures ----
    Q = struct();
    Q.x = xg;
    Q.y = yg;
    Q.h = dx;
    Q.L = L;
    Q.M = M;
    Q.dt = dt;
    Q.T_end = cfg.T_end;
    Q.N_order = cfg.N_order;
    Q.alpha = cfg.alpha;
    Q.beta  = cfg.beta;
    Q.gamma = cfg.gamma;
    Q.V_ext_conj = cfg.V_ext_conj;
    Q.epsMask = cfg.epsMask;
    Q.rCore   = cfg.rCore;
    Q.probeCoords = [xg(ixProbe), yg(iyProbe)];
    Q.probeIndices = [iyProbe, ixProbe];

    % Main run (eps = 0)
    R = struct();
    R.time            = timeVec;
    R.probeReal       = probe0Vec;
    R.checkpointTimes = cpTimes;
    R.checkpoints     = cpFields;
    R.defectRows      = defectRows;
    R.epsPert         = 0;
    save(fullfile(eps0Dir, 'result.mat'), 'R', 'Q', 'defectRows', '-v7.3');

    % Twin run (eps = 1e-8)
    R_twin = struct();
    R_twin.time            = timeVec;
    R_twin.probeReal       = probe1Vec;
    R_twin.checkpointTimes = [];
    R_twin.checkpoints     = {};
    R_twin.epsPert         = cfg.epsTwin;
    R_twin.rngSeed         = cfg.rngSeed;
    R = R_twin; %#ok<NASGU>
    save(fullfile(eps1Dir, 'result.mat'), 'R', 'Q', '-v7.3');

    fprintf('Saved Main & Twin result.mat files successfully (total %.1f s).\n', ...
        toc(tWall));
end

function U_new = lin_half_fft2(U, E_fft2_half, M)
    U_ext = [U; U(end-1:-1:2, :)];
    U_ext = [U_ext, U_ext(:, end-1:-1:2)];
    U_full = ifft2(fft2(U_ext) .* E_fft2_half);
    U_new = U_full(1:M, 1:M);
end

function psi = nonlinear_step_log(psi, dt, cfg)
    % Exact analytical integration of the logarithmic ODE:
    %   d(psi)/dt = [beta * ln|psi| + gamma * (ln|psi|)^N - V_ext^*] * psi
    % Unconditionally A-stable down to |psi| = 1e-300; enforces psi = 0
    % where |psi| <= epsMask.
    r    = abs(psi);
    mask = (r > cfg.epsMask);
    u0   = log(r(mask));

    if cfg.N_order == 2 && cfg.V_ext_conj == 0
        br = real(cfg.beta);
        bi = imag(cfg.beta);
        gr = real(cfg.gamma);
        gi = imag(cfg.gamma);

        if abs(br * dt) > 1e-12
            phi1_dt = expm1(br * dt) / br;
        else
            phi1_dt = dt * (1 + 0.5 * br * dt);
        end

        D = 1 - gr * u0 * phi1_dt;
        assert(all(D > 0), ...
            'Amplitude exceeded finite-time blowup threshold in nonlinear step.');

        du = (u0 * expm1(br * dt) + gr * (u0 .^ 2) * phi1_dt) ./ D;
        I1 = -log1p(-gr * u0 * phi1_dt) / gr;
        I2 = (du - br * I1) / gr;
        dw = du + 1i * (bi * I1 + gi * I2);

        psi(mask)  = psi(mask) .* exp(dw);
        psi(~mask) = 0;
    else
        % Adaptive sub-stepped RK4 fallback for general N_order / V_ext^*
        nSub = 4;
        hSub = dt / nSub;
        wInc = zeros(size(u0));
        uCur = u0;
        for s = 1:nSub
            k1 = cfg.beta * uCur + cfg.gamma * (uCur .^ cfg.N_order) - cfg.V_ext_conj;
            u2 = uCur + 0.5 * hSub * real(k1);
            k2 = cfg.beta * u2   + cfg.gamma * (u2   .^ cfg.N_order) - cfg.V_ext_conj;
            u3 = uCur + 0.5 * hSub * real(k2);
            k3 = cfg.beta * u3   + cfg.gamma * (u3   .^ cfg.N_order) - cfg.V_ext_conj;
            u4 = uCur + hSub * real(k3);
            k4 = cfg.beta * u4   + cfg.gamma * (u4   .^ cfg.N_order) - cfg.V_ext_conj;
            dwSub = (hSub / 6) * (k1 + 2*k2 + 2*k3 + k4);
            wInc = wInc + dwSub;
            uCur = u0 + real(wInc);
        end
        psi(mask)  = psi(mask) .* exp(wInc);
        psi(~mask) = 0;
    end
end

function rows = detect_phase_singularities(psi, xg, yg, tNow)
    % Edge-oriented plaquette winding detector + sub-grid bilinear zero
    % refinement. Returns [t, x_tip, y_tip, charge] rows.
    %
    % An infinitesimal complex shift (1e-30) is used ONLY when evaluating
    % vertex angles to break exact 0/0 degeneracy on grid nodes while
    % preserving exact discrete Stokes telescoping across shared edges.
    psiTilde = psi + (exp(-1) + 1i * pi^(-1)) * 1e-30;
    th = angle(psiTilde);

    dthX = atan2(sin(th(:, 2:end) - th(:, 1:end-1)), ...
                 cos(th(:, 2:end) - th(:, 1:end-1)));
    dthY = atan2(sin(th(2:end, :) - th(1:end-1, :)), ...
                 cos(th(2:end, :) - th(1:end-1, :)));

    winding = round((dthX(1:end-1, :) + dthY(:, 2:end) ...
                   - dthX(2:end, :)   - dthY(:, 1:end-1)) / (2 * pi));

    [jList, iList] = find(winding ~= 0);
    nDef = numel(jList);
    if nDef == 0
        rows = zeros(0, 4);
        return;
    end

    rows = zeros(nDef, 4);
    keep = false(nDef, 1);

    for m = 1:nDef
        j = jList(m);
        i = iList(m);

        p00 = psi(j,   i);
        p10 = psi(j,   i+1);
        p01 = psi(j+1, i);
        p11 = psi(j+1, i+1);

        % Reject spurious boundary phase jumps if amplitude is nowhere small
        if min(abs([p00, p10, p01, p11])) > 0.65
            continue;
        end

        % Sub-grid bilinear root: a0 + a1*xi + a2*eta + a3*xi*eta = 0
        a0 = p00;
        a1 = p10 - p00;
        a2 = p01 - p00;
        a3 = p00 - p10 - p01 + p11;

        xi  = 0.5;
        eta = 0.5;
        converged = false;

        for it = 1:8
            fVal = a0 + a1*xi + a2*eta + a3*xi*eta;
            if abs(fVal) < 1e-13
                converged = true;
                break;
            end
            df_dxi  = a1 + a3*eta;
            df_deta = a2 + a3*xi;
            J = [real(df_dxi), real(df_deta); ...
                 imag(df_dxi), imag(df_deta)];
            detJ = J(1,1)*J(2,2) - J(1,2)*J(2,1);
            if abs(detJ) < 1e-24
                break;
            end
            rhs = -[real(fVal); imag(fVal)];
            dxi  = ( rhs(1)*J(2,2) - rhs(2)*J(1,2)) / detJ;
            deta = (-rhs(1)*J(2,1) + rhs(2)*J(1,1)) / detJ;
            xi  = min(max(xi  + dxi,  -0.25), 1.25);
            eta = min(max(eta + deta, -0.25), 1.25);
        end

        if ~converged && (xi < -0.05 || xi > 1.05 || eta < -0.05 || eta > 1.05)
            % Inverse-amplitude weighted fallback inside [0, 1]^2
            wCorner = 1 ./ max(abs([p00, p10, p01, p11]), 1e-15);
            wCorner = wCorner / sum(wCorner);
            xi  = wCorner(2) + wCorner(4);
            eta = wCorner(3) + wCorner(4);
        else
            xi  = min(max(xi,  0), 1);
            eta = min(max(eta, 0), 1);
        end

        xTip = xg(i) + xi  * (xg(i+1) - xg(i));
        yTip = yg(j) + eta * (yg(j+1) - yg(j));

        rows(m, :) = [tNow, xTip, yTip, double(winding(j, i))];
        keep(m) = true;
    end

    rows = rows(keep, :);
end


%% =====================================================================
%  PLOTTING & DIAGNOSTIC HELPER FUNCTIONS (Consistent with make_paper_figures.m)
% ======================================================================
function [times, fields, source] = decode_checkpoints(R, Q, manualTimes)
    C = R.checkpoints;
    if istable(C)
        C = table2struct(C);
    end
    source = 'embedded checkpoint metadata';

    if isnumeric(C)
        fields = field_stack_to_cells(C);
        [times, source] = external_checkpoint_times(R, Q, numel(fields), manualTimes);
    elseif iscell(C)
        fields = cell(numel(C), 1);
        for k = 1:numel(C)
            fields{k} = C{k};
        end
        [times, source] = external_checkpoint_times(R, Q, numel(fields), manualTimes);
    else
        error('Unsupported R.checkpoints class: %s', class(C));
    end

    times  = double(times(:));
    fields = fields(:);
    nonempty = ~cellfun(@isempty, fields);
    times  = times(nonempty);
    fields = fields(nonempty);

    [times, order] = sort(times);
    fields = fields(order);
end

function fields = field_stack_to_cells(P)
    if ismatrix(P)
        fields = {P};
    elseif ndims(P) == 3
        fields = cell(size(P,3), 1);
        for k = 1:size(P,3)
            fields{k} = P(:,:,k);
        end
    else
        error('Invalid numeric checkpoint array dimensions.');
    end
end

function [times, source] = external_checkpoint_times(R, Q, nFields, manualTimes)
    if ~isempty(manualTimes)
        times  = double(manualTimes(:));
        source = 'manualCheckpointTimes';
        return;
    end
    if isfield(R, 'checkpointTimes') && numel(R.checkpointTimes) == nFields
        times  = double(R.checkpointTimes(:));
        source = 'R.checkpointTimes';
        return;
    end
    if isfield(Q, 'checkpointTimes') && numel(Q.checkpointTimes) == nFields
        times  = double(Q.checkpointTimes(:));
        source = 'Q.checkpointTimes';
        return;
    end
    error('Could not identify checkpoint times.');
end

function A = snapshot_at(times, fields, t, tolerance)
    [distance, idx] = min(abs(times - t));
    if distance > tolerance
        error('Snapshot t=%g not found. Available times: %s', ...
            t, mat2str(times(:).', 6));
    end
    A = fields{idx};
end

function [xg, yg] = spatial_coordinates(Q, nx, ny, manualX, manualY)
    if ~isempty(manualX) && ~isempty(manualY)
        xg = manualX(:).';
        yg = manualY(:).';
    elseif isfield(Q, 'x') && isfield(Q, 'y')
        xg = Q.x(:).';
        yg = Q.y(:).';
    else
        h  = double(Q.h);
        xg = ((0:nx-1) - (nx-1)/2) * h;
        yg = ((0:ny-1) - (ny-1)/2) * h;
    end
end

function M = as_defect_matrix(D)
    if isempty(D)
        M = zeros(0, 4);
        return;
    end
    if istable(D)
        M = table2array(D);
    else
        M = double(D);
    end
    valid = all(isfinite(M(:,1:4)), 2);
    M = sortrows(M(valid,:), 1);
end

function [t, p] = read_probe(R, label)
    t = double(R.time(:));
    p = double(R.probeReal(:));
    assert(numel(t) == numel(p) && numel(t) >= 3, ...
        '%s time/probe data invalid.', label);
end

function dt = regular_interval(t, label)
    d  = diff(t);
    dt = median(d);
    tolerance = max(1e-9, 1e-6 * dt);
    assert(all(abs(d - dt) <= tolerance), ...
        '%s is not uniformly sampled.', label);
end

function runs = time_contiguous_runs(mask, t, dt)
    idx  = find(mask(:));
    runs = zeros(0, 2);
    if isempty(idx)
        return;
    end
    tolerance = max(1e-9, 1e-6 * dt);
    first    = idx(1);
    previous = idx(1);
    for k = 2:numel(idx)
        current  = idx(k);
        adjacent = (current == previous + 1);
        sameStep = (abs(t(current) - t(previous) - dt) <= tolerance);
        if adjacent && sameStep
            previous = current;
        else
            runs(end+1,:) = [first, previous]; %#ok<AGROW>
            first    = current;
            previous = current;
        end
    end
    runs(end+1,:) = [first, previous];
end

function [freq, P, Fs] = probe_psd(signal, dt)
    signal = double(signal(:));
    signal = signal - mean(signal);
    n  = numel(signal);
    Fs = 1 / dt;
    w  = 0.5 - 0.5 * cos(2 * pi * (0:n-1).' / (n - 1));
    Y  = fft(signal .* w);
    twoSidedPSD = abs(Y).^2 / (Fs * sum(w.^2));
    nPositive   = floor(n / 2) + 1;
    P = twoSidedPSD(1:nPositive);
    if rem(n, 2) == 0
        P(2:end-1) = 2 * P(2:end-1);
    else
        P(2:end)   = 2 * P(2:end);
    end
    freq = Fs * (0:nPositive-1).' / n;
end

function [X, Y, T, Vx, nSingle, nObserved] = tip_diagnostics(D, dt)
    X  = zeros(0, 1);
    Y  = zeros(0, 1);
    T  = zeros(0, 1);
    Vx = zeros(0, 1);
    nSingle   = 0;
    nObserved = 0;
    if isempty(D)
        return;
    end
    timeTolerance = max(1e-9, 1e-6 * dt);
    [~, ~, group] = uniquetol(D(:,1), timeTolerance, 'DataScale', 1);
    counts    = accumarray(group, 1);
    nObserved = numel(counts);
    nSingle   = sum(counts == 1);

    rows = D(counts(group) == 1, :);
    if isempty(rows)
        return;
    end
    rows = sortrows(rows, 1);
    T  = rows(:,1);
    X  = rows(:,2);
    Y  = rows(:,3);
    Vx = NaN(size(X));

    runs = time_contiguous_runs(true(size(T)), T, dt);
    for k = 1:size(runs, 1)
        i1 = runs(k, 1);
        i2 = runs(k, 2);
        if i2 - i1 + 1 >= 5
            Vx(i1:i2) = gradient(X(i1:i2), T(i1:i2));
        end
    end
end

function draw_defects(ax, D, t, tolerance, color, sizeValue)
    if isempty(D)
        return;
    end
    rows = D(abs(D(:,1) - t) <= tolerance, :);
    positive = rows(:,4) > 0;
    negative = rows(:,4) < 0;
    if any(positive)
        plot(ax, rows(positive,2), rows(positive,3), 'o', ...
            'LineStyle', 'none', 'MarkerEdgeColor', color, ...
            'MarkerFaceColor', 'none', 'LineWidth', 1.1, ...
            'MarkerSize', sizeValue);
    end
    if any(negative)
        plot(ax, rows(negative,2), rows(negative,3), 'x', ...
            'LineStyle', 'none', 'Color', color, ...
            'LineWidth', 1.1, 'MarkerSize', sizeValue);
    end
end

function styleAxes(ax, fontName, fontSize, axisLineWidth)
    set(ax, ...
        'FontName', fontName, ...
        'FontSize', fontSize, ...
        'TickLabelInterpreter', 'latex', ...
        'LineWidth', axisLineWidth, ...
        'TickDir', 'in', ...
        'TickLength', [0.018, 0.018], ...
        'Box', 'on', ...
        'Layer', 'top', ...
        'XColor', 'k', ...
        'YColor', 'k', ...
        'Color', 'w');
    grid(ax, 'off');
end

function panelTitle(ax, labelText, fontSize)
    ht = title(ax, labelText, ...
        'Interpreter', 'latex', 'FontSize', fontSize, 'FontWeight', 'normal');
    set(ht, 'Units', 'normalized', ...
        'Position', [0, 1.035, 0], 'HorizontalAlignment', 'left');
end

function centeredTitle(ax, labelText, fontSize)
    ht = title(ax, labelText, ...
        'Interpreter', 'latex', 'FontSize', fontSize, 'FontWeight', 'normal');
    set(ht, 'Units', 'normalized', ...
        'Position', [0.5, 1.035, 0], 'HorizontalAlignment', 'center');
end

function panel_message(ax, message)
    text(ax, 0.5, 0.5, message, ...
        'Units', 'normalized', 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'middle', 'Interpreter', 'none', ...
        'FontName', 'Times New Roman', 'FontSize', 9);
end

function ticks = spatial_ticks(v)
    % Inset symmetric ticks so adjacent Figure 3 columns never collide
    limits = [min(v), max(v)];
    maxAbs = max(abs(limits));
    if maxAbs >= 12
        ticks = [-10, 0, 10];
    elseif limits(1) <= -5 && limits(2) >= 5
        ticks = [-5, 0, 5];
    else
        ticks = niceTicks(limits, 3);
    end
end

function ticks = niceTicks(limits, targetCount)
    span = limits(2) - limits(1);
    if ~isfinite(span) || span <= 0
        ticks = limits(1);
        return;
    end
    raw       = span / max(1, targetCount);
    magnitude = 10^floor(log10(raw));
    scaled    = raw / magnitude;
    if scaled <= 1
        step = magnitude;
    elseif scaled <= 2
        step = 2 * magnitude;
    elseif scaled <= 2.5
        step = 2.5 * magnitude;
    elseif scaled <= 5
        step = 5 * magnitude;
    else
        step = 10 * magnitude;
    end
    ticks = ceil(limits(1)/step)*step : step : floor(limits(2)/step)*step;
    if numel(ticks) < 2
        ticks = linspace(limits(1), limits(2), 3);
    end
    ticks(abs(ticks) < 1e-12 * max(1, span)) = 0;
end

function limits = padded_limits(values, fraction)
    values = values(isfinite(values));
    if isempty(values)
        limits = [-1, 1];
        return;
    end
    low  = min(values);
    high = max(values);
    span = high - low;
    if span <= 0
        pad = max(1e-6, fraction * max(1, abs(low)));
    else
        pad = fraction * span;
    end
    limits = [low - pad, high + pad];
end

function value = finite_abs_max(values)
    values = values(isfinite(values));
    if isempty(values)
        value = 0;
    else
        value = max(abs(values));
    end
end

function box = actualPlotBoxNormalized(ax)
    fig       = ancestor(ax, 'figure');
    axPixels  = getpixelposition(ax, true);
    figPixels = getpixelposition(fig);
    boxPixels = axPixels;
    targetRatio = axPixels(3) / axPixels(4);

    if strcmpi(get(ax, 'DataAspectRatioMode'), 'manual')
        dar   = get(ax, 'DataAspectRatio');
        xl    = get(ax, 'XLim');
        yl    = get(ax, 'YLim');
        xSpan = abs(diff(xl));
        ySpan = abs(diff(yl));
        if strcmpi(get(ax, 'XScale'), 'log')
            xSpan = abs(diff(log10(xl)));
        end
        if strcmpi(get(ax, 'YScale'), 'log')
            ySpan = abs(diff(log10(yl)));
        end
        if xSpan > 0 && ySpan > 0
            targetRatio = (xSpan / dar(1)) / (ySpan / dar(2));
        end
    elseif strcmpi(get(ax, 'PlotBoxAspectRatioMode'), 'manual')
        pbar = get(ax, 'PlotBoxAspectRatio');
        targetRatio = pbar(1) / pbar(2);
    end

    availableRatio = axPixels(3) / axPixels(4);
    if availableRatio > targetRatio
        width = axPixels(4) * targetRatio;
        boxPixels(1) = axPixels(1) + (axPixels(3) - width) / 2;
        boxPixels(3) = width;
    else
        height = axPixels(3) / targetRatio;
        boxPixels(2) = axPixels(2) + (axPixels(4) - height) / 2;
        boxPixels(4) = height;
    end

    box = [ ...
        (boxPixels(1) - 1) / figPixels(3), ...
        (boxPixels(2) - 1) / figPixels(4), ...
        boxPixels(3) / figPixels(3), ...
        boxPixels(4) / figPixels(4)];
end

function export_figure(fig, outDir, baseName, exportTiff, tiffDPI, pngDPI)
    fprintf('Exporting %s (.pdf, .png, .tif, .fig)...\n', baseName);
    exportgraphics(fig, fullfile(outDir, [baseName, '.pdf']), ...
        'ContentType', 'vector', 'BackgroundColor', 'white');
    exportgraphics(fig, fullfile(outDir, [baseName, '.png']), ...
        'Resolution', pngDPI, 'BackgroundColor', 'white');
    if exportTiff
        exportgraphics(fig, fullfile(outDir, [baseName, '.tif']), ...
            'Resolution', tiffDPI, 'BackgroundColor', 'white');
    end
    savefig(fig, fullfile(outDir, [baseName, '.fig']));
end