%% fig2_publication.m
% ==============================================================
% Figure 2 with best-found least-squares profiles in panels (c,d)
%
% (a) Analytical kink profiles: unchanged
% (b) Analytical localized pulses: unchanged
% (c) Optical reference and best-found fitted profile
% (d) Calcium reference and best-found fitted profile
%
% Model:
%   y(u) = exp((cos(u/C - phi) - 1)/w^2)
%
% Fitted parameters:
%   w, C, one global phase phi
%
% Fixed:
%   signal divisors, time origins, zero baseline, unit peak
%
% Optimization:
%   deterministic multistart grid + reproducible random starts
%   + final refinement of the best converged candidate
%
% IMPORTANT:
% - "Best-fit" means the lowest SSE found by this search.
% - Global optimality is NOT guaranteed.
% - No smoothing or peak-by-peak alignment is performed.
% - Metrics are calculated at actual reference sample times.
% - All finite samples inside each display window have equal weight.
% - Repeated times are retained.
% - Metrics are in-sample descriptive measures.
% - Data provenance and physical time units must be verified.
%
% Output:
%   publication_figures_bestfit
%
% Requirements:
%   Optimization Toolbox
%   MATLAB version supporting exportgraphics and script local functions
% ==============================================================

clear;
clc;

%% -------------------- Fit settings --------------------
fitSettings.wBounds = [0.10, 2.00];

% Bounds relative to the original prescribed C.
% These are numerical search bounds, not established physical limits.
fitSettings.CFactors = [0.80, 1.20];

% Multistart grid.
% Prescribed w and C are also included automatically.
fitSettings.nWStarts = 4;
fitSettings.nCStarts = 9;
fitSettings.nPhaseStarts = 16;

% Additional reproducible random starts.
fitSettings.nRandomStarts = 80;
fitSettings.randomSeed = 20261121;

% Flag w/C close to a search bound.
fitSettings.boundTolerance = 1e-3;

% Ordinary multistart solver settings.
fitSettings.maxIterations = 1000;
fitSettings.maxFunctionEvaluations = 10000;
fitSettings.functionTolerance = 1e-11;
fitSettings.stepTolerance = 1e-11;
fitSettings.optimalityTolerance = 1e-9;

% Display optimization progress every this many runs.
fitSettings.progressEvery = 100;

if exist('lsqnonlin', 'file') ~= 2 || ...
        ~license('test', 'Optimization_Toolbox')
    error('This program requires Optimization Toolbox.');
end

%% -------------------- File paths --------------------
scriptDir = fileparts(mfilename('fullpath'));

if isempty(scriptDir)
    scriptDir = pwd;
end

% New directory: original figure outputs are not overwritten.
outDir = fullfile(scriptDir, 'publication_figures_bestfit');

if ~exist(outDir, 'dir')
    mkdir(outDir);
end

opticalFile = fullfile(scriptDir, '2009.csv');
calciumFile = fullfile(scriptDir, 'Ca2.CSV');

if ~isfile(opticalFile)
    error('Missing optical reference file:\n%s', opticalFile);
end

if ~isfile(calciumFile)
    error('Missing calcium reference file:\n%s', calciumFile);
end

%% -------------------- Prescribed reference settings --------------------
opt.signalDivisor = 4.0;
opt.w = 0.70;
opt.C = 0.08;
opt.D_raw = 0.18;
opt.timeOrigin = 4.5;
opt.window = [0, 2.5];

opt.Omega = 1/opt.C;
opt.period = 2*pi*opt.C;
opt.D_display = mod(opt.D_raw-opt.timeOrigin, opt.period);
opt.phi = opt.D_display/opt.C;

ca.signalDivisor = 0.97;
ca.w = 0.60;
ca.C = 93;
ca.D_display = 300;
ca.timeOrigin = 1000;
ca.window = [0, 5300];

ca.Omega = 1/ca.C;
ca.period = 2*pi*ca.C;
ca.phi = ca.D_display/ca.C;

referenceNames = {'Optical', 'Calcium'};
timeUnits = {'optical cycle', 'ms'};
referenceParameters = {opt, ca};

%% -------------------- Read and transform reference data --------------------
% Preserve the original readtable import convention.
[tOptRaw, yOptRaw] = readTwoNumericColumns(opticalFile);
[tCaRaw, yCaRaw] = readTwoNumericColumns(calciumFile);

uOpt = tOptRaw-opt.timeOrigin;
yOpt = yOptRaw./opt.signalDivisor;

uCa = tCaRaw-ca.timeOrigin;
yCa = yCaRaw./ca.signalDivisor;

referenceTimes = {uOpt, uCa};
referenceSignals = {yOpt, yCa};
rawTimes = {tOptRaw, tCaRaw};
rawSignals = {yOptRaw, yCaRaw};

%% -------------------- Fit BEFORE generating Figure 2 --------------------
fitResults = cell(2,1);
metricTables = cell(4,1);
parameterTables = cell(4,1);

curveTimes = cell(2,1);
prescribedCurves = cell(2,1);
fittedCurves = cell(2,1);

for k = 1:2
    refName = referenceNames{k};
    p = referenceParameters{k};

    xAll = referenceTimes{k};
    yAll = referenceSignals{k};

    visible = isfinite(xAll) & isfinite(yAll) & ...
        xAll >= p.window(1) & xAll <= p.window(2);

    x = xAll(visible);
    y = yAll(visible);

    x = x(:);
    y = y(:);

    if numel(y) < 4 || numel(unique(x)) < 3
        error('Too few usable reference samples for %s.', refName);
    end

    if max(y) == min(y)
        error(['%s reference is constant within the window. ', ...
               'Periodic shape parameters are not identifiable.'], ...
               refName);
    end

    thetaPrescribed = [p.w, p.C, mod(p.phi, 2*pi)];
    yPrescribed = shapeProfile(x, thetaPrescribed);

    fprintf('\nFitting %s reference signal...\n', refName);

    % Different but reproducible random stream for each reference.
    settingsThis = fitSettings;
    settingsThis.randomSeed = fitSettings.randomSeed+k-1;

    result = fitPeriodicShape(x, y, p, settingsThis);
    fitResults{k} = result;

    yFitted = shapeProfile(x, result.theta);

    %% Metrics and parameters
    row = 2*k-1;

    metricTables{row} = agreementMetrics( ...
        refName, 'Prescribed', y, yPrescribed);

    metricTables{row+1} = agreementMetrics( ...
        refName, 'BestFit', y, yFitted);

    parameterTables{row} = shapeParameterRow( ...
        refName, 'Prescribed', timeUnits{k}, ...
        thetaPrescribed, []);

    parameterTables{row+1} = shapeParameterRow( ...
        refName, 'BestFit', timeUnits{k}, ...
        result.theta, result);

    %% Save all processed reference samples
    processedTable = table( ...
        rawTimes{k}(:), rawSignals{k}(:), ...
        xAll(:), yAll(:), visible(:), ...
        'VariableNames', { ...
        'RawTime', 'RawSignal', ...
        'DisplayedTime', 'ScaledSignal', 'UsedForFit'});

    writetable(processedTable, fullfile(outDir, sprintf( ...
        'Fig2_%s_reference_processed.csv', refName)));

    %% Save predictions at actual reference times
    sampleTable = table( ...
        x, y, yPrescribed, y-yPrescribed, yFitted, y-yFitted, ...
        'VariableNames', { ...
        'DisplayedTime', 'ScaledReferenceSignal', ...
        'PrescribedPrediction', 'PrescribedResidual', ...
        'BestFitPrediction', 'BestFitResidual'});

    writetable(sampleTable, fullfile(outDir, sprintf( ...
        'Fig2_%s_pointwise_comparison.csv', refName)));

    %% Dense curves for plotting only
    % Reference data are NOT interpolated.
    xDense = linspace(p.window(1), p.window(2), 15001).';

    yDensePrescribed = shapeProfile(xDense, thetaPrescribed);
    yDenseFit = shapeProfile(xDense, result.theta);

    curveTimes{k} = xDense;
    prescribedCurves{k} = yDensePrescribed;
    fittedCurves{k} = yDenseFit;

    curveTable = table( ...
        xDense, yDensePrescribed, yDenseFit, ...
        'VariableNames', { ...
        'DisplayedTime', 'PrescribedProfile', 'BestFitProfile'});

    writetable(curveTable, fullfile(outDir, sprintf( ...
        'Fig2_%s_profiles.csv', refName)));

    %% Save every optimization run
    writetable(result.runTable, fullfile(outDir, sprintf( ...
        'Fig2_%s_optimization_runs.csv', refName)));

    if result.nearBound
        warning('Fig2:FitNearBound', ...
            ['%s best-fit w or C is near a search bound. ', ...
             'Check sensitivity to the bounds before interpretation.'], ...
            refName);
    end

    % The prescribed point was explicitly supplied as an initial point.
    % Warn if converged results nevertheless fail to improve on it.
    prescribedSSE = sum((y-yPrescribed).^2);

    if result.SSE > prescribedSSE+1e-8*max(1, prescribedSSE)
        warning('Fig2:FitWorseThanPrescribed', ...
            ['%s converged fit is worse than the prescribed profile. ', ...
             'Inspect solver diagnostics.'], refName);
    end

    fprintf('  Best-found SSE: %.12g\n', result.SSE);
    fprintf('  w = %.12g\n', result.theta(1));
    fprintf('  C = %.12g %s\n', result.theta(2), timeUnits{k});
    fprintf('  phi = %.12g rad\n', result.theta(3));
    fprintf('  Period = %.12g %s\n', ...
        2*pi*result.theta(2), timeUnits{k});
end

agreementTable = vertcat(metricTables{:});
shapeParameterTable = vertcat(parameterTables{:});

writetable(agreementTable, ...
    fullfile(outDir, 'Fig2_shape_agreement_metrics.csv'));

writetable(shapeParameterTable, ...
    fullfile(outDir, 'Fig2_shape_parameters.csv'));

%% -------------------- Save fit settings --------------------
fitSettingsTable = table( ...
    referenceNames(:), timeUnits(:), ...
    [opt.window(1); ca.window(1)], ...
    [opt.window(2); ca.window(2)], ...
    repmat(fitSettings.wBounds(1), 2, 1), ...
    repmat(fitSettings.wBounds(2), 2, 1), ...
    [opt.C; ca.C].*fitSettings.CFactors(1), ...
    [opt.C; ca.C].*fitSettings.CFactors(2), ...
    repmat(fitSettings.nWStarts, 2, 1), ...
    repmat(fitSettings.nCStarts, 2, 1), ...
    repmat(fitSettings.nPhaseStarts, 2, 1), ...
    repmat(fitSettings.nRandomStarts, 2, 1), ...
    fitSettings.randomSeed+(0:1).', ...
    'VariableNames', { ...
    'Reference', 'TimeUnit', ...
    'WindowStart', 'WindowEnd', ...
    'wLower', 'wUpper', 'CLower', 'CUpper', ...
    'nWGridSeeds', 'nCGridSeeds', 'nPhaseGridSeeds', ...
    'nRandomSeeds', 'RandomSeed'});

writetable(fitSettingsTable, ...
    fullfile(outDir, 'Fig2_shape_fit_settings.csv'));

%% -------------------- Graphic settings --------------------
fontName = 'Times New Roman';

fontSize = 11;
titleFontSize = 10.5;
legendFontSize = 9.5;

curveLineWidth = 1.6;
markerLineWidth = 0.9;
markerSize = 3.8;
axisLineWidth = 0.8;

black = [0.10, 0.10, 0.10];
blue = [0.00, 0.35, 0.70];
red = [0.78, 0.15, 0.15];

fig = figure( ...
    'Color', 'w', ...
    'Units', 'centimeters', ...
    'Position', [2, 2, 19, 15.2], ...
    'Renderer', 'painters', ...
    'Name', 'Figure 2 - Best-fit profiles', ...
    'NumberTitle', 'off');

axesPositions = [ ...
    0.105, 0.590, 0.365, 0.325; ...
    0.610, 0.590, 0.365, 0.325; ...
    0.105, 0.115, 0.365, 0.325; ...
    0.610, 0.115, 0.365, 0.325];

%% -------------------- Panel (a): unchanged --------------------
tauA = linspace(-5, 5, 4001);
kink = exp(1-exp(-tauA));
antikink = exp(1-exp(tauA));

ax1 = axes('Parent', fig, 'Units', 'normalized', ...
    'Position', axesPositions(1,:));

hold(ax1, 'on');

h1a = plot(ax1, tauA, kink, '-', ...
    'Color', black, 'LineWidth', curveLineWidth);

h1b = plot(ax1, tauA, antikink, '--', ...
    'Color', blue, 'LineWidth', curveLineWidth);

xlabel(ax1, '$\tau$', ...
    'Interpreter', 'latex', 'FontSize', fontSize);
ylabel(ax1, '$|\psi|$', ...
    'Interpreter', 'latex', 'FontSize', fontSize);

xlim(ax1, [-5, 5]);
ylim(ax1, [0, 3.6]);

set(ax1, 'XTick', -4:2:4, 'YTick', 0:1:3);

styleAxes(ax1, fontName, fontSize, axisLineWidth);
panelTitle(ax1, '(a) Analytical kink profiles', titleFontSize);

legend(ax1, [h1a, h1b], {'Kink', 'Anti-kink'}, ...
    'Interpreter', 'none', ...
    'FontName', fontName, 'FontSize', legendFontSize, ...
    'Location', 'northeast', 'Box', 'off');

hold(ax1, 'off');

%% -------------------- Panel (b): unchanged --------------------
tauB = linspace(-3, 5, 5001);
q1 = 1;
q2 = 3;

pulse1 = exp(1-exp(-tauB)-q1.*exp(tauB));
pulse2 = exp(1-exp(-tauB)-q2.*exp(tauB));

pulseCenter1 = -0.5*log(q1);
pulseCenter2 = -0.5*log(q2);
pulsePeak1 = exp(1-2*sqrt(q1));
pulsePeak2 = exp(1-2*sqrt(q2));

ax2 = axes('Parent', fig, 'Units', 'normalized', ...
    'Position', axesPositions(2,:));

hold(ax2, 'on');

h2a = plot(ax2, tauB, pulse1, '-', ...
    'Color', black, 'LineWidth', curveLineWidth);

h2b = plot(ax2, tauB, pulse2, '--', ...
    'Color', blue, 'LineWidth', curveLineWidth);

xlabel(ax2, '$\tau$', ...
    'Interpreter', 'latex', 'FontSize', fontSize);
ylabel(ax2, '$|\psi|$', ...
    'Interpreter', 'latex', 'FontSize', fontSize);

xlim(ax2, [-3, 5]);
ylim(ax2, [0, 0.42]);

set(ax2, 'XTick', -2:2:4, 'YTick', 0:0.1:0.4);

styleAxes(ax2, fontName, fontSize, axisLineWidth);
panelTitle(ax2, '(b) Analytical localized pulses', titleFontSize);

legend(ax2, [h2a, h2b], {'$q=1$', '$q=3$'}, ...
    'Interpreter', 'latex', 'FontSize', legendFontSize, ...
    'Location', 'northeast', 'Box', 'off');

hold(ax2, 'off');

%% -------------------- Panels (c,d): best-fit curves --------------------
panelTitles = { ...
    '(c) Optical reference', ...
    '(d) Calcium fluorescence'};

xLabels = {'$u$ (optical cycle)', '$u$ (ms)'};
xTicks = {0:0.5:2.5, 0:1000:5000};

for k = 1:2
    p = referenceParameters{k};

    ax = axes('Parent', fig, 'Units', 'normalized', ...
        'Position', axesPositions(k+2,:));

    hold(ax, 'on');

    hData = plot(ax, referenceTimes{k}, referenceSignals{k}, ...
        'o', 'LineStyle', 'none', ...
        'Color', red, ...
        'MarkerEdgeColor', red, ...
        'MarkerFaceColor', 'none', ...
        'MarkerSize', markerSize, ...
        'LineWidth', markerLineWidth);

    % This is the fitted curve, not the prescribed curve.
    hFit = plot(ax, curveTimes{k}, fittedCurves{k}, '-', ...
        'Color', blue, 'LineWidth', curveLineWidth);

    xlabel(ax, xLabels{k}, ...
        'Interpreter', 'latex', 'FontSize', fontSize);

    ylabel(ax, 'Scaled signal', ...
        'Interpreter', 'none', ...
        'FontName', fontName, 'FontSize', fontSize);

    [yLimits, yTicks] = comparisonYSettings( ...
        referenceTimes{k}, referenceSignals{k}, p.window);

    xlim(ax, p.window);
    ylim(ax, yLimits);

    set(ax, 'XTick', xTicks{k}, 'YTick', yTicks);

    styleAxes(ax, fontName, fontSize, axisLineWidth);
    panelTitle(ax, panelTitles{k}, titleFontSize);

    legend(ax, [hData, hFit], ...
        {'Reference signal', 'Best-fit profile'}, ...
        'Interpreter', 'none', ...
        'FontName', fontName, 'FontSize', legendFontSize, ...
        'Location', 'northeast', 'Box', 'off');

    hold(ax, 'off');
end

%% -------------------- Save analytical profiles --------------------
writetable(table(tauA(:), kink(:), antikink(:), ...
    'VariableNames', {'tau', 'Kink', 'Antikink'}), ...
    fullfile(outDir, 'Fig2a_analytical_profiles.csv'));

writetable(table(tauB(:), pulse1(:), pulse2(:), ...
    'VariableNames', {'tau', 'Pulse_q1', 'Pulse_q3'}), ...
    fullfile(outDir, 'Fig2b_analytical_profiles.csv'));

%% -------------------- Save complete analysis --------------------
save(fullfile(outDir, 'Fig2_shape_analysis.mat'), ...
    'opt', 'ca', 'fitSettings', 'fitSettingsTable', ...
    'fitResults', 'agreementTable', 'shapeParameterTable', ...
    'curveTimes', 'prescribedCurves', 'fittedCurves', ...
    'q1', 'q2', 'pulseCenter1', 'pulseCenter2', ...
    'pulsePeak1', 'pulsePeak2');

%% -------------------- Export fitted Figure 2 --------------------
drawnow;

exportgraphics(fig, fullfile(outDir, 'Fig2_bestfit.pdf'), ...
    'ContentType', 'vector', 'BackgroundColor', 'white');

exportgraphics(fig, fullfile(outDir, 'Fig2_bestfit.tif'), ...
    'Resolution', 1000, 'BackgroundColor', 'white');

savefig(fig, fullfile(outDir, 'Fig2_bestfit.fig'));

%% -------------------- Console report --------------------
fprintf('\n========================================\n');
fprintf('Best-fit Figure 2 exported successfully.\n');
fprintf('Output directory:\n%s\n', outDir);

fprintf('\nPanels (a,b): unchanged.\n');
fprintf('Panels (c,d): blue curves are now fitted profiles.\n');
fprintf('The plotted curves correspond to BestFit metric rows.\n');

fprintf('\nQuantitative agreement metrics:\n');
disp(agreementTable);

fprintf('\nProfile parameters:\n');
disp(shapeParameterTable);

fprintf('\nImportant interpretation limits:\n');
fprintf('  Best-found solution, not guaranteed global optimum.\n');
fprintf('  Fixed baseline = 0; fixed peak amplitude = 1.\n');
fprintf('  Fitted parameters: w, C, one global phase.\n');
fprintf('  No smoothing or peak-by-peak alignment.\n');
fprintf('  Equal weights at actual reference sampling times.\n');
fprintf('  Metrics are in-sample descriptive measures.\n');
fprintf('  Bound sensitivity is not automatically established.\n');
fprintf('  Reference provenance and time units must be verified.\n');
fprintf('========================================\n');

%% ==================== Local functions ====================

function [x, y] = readTwoNumericColumns(filename)
    % Same import convention as the previous program.
    T = readtable(filename);

    if width(T) < 2
        error('File must contain at least two columns:\n%s', filename);
    end

    x = convertToDouble(table2array(T(:,1)));
    y = convertToDouble(table2array(T(:,2)));

    x = x(:);
    y = y(:);

    if numel(x) ~= numel(y)
        error('First two columns have incompatible sizes:\n%s', filename);
    end

    valid = isfinite(x) & isfinite(y);

    if any(~valid)
        warning('Fig2:InvalidRows', ...
            'Removed %d nonnumeric/nonfinite pairs from:\n%s', ...
            sum(~valid), filename);
    end

    x = x(valid);
    y = y(valid);

    if numel(x) < 3
        error('Fewer than three valid pairs in:\n%s', filename);
    end

    % Preserve duplicate times; do not average them.
    [x, order] = sort(x);
    y = y(order);
end

function z = convertToDouble(raw)
    if isnumeric(raw) || islogical(raw)
        z = double(raw);
    else
        z = str2double(string(raw));
    end
end

function y = shapeProfile(x, theta)
    % theta = [w, C, phi].
    y = exp((cos(x./theta(2)-theta(3))-1)./(theta(1).^2));
end

function theta = decodeParameters(z, CReference)
    % Numerically scaled optimization coordinates:
    %   z(1) = log(w)
    %   z(2) = C / CReference
    %   z(3) = phi
    %
    % Scaling avoids optimizing C=0.08 and C=93 on very different scales.
    theta = [exp(z(1)), CReference*z(2), z(3)];
end

function result = fitPeriodicShape(x, y, p, settings)
    x = x(:);
    y = y(:);

    wb = settings.wBounds;
    cf = settings.CFactors;

    if numel(wb) ~= 2 || numel(cf) ~= 2 || ...
            any(~isfinite([wb(:); cf(:)])) || ...
            wb(1) <= 0 || wb(2) <= wb(1) || ...
            cf(1) <= 0 || cf(2) <= cf(1)
        error('Invalid w or C search bounds.');
    end

    counts = [settings.nWStarts, settings.nCStarts, ...
              settings.nPhaseStarts];

    if any(counts < 2) || any(counts ~= floor(counts)) || ...
            settings.nRandomStarts < 0 || ...
            settings.nRandomStarts ~= floor(settings.nRandomStarts)
        error('Invalid multistart counts.');
    end

    if p.w < wb(1) || p.w > wb(2) || ...
            1 < cf(1) || 1 > cf(2)
        error('Prescribed parameters must lie within the search bounds.');
    end

    % Phase is unrestricted because the model is 2*pi periodic.
    % This avoids treating equivalent phase endpoints as boundaries.
    lb = [log(wb(1)), cf(1), -Inf];
    ub = [log(wb(2)), cf(2),  Inf];

    phi0 = mod(p.phi+pi, 2*pi)-pi;

    % Include the original prescribed point explicitly.
    starts = [log(p.w), 1, phi0];

    wSeeds = unique([ ...
        log(p.w), ...
        linspace(log(wb(1)), log(wb(2)), settings.nWStarts)]);

    cSeeds = unique([ ...
        1, linspace(cf(1), cf(2), settings.nCStarts)]);

    phaseSeeds = linspace(-pi, pi, settings.nPhaseStarts+1);
    phaseSeeds(end) = [];

    for iw = 1:numel(wSeeds)
        for ic = 1:numel(cSeeds)
            for ip = 1:numel(phaseSeeds)
                starts(end+1,:) = [ ...
                    wSeeds(iw), cSeeds(ic), phaseSeeds(ip)];
            end
        end
    end

    % Local random stream: does not modify MATLAB's global RNG.
    stream = RandStream('mt19937ar', 'Seed', settings.randomSeed);
    randomValues = rand(stream, settings.nRandomStarts, 3);

    randomStarts = [ ...
        log(wb(1)) + randomValues(:,1)*log(wb(2)/wb(1)), ...
        cf(1) + randomValues(:,2)*(cf(2)-cf(1)), ...
        -pi + randomValues(:,3)*2*pi];

    starts = unique([starts; randomStarts], 'rows', 'stable');

    options = optimoptions('lsqnonlin', ...
        'Display', 'off', ...
        'MaxIterations', settings.maxIterations, ...
        'MaxFunctionEvaluations', settings.maxFunctionEvaluations, ...
        'FunctionTolerance', settings.functionTolerance, ...
        'StepTolerance', settings.stepTolerance, ...
        'OptimalityTolerance', settings.optimalityTolerance);

    residualFunction = @(z) ...
        shapeProfile(x, decodeParameters(z, p.C))-y;

    nStarts = size(starts,1);

    runSSE = NaN(nStarts,1);
    runExitflag = NaN(nStarts,1);
    runTheta = NaN(nStarts,3);
    runZ = NaN(nStarts,3);
    runErrors = repmat({''}, nStarts, 1);

    fprintf('  Number of initial points: %d\n', nStarts);

    for j = 1:nStarts
        try
            [z, ~, residual, exitflag] = lsqnonlin( ...
                residualFunction, starts(j,:), lb, ub, options);

            theta = decodeParameters(z, p.C);
            theta(3) = mod(theta(3), 2*pi);

            runSSE(j) = sum(residual.^2);
            runExitflag(j) = exitflag;
            runTheta(j,:) = theta(:).';
            runZ(j,:) = z(:).';

        catch ME
            runErrors{j} = ME.message;
        end

        if mod(j, settings.progressEvery) == 0 || j == nStarts
            fprintf('  Completed %d/%d runs\n', j, nStarts);
        end
    end

    good = runExitflag > 0 & isfinite(runSSE) & ...
        all(isfinite(runTheta), 2);

    if ~any(good)
        error(['No optimization run converged successfully. ', ...
               'Inspect the data, bounds, and solver settings.']);
    end

    successfulIndices = find(good);
    [bestSSE, localIndex] = min(runSSE(good));
    bestRun = successfulIndices(localIndex);

    bestTheta = runTheta(bestRun,:);
    bestZ = runZ(bestRun,:);
    bestExitflag = runExitflag(bestRun);

    %% Final refinement
    refineOptions = optimoptions(options, ...
        'MaxIterations', 2000, ...
        'MaxFunctionEvaluations', 20000, ...
        'FunctionTolerance', 1e-13, ...
        'StepTolerance', 1e-13, ...
        'OptimalityTolerance', 1e-11);

    refinementAccepted = false;
    refinementSSE = NaN;
    refinementExitflag = NaN;
    refinementError = '';

    try
        [zRefined, ~, rRefined, flagRefined] = lsqnonlin( ...
            residualFunction, bestZ, lb, ub, refineOptions);

        thetaRefined = decodeParameters(zRefined, p.C);
        thetaRefined(3) = mod(thetaRefined(3), 2*pi);

        refinementSSE = sum(rRefined.^2);
        refinementExitflag = flagRefined;

        if flagRefined > 0 && ...
                isfinite(refinementSSE) && ...
                all(isfinite(thetaRefined)) && ...
                refinementSSE <= bestSSE

            bestTheta = thetaRefined;
            bestSSE = refinementSSE;
            bestExitflag = flagRefined;
            refinementAccepted = true;
        end

    catch ME
        refinementError = ME.message;
        warning('Fig2:RefinementFailed', ...
            'Final refinement failed; retaining best multistart result.');
    end

    %% Boundary checks in physical w/C coordinates
    physicalLB = [wb(1), p.C*cf(1)];
    physicalUB = [wb(2), p.C*cf(2)];

    distanceLower = ...
        (bestTheta(1:2)-physicalLB)./(physicalUB-physicalLB);

    distanceUpper = ...
        (physicalUB-bestTheta(1:2))./(physicalUB-physicalLB);

    nearBound = any( ...
        distanceLower < settings.boundTolerance | ...
        distanceUpper < settings.boundTolerance);

    %% Run diagnostics
    seedW = exp(starts(:,1));
    seedC = p.C*starts(:,2);
    seedPhi = mod(starts(:,3), 2*pi);

    runTable = table( ...
        (1:nStarts).', seedW, seedC, seedPhi, ...
        runTheta(:,1), runTheta(:,2), runTheta(:,3), ...
        runSSE, runExitflag, good, runErrors, ...
        'VariableNames', { ...
        'Run', 'Initial_w', 'Initial_C', 'Initial_phi', ...
        'Final_w', 'Final_C', 'Final_phi', ...
        'SSE', 'Exitflag', 'Converged', 'ErrorMessage'});

    result.theta = bestTheta;
    result.SSE = sum((y-shapeProfile(x, bestTheta)).^2);
    result.exitflag = bestExitflag;
    result.bestMultistartRun = bestRun;

    result.nStarts = nStarts;
    result.nSuccessfulStarts = sum(good);
    result.nearBound = nearBound;

    result.lowerBounds = physicalLB;
    result.upperBounds = physicalUB;

    result.refinementAccepted = refinementAccepted;
    result.refinementSSE = refinementSSE;
    result.refinementExitflag = refinementExitflag;
    result.refinementError = refinementError;

    result.settings = settings;
    result.runTable = runTable;

    % Retain scaled coordinates for reproducibility.
    result.scaledStarts = starts;
    result.scaledRunSolutions = runZ;

    if any(~good)
        warning('Fig2:SomeRunsNotConverged', ...
            '%d/%d multistart runs did not converge successfully.', ...
            sum(~good), nStarts);
    end
end

function T = agreementMetrics(referenceName, methodName, y, yHat)
    y = y(:);
    yHat = yHat(:);

    if numel(y) ~= numel(yHat) || ...
            any(~isfinite(y)) || any(~isfinite(yHat))
        error('Invalid reference/prediction pairs for metrics.');
    end

    residual = y-yHat;

    N = numel(y);
    SSE = sum(residual.^2);
    RMSE = sqrt(SSE/N);
    MAE = mean(abs(residual));

    SST = sum((y-mean(y)).^2);
    signalRange = max(y)-min(y);

    R2 = NaN;
    NRMSE_range = NaN;

    if SST > 0
        R2 = 1-SSE/SST;
    end

    if signalRange > 0
        NRMSE_range = RMSE/signalRange;
    end

    T = table( ...
        {referenceName}, {methodName}, ...
        N, RMSE, MAE, NRMSE_range, R2, SSE, ...
        'VariableNames', { ...
        'Reference', 'Method', 'N', ...
        'RMSE', 'MAE', 'NRMSE_range', 'R2', 'SSE'});
end

function T = shapeParameterRow( ...
        referenceName, methodName, timeUnit, theta, result)

    w = theta(1);
    C = theta(2);
    phi = mod(theta(3), 2*pi);

    Omega = 1/C;
    Period = 2*pi*C;

    % Derived peak coordinate, not an extra fitted parameter.
    D_mod_period = C*phi;

    if isempty(result)
        exitflag = NaN;
        successfulStarts = NaN;
        totalStarts = NaN;
        nearBound = false;
        refinementAccepted = false;
    else
        exitflag = result.exitflag;
        successfulStarts = result.nSuccessfulStarts;
        totalStarts = result.nStarts;
        nearBound = result.nearBound;
        refinementAccepted = result.refinementAccepted;
    end

    T = table( ...
        {referenceName}, {methodName}, {timeUnit}, ...
        w, C, phi, Omega, Period, D_mod_period, ...
        exitflag, successfulStarts, totalStarts, ...
        logical(nearBound), logical(refinementAccepted), ...
        'VariableNames', { ...
        'Reference', 'Method', 'TimeUnit', ...
        'w', 'C', 'phi_radian', 'Omega', 'Period', 'D_mod_period', ...
        'Exitflag', 'SuccessfulStarts', 'TotalStarts', ...
        'NearBound', 'RefinementAccepted'});
end

function [limits, ticks] = comparisonYSettings(x, y, window)
    visible = isfinite(x) & isfinite(y) & ...
        x >= window(1) & x <= window(2);

    if ~any(visible)
        error('No reference samples lie inside the display window.');
    end

    % This model always lies in [0,1], so include that range.
    yMin = min([0; y(visible)]);
    yMax = max([1; y(visible)]);

    if yMin < 0
        lowerLimit = yMin-0.05*(yMax-yMin);
    else
        lowerLimit = 0;
    end

    upperLimit = max(1.30, yMax+0.20*(yMax-lowerLimit));
    limits = [lowerLimit, upperLimit];

    if lowerLimit == 0 && upperLimit < 1.5
        ticks = [0, 0.5, 1];
        return;
    end

    targetStep = (upperLimit-lowerLimit)/4;
    magnitude = 10^floor(log10(targetStep));
    scaledStep = targetStep/magnitude;

    if scaledStep <= 1
        step = magnitude;
    elseif scaledStep <= 2
        step = 2*magnitude;
    elseif scaledStep <= 2.5
        step = 2.5*magnitude;
    elseif scaledStep <= 5
        step = 5*magnitude;
    else
        step = 10*magnitude;
    end

    ticks = ceil(lowerLimit/step)*step : step : ...
        floor(upperLimit/step)*step;

    if numel(ticks) < 2
        ticks = linspace(lowerLimit, upperLimit, 3);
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
        'Interpreter', 'latex', ...
        'FontSize', fontSize, ...
        'FontWeight', 'normal');

    set(ht, ...
        'Units', 'normalized', ...
        'Position', [0, 1.035, 0], ...
        'HorizontalAlignment', 'left');
end