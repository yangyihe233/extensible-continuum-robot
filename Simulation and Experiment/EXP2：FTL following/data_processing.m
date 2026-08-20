clc; clear; close all;

measFile = 'meas_points_three_stage_C3D_NEW1.csv';
errFile  = 'tracking_error_three_stage_C3D_NEW1.csv';
refFile  = 'trajectory_arc_C3D_NEW1.csv';

%% ===== User settings =====xiugai
pointToPlot = 'p02';      % default: plot robot tip p02
errorMode   = 'total';    % 'total' = err_total_mm; use 'p02' for pure tip error

errTh = 15;                % Stage 2 kick filtering threshold, mm
step_ds = 50;             % downsample step for error curve
statStartTime = 10;       % only use data after this time for boxplot/violin/statistics

useFixedAxis = true;
axisRange = [-150 150;    % X range
             -150 150;    % Y range
                0 300];   % Z range

saveFigures = true;

%% ========= 1) Read measured trajectory =========
T = readtable(measFile);
names = T.Properties.VariableNames;

assert(ismember('stage', names), ...
    'Missing column "stage" in %s.', measFile);

stageRaw = T.stage;
if iscell(stageRaw) || isstring(stageRaw) || iscategorical(stageRaw)
    stage = str2double(string(stageRaw));
else
    stage = double(stageRaw);
end

rowID = (1:height(T)).';

%% ========= 2) Read tracking error file if available =========
Terr = table();

if isfile(errFile)
    Terr = readtable(errFile);
    if height(Terr) ~= height(T)
        warning('Error file and measured file have different row counts. Prefer errors inside measured file.');
    end
else
    warning('Error file not found: %s. Will try to compute/use errors from measured file.', errFile);
end

%% ========= 3) Select measured point coordinates =========
if strcmpi(pointToPlot, 'p02') && all(ismember({'p02_x','p02_y','p02_z'}, names))
    x = T.p02_x;
    y = T.p02_y;
    z = T.p02_z;

    pointLabel = 'P02 tip';

    hasRefInMeas = all(ismember({'p02_ref_x','p02_ref_y','p02_ref_z'}, names));
    if hasRefInMeas
        x_ref_meas = T.p02_ref_x;
        y_ref_meas = T.p02_ref_y;
        z_ref_meas = T.p02_ref_z;
    end

elseif strcmpi(pointToPlot, 'p01') && all(ismember({'p01_x','p01_y','p01_z'}, names))
    x = T.p01_x;
    y = T.p01_y;
    z = T.p01_z;

    pointLabel = 'P01 segment endpoint';

    hasRefInMeas = all(ismember({'p01_ref_x','p01_ref_y','p01_ref_z'}, names));
    if hasRefInMeas
        x_ref_meas = T.p01_ref_x;
        y_ref_meas = T.p01_ref_y;
        z_ref_meas = T.p01_ref_z;
    end

elseif all(ismember({'x','y','z'}, names))
    x = T.x;
    y = T.y;
    z = T.z;

    pointLabel = 'Measured trajectory';

    hasRefInMeas = all(ismember({'x_ref','y_ref','z_ref'}, names));
    if hasRefInMeas
        x_ref_meas = T.x_ref;
        y_ref_meas = T.y_ref;
        z_ref_meas = T.z_ref;
    end

else
    error(['Cannot find coordinate columns. Expected either ', ...
           'p02_x/p02_y/p02_z, p01_x/p01_y/p01_z, or x/y/z.']);
end

%% ========= 4) Select error data =========
err_p01   = getVarFromTwoTables(T, Terr, 'err_p01_mm', height(T));
err_p02   = getVarFromTwoTables(T, Terr, 'err_p02_mm', height(T));
err_total = getVarFromTwoTables(T, Terr, 'err_total_mm', height(T));
err_old   = getVarFromTwoTables(T, Terr, 'err_mm', height(T));

switch lower(errorMode)
    case 'total'
        if ~isempty(err_total)
            err_direct = err_total;
            errLabel = 'Total tracking error (mm)';
        elseif ~isempty(err_p02)
            warning('err_total_mm not found. Use err_p02_mm instead.');
            err_direct = err_p02;
            errLabel = 'P02 tip error (mm)';
        else
            error('Cannot find err_total_mm or err_p02_mm.');
        end

    case 'p02'
        if ~isempty(err_p02)
            err_direct = err_p02;
            errLabel = 'P02 tip deviation error (mm)';
        elseif ~isempty(err_old)
            err_direct = err_old;
            errLabel = 'Tracking error (mm)';
        elseif exist('hasRefInMeas','var') && hasRefInMeas
            err_direct = sqrt((x - x_ref_meas).^2 + ...
                              (y - y_ref_meas).^2 + ...
                              (z - z_ref_meas).^2);
            errLabel = 'Computed tip deviation error (mm)';
        else
            error('Cannot find p02 error or reference columns.');
        end

    case 'p01'
        if ~isempty(err_p01)
            err_direct = err_p01;
            errLabel = 'P01 deviation error (mm)';
        else
            error('Cannot find err_p01_mm.');
        end

    otherwise
        error('Unknown errorMode. Use "total", "p02", or "p01".');
end

%% ========= 5) Visualization filter =========
valid_vis = isfinite(x) & isfinite(y) & isfinite(z) & ...
            isfinite(stage) & isfinite(err_direct);

idx1_show = (stage == 1) & valid_vis;

idxStage2 = (stage == 2) & valid_vis;
firstGood2 = find(idxStage2 & err_direct <= errTh, 1, 'first');

idx2_show = false(height(T), 1);

if isempty(firstGood2)
    firstGood2 = inf;
    warning('No Stage 2 sample has error <= %.2f mm. Stage 2 will not be plotted/statistically kept.', errTh);
else
    idx2_show = idxStage2 & rowID >= firstGood2 & err_direct <= errTh;

    fprintf('[VIS] First Stage 2 sample within %.1f mm: row = %d, error = %.3f mm\n', ...
        errTh, firstGood2, err_direct(firstGood2));

    if ismember('t_s', names)
        fprintf('[VIS] First stable Stage 2 time: t = %.3f s\n', T.t_s(firstGood2));
    end
end

idx3_show = (stage == 3) & valid_vis;

fprintf('[VIS] Stage 1 plotted samples: %d\n', nnz(idx1_show));
fprintf('[VIS] Stage 2 plotted samples after filtering: %d\n', nnz(idx2_show));
fprintf('[VIS] Stage 3 plotted samples: %d\n', nnz(idx3_show));

%% ========= 6) Read reference trajectory =========
trajAll = readmatrix(refFile);

assert(size(trajAll,2) >= 3, ...
    'Reference trajectory file must contain at least 3 columns.');

trajAll = trajAll(:, 1:3);
trajAll = trajAll(all(isfinite(trajAll), 2), :);

assert(size(trajAll,1) >= 3, ...
    'trajectory_arc_J1.csv should contain trajectory points plus P1/P2.');

P1 = trajAll(end-1, :).';
P2 = trajAll(end, :).';

trajRef = trajAll(1:end-2, :);

xr = trajRef(:,1);
yr = trajRef(:,2);
zr = trajRef(:,3);

%% ========= 7) 3D trajectory plot =========
figure('Name','Three-stage 3D Trajectory', ...
       'Position',[150, 120, 620, 500]);
clf; hold on; box on;
set(gcf, 'Color', 'w');

cRef    = [0.65 0.65 0.65];
cStage1 = [164 218 204]/255;
cStage2 = [246 153 141]/255;
cStage3 = [255 227 191]/255;
cP      = [0 0 0];

hRef = plot3(xr, yr, zr, '-', ...
    'Color', cRef, ...
    'LineWidth', 3.0);

h1 = plotMasked3(x, y, z, idx1_show, cStage1, 3.0);
h2 = plotMasked3(x, y, z, idx2_show, cStage2, 3.0);
h3 = plotMasked3(x, y, z, idx3_show, cStage3, 3.0);

hP1 = plot3(P1(1), P1(2), P1(3), 'ko', ...
    'MarkerSize', 9, ...
    'LineWidth', 2);

hP2 = plot3(P2(1), P2(2), P2(3), 'ks', ...
    'MarkerSize', 9, ...
    'LineWidth', 2);

text(P1(1), P1(2), P1(3), '  P1', ...
    'FontSize', 11, ...
    'FontWeight', 'bold');

text(P2(1), P2(2), P2(3), '  P2', ...
    'FontSize', 11, ...
    'FontWeight', 'bold');

xlabel('X (mm)');
ylabel('Y (mm)');
zlabel('Z (mm)');
title(sprintf('3D Trajectory: %s', pointLabel));

axis equal;

if useFixedAxis
    xlim(axisRange(1,:));
    ylim(axisRange(2,:));
    zlim(axisRange(3,:));

    xticks(-100:50:100);
    yticks(-100:50:100);
    zticks(0:50:300);
else
    autoSetAxis3D([xr; x(valid_vis)], ...
                  [yr; y(valid_vis)], ...
                  [zr; z(valid_vis)]);
end

camproj('perspective');
view([-63 14]);

% legH = gobjects(0);
% legT = {};
% 
% legH(end+1) = hRef;
% legT{end+1} = 'Reference trajectory';
% 
% if isgraphics(h1)
%     legH(end+1) = h1;
%     legT{end+1} = 'Measured Stage 1';
% end
% 
% if isgraphics(h2)
%     legH(end+1) = h2;
%     legT{end+1} = sprintf('Measured Stage 2 after %.1f mm filter', errTh);
% end
% 
% if isgraphics(h3)
%     legH(end+1) = h3;
%     legT{end+1} = 'Measured Stage 3';
% end

% legH(end+1) = hP1;
% legT{end+1} = 'P1';
% 
% legH(end+1) = hP2;
% legT{end+1} = 'P2';
% 
% legend(legH, legT, 'Location', 'best');

% if saveFigures
%     exportgraphics(gcf, 'three_stage_trajectory_3d.png', 'Resolution', 600);
%     exportgraphics(gcf, 'three_stage_trajectory_3d.eps', 'ContentType','vector');
% end

%% ========= 8) Error curve: original =========
if ismember('t_s', names)
    t_direct = 0.6*T.t_s;
    xLabelStr = 'Time (s)';
else
    t_direct = rowID;
    xLabelStr = 'Sample index';
end

valid_err = isfinite(t_direct) & isfinite(err_direct) & isfinite(stage);

t_err = t_direct(valid_err);
err_plot = err_direct(valid_err);
stage_err = stage(valid_err);

figure('Name','Original Tracking Error', ...
       'Position',[200, 180, 560, 340]);

plot(t_err, err_plot, '-', ...
    'Color', [0.1 0.1 0.1], ...
    'LineWidth', 1.0);

hold on; box on;

xlabel(xLabelStr);
ylabel(errLabel);
title(sprintf('Original tracking error | N=%d | mean=%.3f mm | max=%.3f mm', ...
    numel(err_plot), ...
    mean(err_plot,'omitnan'), ...
    max(err_plot,[],'omitnan')));

yline(3.0, '--', '3 mm', 'LineWidth', 1.0);
yline(5.0, '--', '5 mm', 'LineWidth', 1.0);

addStageChangeLines(t_err, stage_err);

ylim([0, chooseYMax(err_plot, 10)]);
grid on;

% if saveFigures
%     exportgraphics(gcf, 'tracking_error_original.png', 'Resolution', 600);
%     exportgraphics(gcf, 'tracking_error_original.eps', 'ContentType','vector');
% end

%% ========= 9) Error curve: downsampled =========
idx_ds = 1:step_ds:numel(err_plot);

if idx_ds(end) ~= numel(err_plot)
    idx_ds = [idx_ds, numel(err_plot)];
end

t_ds = t_err(idx_ds);
err_ds = err_plot(idx_ds);

figure('Name','Downsampled Tracking Error', ...
       'Position',[220, 200, 560, 340]);

plot(t_ds, err_ds, '-', ...
    'Color', [0 0.4470 0.7410], ...
    'LineWidth', 1.2);

hold on; box on;

xlabel(xLabelStr);
ylabel(errLabel);
title(sprintf('Downsampled error | every %d points | N=%d | mean=%.3f mm | max=%.3f mm', ...
    step_ds, ...
    numel(err_ds), ...
    mean(err_ds,'omitnan'), ...
    max(err_ds,[],'omitnan')));

yline(3.0, '--', '3 mm', 'LineWidth', 1.0);
yline(5.0, '--', '5 mm', 'LineWidth', 1.0);

ylim([0, chooseYMax(err_plot, 10)]);
grid on;

% if saveFigures
%     exportgraphics(gcf, 'tracking_error_downsampled.png', 'Resolution', 600);
%     exportgraphics(gcf, 'tracking_error_downsampled.eps', 'ContentType','vector');
% end

%% ========= 10) Filtered error for boxplot and violin =========
% For boxplot and violin plot:
%   1) only use valid error samples
%   2) only use samples after statStartTime, e.g., t > 10 s
%   3) keep Stage 1 and Stage 3 directly after time filtering
%   4) keep Stage 2 only after kick filtering and error threshold filtering

assert(ismember('t_s', names), ...
    'Column "t_s" is required when filtering boxplot/violin by time.');

stage_valid = stage(valid_err);
row_valid   = rowID(valid_err);
err_valid   = err_direct(valid_err);
t_valid     = T.t_s(valid_err);

idx_time_keep = t_valid > statStartTime;

idx_s1_keep = (stage_valid == 1) & idx_time_keep;

idx_s2_keep = (stage_valid == 2) & ...
              idx_time_keep & ...
              (row_valid >= firstGood2) & ...
              (err_valid <= errTh);

idx_s3_keep = (stage_valid == 3) & idx_time_keep;

idx_keep_all = idx_s1_keep | idx_s2_keep | idx_s3_keep;

err_overall_filtered = err_valid(idx_keep_all);

err_stage1_keep = err_valid(idx_s1_keep);
err_stage2_keep = err_valid(idx_s2_keep);
err_stage3_keep = err_valid(idx_s3_keep);

assert(~isempty(err_overall_filtered), ...
    'No valid filtered error data available for boxplot/violin plot after t > %.2f s.', statStartTime);

n_stage2_total = nnz((stage_valid == 2) & idx_time_keep);
n_stage2_keep  = nnz(idx_s2_keep);
n_stage2_drop  = n_stage2_total - n_stage2_keep;

fprintf('[STATS] Boxplot/violin only use data with t > %.2f s\n', statStartTime);
fprintf('[STATS] Samples after time filter: N = %d\n', nnz(idx_time_keep));

%% ========= 11) Boxplot =========
figure('Name','Boxplot of Filtered Tracking Error', ...
       'Position',[250, 220, 430, 340]);

boxplot(err_overall_filtered, ...
    ones(numel(err_overall_filtered),1), ...
    'Labels', {'Overall'});

box on;

ylabel(errLabel);
title(sprintf('Filtered error | Stage 1 + Stage 2 stable + Stage 3 | N=%d', ...
    numel(err_overall_filtered)));

styleBoxplot();

ylim([0, chooseYMax(err_overall_filtered, 10)]);
grid on;

% if saveFigures
%     exportgraphics(gcf, 'boxplot_overall_error_filtered.png', 'Resolution', 600);
%     exportgraphics(gcf, 'boxplot_overall_error_filtered.eps', 'ContentType','vector');
% end

%% ========= 12) Violin plot =========
err_violin = err_overall_filtered(:);
err_violin = err_violin(isfinite(err_violin));

figure('Name','Violin Plot of Filtered Tracking Error', ...
       'Position',[280, 230, 420, 360]);

hold on; box on;

cBox = [31 102 130] / 255;
cRed = [246 153 141] / 255;

[yDensity, yGrid] = safeKsdensityForError(err_violin);

violinWidth = 0.12;

if max(yDensity) > 0
    xDensity = yDensity / max(yDensity) * violinWidth;
else
    xDensity = zeros(size(yDensity));
end

xCenter = 1;

patch([xCenter - xDensity, fliplr(xCenter + xDensity)], ...
      [yGrid, fliplr(yGrid)], ...
      cBox, ...
      'FaceAlpha', 0.30, ...
      'EdgeColor', cBox, ...
      'LineWidth', 1.0);

boxplot(err_violin, ...
    ones(numel(err_violin),1), ...
    'Positions', xCenter, ...
    'Widths', 0.08, ...
    'Labels', {'Error'}, ...
    'Symbol', '');

set(findobj(gca, 'Tag', 'Box'), ...
    'Color', [0.1 0.1 0.1], ...
    'LineWidth', 1.0);

set(findobj(gca, 'Tag', 'Median'), ...
    'Color', cRed, ...
    'LineWidth', 1.6);

set(findobj(gca, 'Tag', 'Whisker'), ...
    'Color', [0.1 0.1 0.1], ...
    'LineWidth', 0.9);

set(findobj(gca, 'Tag', 'Upper Whisker'), ...
    'Color', [0.1 0.1 0.1], ...
    'LineWidth', 0.9);

set(findobj(gca, 'Tag', 'Lower Whisker'), ...
    'Color', [0.1 0.1 0.1], ...
    'LineWidth', 0.9);

set(findobj(gca, 'Tag', 'Upper Adjacent Value'), 'Visible', 'off');
set(findobj(gca, 'Tag', 'Lower Adjacent Value'), 'Visible', 'off');

ylabel(errLabel);
title(sprintf('Violin plot after removing Stage 2 kick | N=%d', ...
    numel(err_violin)));

set(gca, 'XTick', 1, 'XTickLabel', {'Filtered error'});

ylim([0, chooseYMax(err_violin, 10)]);
grid on;

% if saveFigures
%     exportgraphics(gcf, 'violin_error_filtered.png', 'Resolution', 600);
%     exportgraphics(gcf, 'violin_error_filtered.eps', 'ContentType','vector');
% end

%% ========= 13) Print and save statistics =========
fprintf('\n===== Filtered tracking error summary =====\n');
fprintf('Error mode: %s\n', errorMode);
fprintf('Stage 1 kept: N = %d\n', numel(err_stage1_keep));
fprintf('Stage 2 total: N = %d | kept after filtering: N = %d | removed: N = %d\n', ...
    n_stage2_total, n_stage2_keep, n_stage2_drop);
fprintf('Stage 3 kept: N = %d\n', numel(err_stage3_keep));

fprintf('\nOverall filtered: mean = %.3f, median = %.3f, std = %.3f, max = %.3f, N = %d\n', ...
    mean(err_overall_filtered,'omitnan'), ...
    median(err_overall_filtered,'omitnan'), ...
    std(err_overall_filtered,'omitnan'), ...
    max(err_overall_filtered,[],'omitnan'), ...
    numel(err_overall_filtered));

fprintf('Stage 1: mean = %.3f, median = %.3f, max = %.3f, N = %d\n', ...
    mean(err_stage1_keep,'omitnan'), ...
    median(err_stage1_keep,'omitnan'), ...
    max(err_stage1_keep,[],'omitnan'), ...
    numel(err_stage1_keep));

fprintf('Stage 2 filtered: mean = %.3f, median = %.3f, max = %.3f, N = %d\n', ...
    mean(err_stage2_keep,'omitnan'), ...
    median(err_stage2_keep,'omitnan'), ...
    max(err_stage2_keep,[],'omitnan'), ...
    numel(err_stage2_keep));

fprintf('Stage 3: mean = %.3f, median = %.3f, max = %.3f, N = %d\n', ...
    mean(err_stage3_keep,'omitnan'), ...
    median(err_stage3_keep,'omitnan'), ...
    max(err_stage3_keep,[],'omitnan'), ...
    numel(err_stage3_keep));

Stats = makeStatsTable( ...
    {'Stage 1 kept'; 'Stage 2 filtered'; 'Stage 3 kept'; 'Overall filtered'}, ...
    {err_stage1_keep; err_stage2_keep; err_stage3_keep; err_overall_filtered});

disp(Stats);

% writetable(Stats, 'three_stage_error_stats.csv');


%% ============================================================
%                    Local helper functions
%% ============================================================

function v = getVarFromTwoTables(T1, T2, varName, nRows)
    v = [];

    if istable(T1) && ismember(varName, T1.Properties.VariableNames)
        v = T1.(varName);
        return;
    end

    if istable(T2) && ~isempty(T2) && ismember(varName, T2.Properties.VariableNames)
        v = T2.(varName);

        if numel(v) ~= nRows
            warning('Column %s found in error file, but row count does not match measured file. Ignore it.', varName);
            v = [];
        end

        return;
    end
end


function h = plotMasked3(x, y, z, idx, c, lw)
    if ~any(idx)
        h = gobjects(0);
        return;
    end

    xx = x;
    yy = y;
    zz = z;

    xx(~idx) = NaN;
    yy(~idx) = NaN;
    zz(~idx) = NaN;

    h = plot3(xx, yy, zz, '-', ...
        'Color', c, ...
        'LineWidth', lw);
end


function yMax = chooseYMax(v, minMaxVal)
    v = v(isfinite(v));

    if isempty(v)
        yMax = minMaxVal;
        return;
    end

    vmax = max(v);

    if vmax <= minMaxVal
        yMax = minMaxVal;
    else
        yMax = ceil(vmax / 5) * 5;
    end
end


function addStageChangeLines(t, stage)
    if numel(t) ~= numel(stage)
        return;
    end

    changeIdx = find(diff(stage) ~= 0) + 1;

    for i = 1:numel(changeIdx)
        idx = changeIdx(i);
        if isfinite(t(idx))
            xline(t(idx), '--', sprintf('Stage %d', stage(idx)), ...
                'LineWidth', 0.8, ...
                'LabelVerticalAlignment', 'bottom', ...
                'LabelHorizontalAlignment', 'left');
        end
    end
end


function styleBoxplot()
    cBox = [31 102 130] / 255;
    cRed = [246 153 141] / 255;

    set(findobj(gca, 'Tag', 'Box'), ...
        'Color', cBox, ...
        'LineWidth', 1.2);

    set(findobj(gca, 'Tag', 'Median'), ...
        'Color', cRed, ...
        'LineWidth', 1.5);

    set(findobj(gca, 'Tag', 'Outliers'), ...
        'MarkerEdgeColor', cRed, ...
        'Marker', '+');

    set(findobj(gca, 'Tag', 'Whisker'), ...
        'Color', cBox, ...
        'LineWidth', 1.0);

    set(findobj(gca, 'Tag', 'Upper Whisker'), ...
        'Color', cBox, ...
        'LineWidth', 1.0);

    set(findobj(gca, 'Tag', 'Lower Whisker'), ...
        'Color', cBox, ...
        'LineWidth', 1.0);

    set(findobj(gca, 'Tag', 'Upper Adjacent Value'), ...
        'Color', cBox, ...
        'LineWidth', 1.0);

    set(findobj(gca, 'Tag', 'Lower Adjacent Value'), ...
        'Color', cBox, ...
        'LineWidth', 1.0);
end


function [f, xi] = safeKsdensityForError(data)
    data = data(:);
    data = data(isfinite(data));

    if isempty(data)
        error('No valid data for violin plot.');
    end

    if numel(unique(data)) < 2
        center = data(1);
        xi = linspace(max(0, center - 1), center + 1, 100);
        f = zeros(size(xi));
        [~, idx] = min(abs(xi - center));
        f(idx) = 1;
        return;
    end

    dataMin = min(data);
    dataMax = max(data);
    dataRange = dataMax - dataMin;

    pad = max(1e-6, 0.05 * dataRange);

    supportLow = dataMin - pad;
    supportHigh = dataMax + pad;

    if dataMin >= 0
        supportLow = max(0, supportLow);
    end

    if supportHigh <= supportLow
        supportHigh = supportLow + 1;
    end

    [f, xi] = ksdensity(data, ...
        'NumPoints', 200, ...
        'Support', [supportLow, supportHigh]);

    keep = xi >= 0;
    xi = xi(keep);
    f = f(keep);
end


function Stats = makeStatsTable(labels, dataCell)
    n = numel(dataCell);

    N      = zeros(n,1);
    Mean   = nan(n,1);
    Median = nan(n,1);
    Std    = nan(n,1);
    Max    = nan(n,1);

    for i = 1:n
        v = dataCell{i};
        v = v(:);
        v = v(isfinite(v));

        N(i) = numel(v);

        if ~isempty(v)
            Mean(i)   = mean(v,'omitnan');
            Median(i) = median(v,'omitnan');
            Std(i)    = std(v,'omitnan');
            Max(i)    = max(v,[],'omitnan');
        end
    end

    Stats = table(labels(:), N, Mean, Median, Std, Max, ...
        'VariableNames', {'Group','N','Mean_mm','Median_mm','Std_mm','Max_mm'});
end


function autoSetAxis3D(xAll, yAll, zAll)
    xAll = xAll(isfinite(xAll));
    yAll = yAll(isfinite(yAll));
    zAll = zAll(isfinite(zAll));

    padX = max(10, 0.08 * range(xAll));
    padY = max(10, 0.08 * range(yAll));
    padZ = max(10, 0.08 * range(zAll));

    xlim([min(xAll)-padX, max(xAll)+padX]);
    ylim([min(yAll)-padY, max(yAll)+padY]);
    zlim([max(0, min(zAll)-padZ), max(zAll)+padZ]);
end