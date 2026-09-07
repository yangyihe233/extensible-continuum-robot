clc; clear; close all;

%% ========================================================================
%  SW vs CO comparison on the SAME trajectory, using WAYPOINTS (not time)
%  FULL VERSION - METHOD COLOR + LOCAL STAGE ANNOTATIONS
%
%  Visual convention:
%    SW = muted salmon red (from your violin-plot palette)
%    CO = muted blue       (from your violin-plot palette)
%
%    Error curves are SOLID for both methods.
%    Stage is shown by local dashed separators + text labels:
%      SW stage labels/separators are placed ABOVE the SW error curve.
%      CO stage labels/separators are placed BELOW the CO error curve.
%
%  This keeps METHOD and STAGE visually independent:
%    color -> method
%    local dashed annotation -> stage
%
%  Waypoint mapping:
%    CO: uses explicit controller waypoint counters.
%    SW: maps x_ref/y_ref/z_ref stage-by-stage onto the reference trajectory.
%
%  Default error channels:
%    SW : err_mm
%    CO : err_p02_mm
%
%  Required files in the same folder:
%    meas_points_sw_J1.csv
%    meas_points_co_J1.csv
%    trajectory_arc_J1.csv
% ========================================================================

%% ============================= USER SETTINGS =============================
swFile   = 'meas_points_sw_S3D1.csv';
coFile   = 'meas_points_co_S3D1.csv';
trajFile = 'trajectory_arc_S3D2.csv';

swErrorField = 'err_mm';
coErrorField = 'err_p02_mm';     % change to 'err_total_mm' if needed

% Last two rows of trajectory file are P1 / P2 rather than waypoints
removeLastTwoTrajectoryRows = true;

% Plot settings
errorYLim = [0 20];
showMeanFigure = false;
showCommonComparison = true;
showRuntimeBar = true;
showArcBoundary = false;   % set true only if you also want full-height Arc 1/Arc 2 line
showStageAnnotations = true;

% X axis starts at 0. Upper bound is determined from the last waypoint that
% actually contains SW or CO data, then rounded up to the nearest 10.
forceXAxisStartAtZero = true;

saveOutputs = true;
outputPrefix = 'SW_vs_CO_waypoint_stage_comparison_J1_stage_labels';

% ----------------------------- METHOD COLORS -----------------------------
% Sampled/approximated from the violin plot you showed.
% SW = muted salmon red; CO = muted blue.
cSW = [212 147 136] / 255;
cCO = [57 98 124] / 255;

% --------------------------- STAGE ANNOTATIONS ----------------------------
% Stage is NOT encoded by line style anymore. Both method curves are solid.
% SW: stage labels/separators above the SW curve.
% CO: stage labels/separators below the CO curve.
stageSeparatorLineWidth = 1.2;
stageSeparatorHeight = 0.95;   % height of each short dashed separator (mm in y-axis units)
stageLabelOffsetSW = 1.15;     % label above local SW curve
stageLabelOffsetCO = 1.05;     % label below local CO curve

% Line widths
swLineWidth = 2.5;
coLineWidth = 2.5;

%% ============================= 1) LOAD DATA ===============================
assert(isfile(swFile),   'Cannot find %s', swFile);
assert(isfile(coFile),   'Cannot find %s', coFile);
assert(isfile(trajFile), 'Cannot find %s', trajFile);

SW = readtable(swFile);
CO = readtable(coFile);

assert(any(strcmp(SW.Properties.VariableNames, swErrorField)), ...
    'SW file does not contain error field "%s".', swErrorField);
assert(any(strcmp(CO.Properties.VariableNames, coErrorField)), ...
    'CO file does not contain error field "%s".', coErrorField);

assert(any(strcmp(SW.Properties.VariableNames,'stage')), ...
    'SW file must contain stage.');
assert(any(strcmp(CO.Properties.VariableNames,'stage')), ...
    'CO file must contain stage.');

assert(all(ismember({'x_ref','y_ref','z_ref'}, SW.Properties.VariableNames)), ...
    'SW file must contain x_ref, y_ref, z_ref.');

needCO = {'k_arc1_p01','k_arc1_p02','k_arc2_p02'};
assert(all(ismember(needCO, CO.Properties.VariableNames)), ...
    ['CO file must contain k_arc1_p01, k_arc1_p02, k_arc2_p02. ' ...
     'This version uses the controller waypoint indices directly.']);

%% ===================== 2) CANONICAL REFERENCE WAYPOINTS ==================
trajAll = readmatrix(trajFile);
trajAll = trajAll(:,1:3);
trajAll = trajAll(all(isfinite(trajAll),2),:);

if removeLastTwoTrajectoryRows
    assert(size(trajAll,1) >= 3, ...
        'Trajectory file must contain trajectory points plus final P1/P2 rows.');
    trajRef = trajAll(1:end-2,:);
else
    trajRef = trajAll;
end

nWaypoints = size(trajRef,1);
waypointID = (1:nWaypoints).';

% Infer Arc-1 and Arc-2 waypoint counts from the CO controller counters.
nArc1 = max([CO.k_arc1_p01; CO.k_arc1_p02], [], 'omitnan');
nArc2 = max(CO.k_arc2_p02, [], 'omitnan');

nArc1 = round(nArc1);
nArc2 = round(nArc2);

assert(nArc1 >= 1 && nArc2 >= 1, 'Could not infer Arc 1 / Arc 2 sizes.');
assert(nWaypoints >= nArc1 + nArc2, ...
    ['Canonical trajectory has %d waypoints, but CO counters imply at least ' ...
     '%d (= %d + %d). Check trajectory_arc_J1.csv.'], ...
     nWaypoints, nArc1+nArc2, nArc1, nArc2);

if nWaypoints ~= nArc1 + nArc2
    warning(['Canonical trajectory has %d waypoints, while CO counters imply %d. ' ...
             'Only the first %d waypoints are treated as Arc1+Arc2 here.'], ...
             nWaypoints, nArc1+nArc2, nArc1+nArc2);
end

arc1Idx = 1:nArc1;
arc2Idx = nArc1 + (1:nArc2);

fprintf('\n============================================================\n');
fprintf('Canonical waypoints: %d\n', nWaypoints);
fprintf('Arc 1 waypoint count: %d\n', nArc1);
fprintf('Arc 2 waypoint count: %d\n', nArc2);
fprintf('Arc boundary: %d / %d\n', nArc1, nArc1+1);
fprintf('SW error channel: %s\n', swErrorField);
fprintf('CO error channel: %s\n', coErrorField);
fprintf('SW color: salmon red [212 147 136] / 255\n');
fprintf('CO color: muted blue [57 98 124] / 255\n');
fprintf('Stage display: SW labels above curve; CO labels below curve; local dashed separators\n');
fprintf('============================================================\n\n');

%% ====================== 3) BUILD TRUE WAYPOINT AXES =======================
% CO: use explicit controller waypoint indices.
coWp = nan(height(CO),1);

idxCO1 = CO.stage == 1;
idxCO2 = CO.stage == 2;
idxCO3 = CO.stage == 3;

% CO Stage 1: P02 is on Arc 1
coWp(idxCO1) = CO.k_arc1_p02(idxCO1);

% CO Stage 2 / Stage 3: P02 is on Arc 2
coWp(idxCO2 | idxCO3) = nArc1 + CO.k_arc2_p02(idxCO2 | idxCO3);

% SW: no explicit waypoint counter, so map reference position stage-by-stage.
swRef = [SW.x_ref, SW.y_ref, SW.z_ref];
swWp = nan(height(SW),1);
swMapDist = nan(height(SW),1);

idxSW1 = SW.stage == 1;
idxSW2 = SW.stage == 2;

[swLocal1, swDist1] = map_points_to_waypoints(swRef(idxSW1,:), trajRef(arc1Idx,:));
swWp(idxSW1) = swLocal1;
swMapDist(idxSW1) = swDist1;

[swLocal2, swDist2] = map_points_to_waypoints(swRef(idxSW2,:), trajRef(arc2Idx,:));
swWp(idxSW2) = nArc1 + swLocal2;
swMapDist(idxSW2) = swDist2;

% Error channels
swErr = SW.(swErrorField);
coErr = CO.(coErrorField);

% Valid rows
swValid = isfinite(swWp) & isfinite(swErr) & swWp >= 1 & swWp <= nWaypoints;
coValid = isfinite(coWp) & isfinite(coErr) & coWp >= 1 & coWp <= nWaypoints;

fprintf('Raw sample mapping / indexing:\n');
fprintf('  SW valid samples: %d / %d\n', nnz(swValid), height(SW));
fprintf('  CO valid samples: %d / %d\n', nnz(coValid), height(CO));

if any(isfinite(swMapDist(swValid)))
    fprintf('  SW mapping distance: mean %.6f mm | max %.6f mm\n', ...
        mean(swMapDist(swValid),'omitnan'), ...
        max(swMapDist(swValid),[],'omitnan'));
end

%% ================== 4) AGGREGATE EACH METHOD BY STAGE ====================
swStages = unique(SW.stage(swValid));
coStages = unique(CO.stage(coValid));
swStages = swStages(isfinite(swStages));
coStages = coStages(isfinite(coStages));

SWstage = struct();
for i = 1:numel(swStages)
    s = swStages(i);
    m = swValid & SW.stage == s;
    SWstage(i).stage = s;
    SWstage(i).stats = aggregate_waypoint_error(swWp(m), swErr(m), nWaypoints);
end

COstage = struct();
for i = 1:numel(coStages)
    s = coStages(i);
    m = coValid & CO.stage == s;
    COstage(i).stage = s;
    COstage(i).stats = aggregate_waypoint_error(coWp(m), coErr(m), nWaypoints);
end

% Overall per-method aggregation
SWwp = aggregate_waypoint_error(swWp(swValid), swErr(swValid), nWaypoints);
COwp = aggregate_waypoint_error(coWp(coValid), coErr(coValid), nWaypoints);

swCoverage = SWwp.N > 0;
coCoverage = COwp.N > 0;
commonMask = swCoverage & coCoverage;
allCoverage = swCoverage | coCoverage;

fprintf('\nWaypoint coverage:\n');
print_stage_coverage('SW', SWstage);
print_stage_coverage('CO', COstage);
fprintf('  SW ALL: %d waypoints | range %d-%d\n', ...
    nnz(swCoverage), first_idx(swCoverage), last_idx(swCoverage));
fprintf('  CO ALL: %d waypoints | range %d-%d\n', ...
    nnz(coCoverage), first_idx(coCoverage), last_idx(coCoverage));
fprintf('  COMMON: %d waypoints\n\n', nnz(commonMask));

% X-axis upper limit based ONLY on plotted data, not unused trajectory rows.
lastVisibleWp = last_idx(allCoverage);
xUpper = ceil(lastVisibleWp / 10) * 10;
if xUpper < 10
    xUpper = 10;
end

%% ============== 5) MAIN FIGURE: ALL WAYPOINTS + STAGES ==================
figure('Name','SW vs CO - Full RMS Error by Waypoint and Stage', ...
       'Color','w','Position',[140 120 1000 520]);
hold on; box on;

% Plot one continuous solid curve per METHOD.
% Missing waypoints remain NaN, so MATLAB naturally breaks the line there.
hSW = plot(waypointID, SWwp.RMS, '-', ...
    'Color', cSW, ...
    'LineWidth', swLineWidth);

hCO = plot(waypointID, COwp.RMS, '-', ...
    'Color', cCO, ...
    'LineWidth', coLineWidth);

% Optional full-height Arc boundary. Off by default because the local stage
% annotations already show the control-stage structure more clearly.
if showArcBoundary
    xline(nArc1 + 0.5, ':', 'Arc 1 / Arc 2', ...
        'Color', [0.35 0.35 0.35], ...
        'LineWidth', 1.0, ...
        'LabelVerticalAlignment','bottom', ...
        'HandleVisibility','off');
end

% Stage annotations:
%   SW -> ABOVE its error curve (2 stages => 1 dashed separator)
%   CO -> BELOW its error curve (3 stages => 2 dashed separators)
if showStageAnnotations
    annotate_method_stages(SWstage, waypointID, cSW, 'above', errorYLim, ...
        stageSeparatorHeight, stageSeparatorLineWidth, stageLabelOffsetSW);

    annotate_method_stages(COstage, waypointID, cCO, 'below', errorYLim, ...
        stageSeparatorHeight, stageSeparatorLineWidth, stageLabelOffsetCO);
end

xlabel('Waypoint');
ylabel('RMS tracking error (mm)');
title('Tracking error over all available waypoints');
legend([hSW hCO], {'SW','CO'}, 'Location','best');
ylim(errorYLim);

% Horizontal axis starts at 0.
if forceXAxisStartAtZero
    xlim([0 xUpper]);
else
    xlim([max(1, first_idx(allCoverage)-2), lastVisibleWp]);
end

if xUpper <= 300
    xticks(0:20:xUpper);
else
    xticks(0:50:xUpper);
end

if saveOutputs
    exportgraphics(gcf, [outputPrefix '_FULL_RMS_by_stage.png'], 'Resolution', 600);
    exportgraphics(gcf, [outputPrefix '_FULL_RMS_by_stage.eps'], 'ContentType','vector');
end

%% ================= 6) OPTIONAL FULL MEAN ERROR BY STAGE ===================
if showMeanFigure
    figure('Name','SW vs CO - Full Mean Error by Waypoint and Stage', ...
           'Color','w','Position',[160 140 1000 520]);
    hold on; box on;

    hSWm = plot(waypointID, SWwp.Mean, '-', ...
        'Color', cSW, 'LineWidth', swLineWidth);
    hCOm = plot(waypointID, COwp.Mean, '-', ...
        'Color', cCO, 'LineWidth', coLineWidth);

    if showArcBoundary
        xline(nArc1 + 0.5, ':', 'Arc 1 / Arc 2', ...
            'Color', [0.35 0.35 0.35], ...
            'LineWidth', 1.0, ...
            'HandleVisibility','off');
    end

    if showStageAnnotations
        annotate_method_stages_with_field(SWstage, waypointID, cSW, 'above', errorYLim, ...
            stageSeparatorHeight, stageSeparatorLineWidth, stageLabelOffsetSW, 'Mean');
        annotate_method_stages_with_field(COstage, waypointID, cCO, 'below', errorYLim, ...
            stageSeparatorHeight, stageSeparatorLineWidth, stageLabelOffsetCO, 'Mean');
    end

    xlabel('Waypoint');
    ylabel('Mean tracking error (mm)');
    title('Mean tracking error over all available waypoints');
    legend([hSWm hCOm], {'SW','CO'}, 'Location','best');
    ylim(errorYLim);

    if forceXAxisStartAtZero
        xlim([0 xUpper]);
    end

    if xUpper <= 300
        xticks(0:20:xUpper);
    else
        xticks(0:50:xUpper);
    end

    if saveOutputs
        exportgraphics(gcf, [outputPrefix '_FULL_MEAN_by_stage.png'], 'Resolution', 600);
        exportgraphics(gcf, [outputPrefix '_FULL_MEAN_by_stage.eps'], 'ContentType','vector');
    end
end

%% =========== 7) SECONDARY FIGURE: COMMON-WAYPOINT COMPARISON =============
% Here stages are combined because this figure is for strict numerical
% SW-vs-CO comparison on exactly the same spatial waypoints.
% Method is encoded by the same fixed colors used above.
if showCommonComparison && any(commonMask)
    commonWp = waypointID(commonMask);

    figure('Name','SW vs CO - Common Waypoint RMS Comparison', ...
           'Color','w','Position',[190 170 900 460]);
    hold on; box on;

    swCommonPlot = nan(nWaypoints,1);
    coCommonPlot = nan(nWaypoints,1);
    swCommonPlot(commonMask) = SWwp.RMS(commonMask);
    coCommonPlot(commonMask) = COwp.RMS(commonMask);

    plot(waypointID, swCommonPlot, '-', ...
        'Color', cSW, 'LineWidth', swLineWidth);
    plot(waypointID, coCommonPlot, '-', ...
        'Color', cCO, 'LineWidth', coLineWidth);

    xlabel('Waypoint');
    ylabel('RMS tracking error (mm)');
    title(sprintf('Fair comparison on common waypoints only | N_{wp}=%d', ...
        nnz(commonMask)));
    legend({'SW','CO'}, 'Location','best');
    ylim(errorYLim);

    % Start from 0 as requested, while ending near the common data.
    commonXUpper = ceil(max(commonWp)/10)*10;
    xlim([0 commonXUpper]);

    if commonXUpper <= 300
        xticks(0:20:commonXUpper);
    else
        xticks(0:50:commonXUpper);
    end

    if showArcBoundary && max(commonWp) > nArc1
        xline(nArc1 + 0.5, ':', 'Arc 1 / Arc 2', ...
            'Color', [0.25 0.25 0.25], ...
            'LineWidth', 1.0, ...
            'HandleVisibility','off');
    end

    if saveOutputs
        exportgraphics(gcf, [outputPrefix '_COMMON_RMS.png'], 'Resolution', 600);
        exportgraphics(gcf, [outputPrefix '_COMMON_RMS.eps'], 'ContentType','vector');
    end
end

%% ====================== 8) FAIR SUMMARY STATISTICS ========================
swRuntime_s = get_runtime_seconds(SW);
coRuntime_s = get_runtime_seconds(CO);

if any(commonMask)
    swRmsCommon = SWwp.RMS(commonMask);
    coRmsCommon = COwp.RMS(commonMask);

    SW_RMS_common = sqrt(mean(swRmsCommon.^2,'omitnan'));
    CO_RMS_common = sqrt(mean(coRmsCommon.^2,'omitnan'));

    SW_meanWpRMS = mean(swRmsCommon,'omitnan');
    CO_meanWpRMS = mean(coRmsCommon,'omitnan');

    SW_medianWpRMS = median(swRmsCommon,'omitnan');
    CO_medianWpRMS = median(coRmsCommon,'omitnan');

    SW_maxWpRMS = max(swRmsCommon,[],'omitnan');
    CO_maxWpRMS = max(coRmsCommon,[],'omitnan');
else
    SW_RMS_common = NaN; CO_RMS_common = NaN;
    SW_meanWpRMS = NaN; CO_meanWpRMS = NaN;
    SW_medianWpRMS = NaN; CO_medianWpRMS = NaN;
    SW_maxWpRMS = NaN; CO_maxWpRMS = NaN;
end

Summary = table( ...
    ["SW";"CO"], ...
    [nnz(swCoverage); nnz(coCoverage)], ...
    [nnz(commonMask); nnz(commonMask)], ...
    [SW_RMS_common; CO_RMS_common], ...
    [SW_meanWpRMS; CO_meanWpRMS], ...
    [SW_medianWpRMS; CO_medianWpRMS], ...
    [SW_maxWpRMS; CO_maxWpRMS], ...
    [swRuntime_s; coRuntime_s], ...
    'VariableNames', { ...
    'Method', ...
    'AllCoveredWaypoints', ...
    'CommonWaypointsUsedForFairComparison', ...
    'RMS_of_waypoint_RMS_common_mm', ...
    'Mean_waypoint_RMS_common_mm', ...
    'Median_waypoint_RMS_common_mm', ...
    'Max_waypoint_RMS_common_mm', ...
    'Runtime_s'});

fprintf('\n================ SUMMARY ================\n');
disp(Summary);

if isfinite(swRuntime_s) && isfinite(coRuntime_s)
    fprintf('Runtime ratio CO / SW = %.3f\n', coRuntime_s/swRuntime_s);
end

%% =========================== 9) RUNTIME FIGURE ============================
if showRuntimeBar && isfinite(swRuntime_s) && isfinite(coRuntime_s)
    figure('Name','Runtime Comparison', ...
           'Color','w','Position',[260 220 430 340]);

    % Use the same method colors as the tracking-error figures.
    b = bar([swRuntime_s, coRuntime_s], 'FaceColor','flat');
    b.CData(1,:) = cSW;
    b.CData(2,:) = cCO;

    box on;
    set(gca,'XTick',1:2,'XTickLabel',{'SW','CO'});
    ylabel('Total runtime (s)');
    title('Execution time');

    if saveOutputs
        exportgraphics(gcf, [outputPrefix '_runtime.png'], 'Resolution', 600);
        exportgraphics(gcf, [outputPrefix '_runtime.eps'], 'ContentType','vector');
    end
end

%% ============================= 10) EXPORT DATA =============================
WaypointComparison = table( ...
    waypointID, ...
    SWwp.N, SWwp.Mean, SWwp.RMS, SWwp.Median, SWwp.Max, ...
    COwp.N, COwp.Mean, COwp.RMS, COwp.Median, COwp.Max, ...
    swCoverage, coCoverage, commonMask, ...
    COwp.RMS - SWwp.RMS, ...
    'VariableNames', { ...
    'Waypoint', ...
    'SW_N','SW_Mean_mm','SW_RMS_mm','SW_Median_mm','SW_Max_mm', ...
    'CO_N','CO_Mean_mm','CO_RMS_mm','CO_Median_mm','CO_Max_mm', ...
    'SW_HasData','CO_HasData','IsCommonWaypoint', ...
    'CO_minus_SW_RMS_mm'});

StageTable = build_stage_table(waypointID, SWstage, COstage);

if saveOutputs
    writetable(WaypointComparison, [outputPrefix '_by_waypoint.csv']);
    writetable(StageTable, [outputPrefix '_by_waypoint_and_stage.csv']);
    writetable(Summary, [outputPrefix '_summary.csv']);
end

fprintf('\nDone.\n');
fprintf('Main figure: method is encoded by COLOR; stages are local dashed annotations.\n');
fprintf('SW = salmon red; CO = muted blue.\n');
fprintf('X axis starts at 0 and ends at %d for this data.\n', xUpper);
if saveOutputs
    fprintf('Saved output prefix: %s\n', outputPrefix);
end

%% ========================================================================
%                              LOCAL FUNCTIONS
% ========================================================================

function runtime_s = get_runtime_seconds(T)
    runtime_s = NaN;
    if any(strcmp(T.Properties.VariableNames,'t_s'))
        t = T.t_s;
        t = t(isfinite(t));
        if numel(t) >= 2
            runtime_s = max(t) - min(t);
        end
    end
end

function [wpIdx, minDist] = map_points_to_waypoints(P, trajSegment)
    n = size(P,1);
    wpIdx = nan(n,1);
    minDist = nan(n,1);

    for i = 1:n
        p = P(i,:);
        if ~all(isfinite(p))
            continue;
        end

        d2 = sum((trajSegment - p).^2, 2);
        [bestD2, idx] = min(d2);
        wpIdx(i) = idx;
        minDist(i) = sqrt(bestD2);
    end
end

function S = aggregate_waypoint_error(wpIdx, err, nWaypoints)
    S.N      = zeros(nWaypoints,1);
    S.Mean   = nan(nWaypoints,1);
    S.RMS    = nan(nWaypoints,1);
    S.Median = nan(nWaypoints,1);
    S.Max    = nan(nWaypoints,1);

    for k = 1:nWaypoints
        e = err(wpIdx == k);
        e = e(isfinite(e));
        if isempty(e)
            continue;
        end

        S.N(k)      = numel(e);
        S.Mean(k)   = mean(e,'omitnan');
        S.RMS(k)    = sqrt(mean(e.^2,'omitnan'));
        S.Median(k) = median(e,'omitnan');
        S.Max(k)    = max(e,[],'omitnan');
    end
end

function ls = get_stage_linestyle(stageID, styleList)
    s = round(stageID);
    if s >= 1 && s <= numel(styleList)
        ls = styleList{s};
    else
        ls = '-.';
    end
end

function print_stage_coverage(methodName, stageStruct)
    for i = 1:numel(stageStruct)
        m = stageStruct(i).stats.N > 0;
        if any(m)
            fprintf('  %s Stage %g: %d waypoints | range %d-%d\n', ...
                methodName, stageStruct(i).stage, nnz(m), ...
                find(m,1,'first'), find(m,1,'last'));
        end
    end
end

function idx = first_idx(mask)
    idx = find(mask,1,'first');
    if isempty(idx)
        idx = 1;
    end
end

function idx = last_idx(mask)
    idx = find(mask,1,'last');
    if isempty(idx)
        idx = numel(mask);
    end
end

function mark_stage_endpoints_by_method(stageStruct, waypointID, methodColor)
    for i = 1:numel(stageStruct)
        y = stageStruct(i).stats.RMS;
        m = isfinite(y);
        if ~any(m)
            continue;
        end

        k1 = find(m,1,'first');
        k2 = find(m,1,'last');

        plot(waypointID(k1), y(k1), 'o', ...
            'Color', methodColor, ...
            'MarkerFaceColor', methodColor, ...
            'MarkerSize', 4.5, ...
            'HandleVisibility','off');

        plot(waypointID(k2), y(k2), 'o', ...
            'Color', methodColor, ...
            'MarkerFaceColor', methodColor, ...
            'MarkerSize', 4.5, ...
            'HandleVisibility','off');
    end
end


function annotate_method_stages(stageStruct, waypointID, methodColor, positionMode, yLim, sepHeight, sepLineWidth, labelOffset)
    % Convenience wrapper for RMS field.
    annotate_method_stages_with_field(stageStruct, waypointID, methodColor, ...
        positionMode, yLim, sepHeight, sepLineWidth, labelOffset, 'RMS');
end

function annotate_method_stages_with_field(stageStruct, waypointID, methodColor, positionMode, yLim, sepHeight, sepLineWidth, labelOffset, fieldName)
    % Draw short dashed separators and stage labels near one method curve.
    %
    % ABOVE mode (SW):
    %   - labels are placed above each stage's local error curve
    %   - separators are short dashed vertical lines above the curve
    %
    % BELOW mode (CO):
    %   - labels are placed below each stage's local error curve
    %   - separators are short dashed vertical lines below the curve
    %
    % The separator between Stage i and Stage i+1 is placed at
    % first_waypoint(Stage i+1) - 0.5. This marks the actual onset of the
    % next logged stage instead of the midpoint of a potentially large gap.

    if isempty(stageStruct)
        return;
    end

    % Sort explicitly by stage number.
    [~, ord] = sort([stageStruct.stage]);
    stageStruct = stageStruct(ord);

    nS = numel(stageStruct);
    xStart = nan(nS,1);
    xEnd   = nan(nS,1);
    yMed   = nan(nS,1);

    for i = 1:nS
        st = stageStruct(i).stats;
        y = st.(fieldName);
        m = isfinite(y) & st.N > 0;
        if ~any(m)
            continue;
        end

        k1 = find(m,1,'first');
        k2 = find(m,1,'last');
        xStart(i) = waypointID(k1);
        xEnd(i)   = waypointID(k2);
        yMed(i)   = median(y(m),'omitnan');

        xText = (xStart(i) + xEnd(i)) / 2;

        if strcmpi(positionMode,'above')
            yText = yMed(i) + labelOffset;
            yText = min(yText, yLim(2) - 0.55);
            va = 'bottom';
        else
            yText = yMed(i) - labelOffset;
            yText = max(yText, yLim(1) + 0.55);
            va = 'top';
        end

        text(xText, yText, sprintf('Stage %g', stageStruct(i).stage), ...
            'Color', methodColor, ...
            'FontSize', 10.5, ...
            'FontWeight', 'bold', ...
            'HorizontalAlignment', 'center', ...
            'VerticalAlignment', va, ...
            'BackgroundColor', 'w', ...
            'Clipping', 'on', ...
            'HandleVisibility', 'off');
    end

    % Short local separators between adjacent stages.
    for i = 1:nS-1
        if ~isfinite(xStart(i+1))
            continue;
        end

        xSep = xStart(i+1) - 0.5;

        % Robust local reference y: use a few end samples of current stage
        % and a few start samples of next stage, then take the median.
        yNear = [];

        stA = stageStruct(i).stats;
        yA = stA.(fieldName);
        idxA = find(isfinite(yA) & stA.N > 0);
        if ~isempty(idxA)
            nA = numel(idxA);
            idxA = idxA(max(1,nA-4):nA);
            yNear = [yNear; yA(idxA)]; %#ok<AGROW>
        end

        stB = stageStruct(i+1).stats;
        yB = stB.(fieldName);
        idxB = find(isfinite(yB) & stB.N > 0);
        if ~isempty(idxB)
            idxB = idxB(1:min(5,numel(idxB)));
            yNear = [yNear; yB(idxB)]; %#ok<AGROW>
        end

        if isempty(yNear)
            continue;
        end

        yRef = median(yNear,'omitnan');

        if strcmpi(positionMode,'above')
            y1 = yRef + 0.28;
            y2 = y1 + sepHeight;
            if y2 > yLim(2)-0.15
                shift = y2 - (yLim(2)-0.15);
                y1 = y1 - shift;
                y2 = y2 - shift;
            end
        else
            y2 = yRef - 0.28;
            y1 = y2 - sepHeight;
            if y1 < yLim(1)+0.15
                shift = (yLim(1)+0.15) - y1;
                y1 = y1 + shift;
                y2 = y2 + shift;
            end
        end

        plot([xSep xSep], [y1 y2], '--', ...
            'Color', methodColor, ...
            'LineWidth', sepLineWidth, ...
            'HandleVisibility', 'off');
    end
end

function Tlong = build_stage_table(waypointID, SWstage, COstage)
    Method = strings(0,1);
    Stage = zeros(0,1);
    Waypoint = zeros(0,1);
    N = zeros(0,1);
    Mean_mm = zeros(0,1);
    RMS_mm = zeros(0,1);
    Median_mm = zeros(0,1);
    Max_mm = zeros(0,1);

    for i = 1:numel(SWstage)
        st = SWstage(i).stats;
        m = st.N > 0;
        n = nnz(m);

        Method = [Method; repmat("SW",n,1)]; %#ok<AGROW>
        Stage = [Stage; repmat(SWstage(i).stage,n,1)]; %#ok<AGROW>
        Waypoint = [Waypoint; waypointID(m)]; %#ok<AGROW>
        N = [N; st.N(m)]; %#ok<AGROW>
        Mean_mm = [Mean_mm; st.Mean(m)]; %#ok<AGROW>
        RMS_mm = [RMS_mm; st.RMS(m)]; %#ok<AGROW>
        Median_mm = [Median_mm; st.Median(m)]; %#ok<AGROW>
        Max_mm = [Max_mm; st.Max(m)]; %#ok<AGROW>
    end

    for i = 1:numel(COstage)
        st = COstage(i).stats;
        m = st.N > 0;
        n = nnz(m);

        Method = [Method; repmat("CO",n,1)]; %#ok<AGROW>
        Stage = [Stage; repmat(COstage(i).stage,n,1)]; %#ok<AGROW>
        Waypoint = [Waypoint; waypointID(m)]; %#ok<AGROW>
        N = [N; st.N(m)]; %#ok<AGROW>
        Mean_mm = [Mean_mm; st.Mean(m)]; %#ok<AGROW>
        RMS_mm = [RMS_mm; st.RMS(m)]; %#ok<AGROW>
        Median_mm = [Median_mm; st.Median(m)]; %#ok<AGROW>
        Max_mm = [Max_mm; st.Max(m)]; %#ok<AGROW>
    end

    Tlong = table(Method,Stage,Waypoint,N,Mean_mm,RMS_mm,Median_mm,Max_mm);
end
