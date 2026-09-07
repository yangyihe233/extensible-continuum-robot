clc; clear; close all;

measFile = 'meas_points_sw_.csv';
errFile  = 'tracking_error_sw_.csv';
refFile  = 'trajectory_arc_C3D_NEW.csv';

%% ========= 1) Read measured trajectory =========
T = readtable(measFile);

needCols = {'x','y','z'};
for i = 1:numel(needCols)
    assert(any(strcmp(T.Properties.VariableNames, needCols{i})), ...
        'Missing column "%s" in %s', needCols{i}, measFile);
end

x = T.x;
y = T.y;
z = T.z;

% Optional: stage information, if available
hasStage = any(strcmp(T.Properties.VariableNames, 'stage'));
if hasStage
    stage = T.stage;
end

%% ========= 1.5) Visualization filter =========
% Stage 1: show all
% Stage 2: only show data after error first enters <= 5 mm,
%          and only keep points with error <= 5 mm

errTh = 5;   % mm

assert(hasStage, 'Missing column "stage". Need stage information.');

% Get error
if any(strcmp(T.Properties.VariableNames, 'err_mm'))
    err_vis = T.err_mm;
elseif all(ismember({'x','y','z','x_ref','y_ref','z_ref'}, T.Properties.VariableNames))
    err_vis = sqrt((T.x - T.x_ref).^2 + ...
                   (T.y - T.y_ref).^2 + ...
                   (T.z - T.z_ref).^2);
else
    Terr = readtable(errFile);
    assert(height(Terr) == height(T), ...
        'tracking_error.csv and meas_points.csv must have the same number of rows.');
    err_vis = Terr.err_mm;
end

rowID = (1:height(T)).';

valid_vis = isfinite(x) & isfinite(y) & isfinite(z) & ...
            isfinite(stage) & isfinite(err_vis);

% Stage 1 完整显示
idx1_show = (stage == 1) & valid_vis;

% Stage 2 只显示进入 5mm 之后，并且当前误差仍 <= 5mm 的点
idxStage2 = (stage == 2) & valid_vis;

firstGood = find(idxStage2 & err_vis <= errTh, 1, 'first');

idx2_show = false(height(T), 1);

if isempty(firstGood)
    warning('No Stage 2 sample has error <= %.2f mm. Stage 2 will not be plotted.', errTh);
else
    idx2_show = idxStage2 & rowID >= firstGood & err_vis <= errTh;

    fprintf('[VIS] First Stage 2 sample within %.1f mm: row=%d, err=%.3f mm\n', ...
        errTh, firstGood, err_vis(firstGood));

    if any(strcmp(T.Properties.VariableNames, 't_s'))
        fprintf('[VIS] First stable time: t = %.3f s\n', T.t_s(firstGood));
    end

    fprintf('[VIS] Stage 1 plotted samples: %d\n', nnz(idx1_show));
    fprintf('[VIS] Filtered Stage 2 plotted samples: %d\n', nnz(idx2_show));
end

% 用 NaN mask 避免 Stage 2 被隐藏的点之间强行连线
x2_plot = x;
y2_plot = y;
z2_plot = z;

x2_plot(~idx2_show) = NaN;
y2_plot(~idx2_show) = NaN;
z2_plot(~idx2_show) = NaN;
%% ========= 2) Read reference trajectory from trajectory_arc.csv =========
trajAll = readmatrix(refFile);

% Keep first 3 columns only
trajAll = trajAll(:, 1:3);

% Remove invalid rows if any
trajAll = trajAll(all(isfinite(trajAll), 2), :);

assert(size(trajAll,1) >= 3, 'trajectory_arc.csv should contain trajectory points plus P1/P2.');

% In your control code:
% last second row = P1
% last row        = P2
P1 = trajAll(end-1, :).';
P2 = trajAll(end, :).';

% Real reference trajectory excludes the last two rows
trajRef = trajAll(1:end-2, :);

xr = trajRef(:,1);
yr = trajRef(:,2);
zr = trajRef(:,3);


%% ========= 3) 3D trajectory + projections on XY / XZ / YZ planes =========
figure('Name','3D Trajectory with Plane Projections');
clf; hold on; box on;
set(gcf,'color','w');

cSalmon = [246 153 141] / 255;   % R246 G153 B141
cMint   = [164 218 204] / 255;   % R164 G218 B204
cRef = [0.65 0.65 0.65];      % 原本/reference轨迹：灰色
cRefProj = [0.75 0.75 0.75];  % 原本/reference投影：浅灰色

% -------- axis range --------
xmin = -150; xmax = 150;
ymin = -150; ymax = 150;
zmin = 0;    zmax = 300;

% stage index
idx1 = idx1_show;   % Stage 1 全部显示
idx2 = idx2_show;   % Stage 2 只显示 error <= 5 mm 的稳定部分

% -------- main 3D trajectories --------
hRef3D = plot3(xr, yr, zr, '-', ...
    'Color', cRef, 'LineWidth', 1.5);

if any(idx1)
    hMeas1 = plot3(x(idx1), y(idx1), z(idx1), 'color',[164 218 204]/255, ...
        'MarkerSize', 8, 'LineWidth', 1.5);
else
    hMeas1 = [];
end

if any(idx2)
    hMeas2 = plot3(x2_plot, y2_plot, z2_plot, 'color',[246 153 141]/255, ...
        'MarkerSize', 8, 'LineWidth', 1.5);
else
    hMeas2 = [];
end

% hRefXY = plot3(xr, yr, zmin * ones(size(zr)), '--', ...
%     'Color', cRefProj, 'LineWidth', 3);
% 
% hRefXZ = plot3(xr, ymin * ones(size(yr)), zr, '--', ...
%     'Color', cRefProj, 'LineWidth', 3);
% 
% hRefYZ = plot3(xmax * ones(size(xr)), yr, zr, '--', ...
%     'Color', cRefProj, 'LineWidth', 3);


% % -------- projections of measured trajectory --------
% if any(idx1)
%     plot3(x(idx1), y(idx1), zmin * ones(sum(idx1),1), 'color',[0 0.4470 0.7410], 'LineWidth', 3.2); % XY
%     plot3(x(idx1), ymin * ones(sum(idx1),1), z(idx1), 'color',[0 0.4470 0.7410], 'LineWidth', 3.2); % XZ
%     plot3(xmax * ones(sum(idx1),1), y(idx1), z(idx1), 'color',[0 0.4470 0.7410],  'LineWidth', 3.2); % YZ
% end
% 
% if any(idx2)
%     plot3(x2_plot, y2_plot, zmin * ones(size(z2_plot)), ...
%         'color',[0.6350 0.0780 0.1840], 'LineWidth', 3.2); % XY projection
% 
%     plot3(x2_plot, ymin * ones(size(y2_plot)), z2_plot, ...
%         'color',[0.6350 0.0780 0.1840], 'LineWidth', 3.2); % XZ projection
% 
%     plot3(xmax * ones(size(x2_plot)), y2_plot, z2_plot, ...
%         'color',[0.6350 0.0780 0.1840], 'LineWidth', 3.2); % YZ projection
% end

% % -------- mark P1 / P2 in 3D --------
% hP1 = plot3(P1(1), P1(2), P1(3), 'ko', 'MarkerSize', 9, ...
%     'LineWidth', 2);
% hP2 = plot3(P2(1), P2(2), P2(3), 'ks', 'MarkerSize', 9, ...
%     'LineWidth', 2);
% 
% text(P1(1), P1(2), P1(3), '  P1', 'FontSize', 11, 'FontWeight', 'bold');
% text(P2(1), P2(2), P2(3), '  P2', 'FontSize', 11, 'FontWeight', 'bold');

% % -------- optional: mark projected P1 / P2 --------
% plot3(P1(1), P1(2), zmin, 'ko', 'MarkerSize', 6, 'LineWidth', 3.0); % XY
% plot3(P2(1), P2(2), zmin, 'ks', 'MarkerSize', 6, 'LineWidth', 3.0);
% 
% plot3(P1(1), ymin, P1(3), 'ko', 'MarkerSize', 6, 'LineWidth', 3.0); % XZ
% plot3(P2(1), ymin, P2(3), 'ks', 'MarkerSize', 6, 'LineWidth', 3.0);
% 
% plot3(xmax, P1(2), P1(3), 'ko', 'MarkerSize', 6, 'LineWidth', 3.0); % YZ
% plot3(xmax, P2(2), P2(3), 'ks', 'MarkerSize', 6, 'LineWidth', 3.0);

% -------- labels --------
xlabel('X (mm)');
ylabel('Y (mm)');
zlabel('Z (mm)');
title('3D Trajectory');

axis equal;

xlim([xmin xmax]);
ylim([ymin ymax]);
zlim([zmin zmax]);

xticks(-100:50:100);
yticks(-100:50:100);
zticks(0:50:300);

axis manual;
camproj('perspective');
view([-63 14]);
drawnow;

% % -------- legend --------
% if hasStage && any(idx2)
%     legend([hRef3D, hMeas1, hMeas2, hRefXY, hRefXZ, hRefYZ, hP1, hP2], ...
%         {'Reference trajectory', ...
%          'Measured Stage 1', ...
%          'Measured Stage 2', ...
%          'Reference proj. on XY', ...
%          'Reference proj. on XZ', ...
%          'Reference proj. on YZ', ...
%          'P1', 'P2'}, ...
%          'Location', 'best');
% elseif hasStage
%     legend([hRef3D, hMeas1, hRefXY, hRefXZ, hRefYZ, hP1, hP2], ...
%         {'Reference trajectory', ...
%          'Measured Stage 1', ...
%          'Reference proj. on XY', ...
%          'Reference proj. on XZ', ...
%          'Reference proj. on YZ', ...
%          'P1', 'P2'}, ...
%          'Location', 'best');
% else
%     hMeas = plot3(x, y, z, 'b.-', 'MarkerSize', 8, 'LineWidth', 1.2);
%     legend([hRef3D, hMeas, hRefXY, hRefXZ, hRefYZ, hP1, hP2], ...
%         {'Reference trajectory', ...
%          'Measured trajectory', ...
%          'Reference proj. on XY', ...
%          'Reference proj. on XZ', ...
%          'Reference proj. on YZ', ...
%          'P1', 'P2'}, ...
%          'Location', 'best');
% end

% -------- 不显示坐标系 --------
% axTraj = gca;
% 
% axis(axTraj, 'off');
% set(axTraj, 'Visible', 'off');
% set(axTraj, 'Color', 'none');
% set(gcf, 'Color', 'none');
% 
% legend off;
% title('');
% 
% % -------- 保存为透明背景 PNG --------
% export_trajectory_overlay_png(axTraj, 'trajectory_overlay.png', 600);
% 
%% ========= 4) Error curve: original + downsampled + smoothed =========

% 优先使用 meas_points.csv 里的 err_mm
if any(strcmp(T.Properties.VariableNames, 'err_mm'))
    err_direct = T.err_mm;
elseif all(ismember({'x','y','z','x_ref','y_ref','z_ref'}, T.Properties.VariableNames))
    err_direct = sqrt((T.x - T.x_ref).^2 + ...
                      (T.y - T.y_ref).^2 + ...
                      (T.z - T.z_ref).^2);
else
    error('Cannot compute error: missing err_mm or x/y/z/x_ref/y_ref/z_ref columns.');
end

% time axis
if any(strcmp(T.Properties.VariableNames,'t_s'))
    t_direct = T.t_s;
    xLabelStr2 = 'Time (s)';
else
    t_direct = (1:height(T))';
    xLabelStr2 = 'Sample index';
end

% remove invalid values
valid = isfinite(t_direct) & isfinite(err_direct);
t_direct = t_direct(valid);
err_direct = err_direct(valid);

%% ===== 4.1 Original full error curve =====
figure('Name','Original Tracking Error', ...
       'Position',[200, 200, 500, 320]);

plot(t_direct, err_direct, '-', 'LineWidth', 1.0);
box on;

xlabel(xLabelStr2);
ylabel('Error (mm)');
title(sprintf('Original tracking error | N=%d | mean=%.3f mm | max=%.3f mm', ...
    numel(err_direct), ...
    mean(err_direct,'omitnan'), ...
    max(err_direct,[],'omitnan')));

yline(3.0, '--', '3 mm threshold', 'LineWidth', 1.2);

% 如果你有固定范围，可以打开
ylim([0 20]);

% exportgraphics(gcf, 'tracking_error_original.eps', 'ContentType','vector');


%% ===== 4.2 Downsampled raw error curve =====
step_ds = 50;   % 每隔50个点取1个，可改成 20 / 100

idx_ds = 1:step_ds:numel(err_direct);

% 保证最后一个点也包含进去
if idx_ds(end) ~= numel(err_direct)
    idx_ds = [idx_ds, numel(err_direct)];
end

t_direct_ds   = t_direct(idx_ds);
err_direct_ds = err_direct(idx_ds);

figure('Name','Downsampled Raw Tracking Error', ...
       'Position',[200, 200, 500, 320]);

plot(t_direct_ds, err_direct_ds,  ...
    'LineWidth', 1.2);

box on;

xlabel(xLabelStr2);
ylabel('Error (mm)');
title(sprintf('Downsampled raw error | every %d points | N=%d | mean=%.3f mm | max=%.3f mm', ...
    step_ds, ...
    numel(err_direct_ds), ...
    mean(err_direct_ds,'omitnan'), ...
    max(err_direct_ds,[],'omitnan')));

yline(3.0, '--', '3 mm threshold', 'LineWidth', 1.2);

ylim([0 20]);

% exportgraphics(gcf, 'tracking_error_downsampled_raw.eps', 'ContentType','vector');


% %% ===== 4.3 Downsampled + PCHIP smoothed error curve =====
% 
% % 避免 interp1 遇到重复时间
% [t_direct_ds_unique, ia] = unique(t_direct_ds, 'stable');
% err_direct_ds_unique = err_direct_ds(ia);
% 
% if numel(t_direct_ds_unique) >= 2
%     t_smooth = linspace(t_direct_ds_unique(1), t_direct_ds_unique(end), 500);
%     err_smooth_ds = interp1(t_direct_ds_unique, err_direct_ds_unique, t_smooth, 'pchip');
% else
%     t_smooth = t_direct_ds_unique;
%     err_smooth_ds = err_direct_ds_unique;
% end
% 
% figure('Name','Downsampled Smoothed Tracking Error', ...
%        'Position',[200, 200, 500, 320]);
% 
% plot(t_smooth, err_smooth_ds, '-', 'LineWidth', 1.8);
% hold on;
% 
% plot(t_direct_ds, err_direct_ds, 'o', ...
%     'MarkerSize', 3.5, ...
%     'LineWidth', 1.0);
% 
% box on;
% 
% xlabel(xLabelStr2);
% ylabel('Error (mm)');
% title(sprintf('Downsampled smoothed error | every %d points', step_ds));
% 
% yline(3.0, '--', '3 mm threshold', 'LineWidth', 1.2);
% 
% legend({'PCHIP smoothed curve', 'Downsampled points', '3 mm threshold'}, ...
%     'Location','best');
% 
% ylim([0 20]);

% exportgraphics(gcf, 'tracking_error_downsampled_smoothed.eps', 'ContentType','vector');

%% ========= 5) Boxplot of overall trajectory error after filtering Stage 2 kick =========

assert(any(strcmp(T.Properties.VariableNames, 'stage')), ...
    'Missing column "stage" in meas_points.csv. Cannot filter Stage 2 kick.');

stage_all = T.stage;

% 注意：前面 err_direct 和 t_direct 已经用 valid 过滤过
% 所以 stage 和 row index 也要同步过滤
stage_valid = stage_all(valid);
row_valid   = rowID(valid);

% ===== Stage 1: keep all =====
idx_s1_keep = (stage_valid == 1);

% ===== Stage 2: remove kick part =====
% Keep only Stage 2 samples after firstGood and with error <= errTh
idx_s2_keep = (stage_valid == 2) & ...
              (row_valid >= firstGood) & ...
              (err_direct <= errTh);

% ===== Overall filtered error =====
err_overall_filtered = err_direct(idx_s1_keep | idx_s2_keep);

% For reporting
err_stage1_keep = err_direct(idx_s1_keep);
err_stage2_keep = err_direct(idx_s2_keep);

n_stage2_total = nnz(stage_valid == 2);
n_stage2_keep  = nnz(idx_s2_keep);
n_stage2_drop  = n_stage2_total - n_stage2_keep;

figure('Name','Boxplot of Overall Tracking Error After Filtering Stage 2 Kick', ...
       'Position',[200, 200, 420, 320]);

boxplot(err_overall_filtered, ...
    ones(numel(err_overall_filtered),1), ...
    'Labels', {'Overall trajectory'});

box on;

ylabel('Error (mm)');
title(sprintf('Overall tracking error after removing Stage 2 kick | N=%d', ...
    numel(err_overall_filtered)));

% 统一样式
cBox = [31 102 130] / 255;
cRed = [246 153 141] / 255;

set(findobj(gca, 'Tag', 'Box'), 'Color', cBox, 'LineWidth', 1.2);
set(findobj(gca, 'Tag', 'Median'), 'Color', cRed, 'LineWidth', 1.5);
set(findobj(gca, 'Tag', 'Outliers'), ...
    'MarkerEdgeColor', cRed, ...
    'Marker', '+');

set(findobj(gca, 'Tag', 'Whisker'), 'Color', cBox, 'LineWidth', 1.0);
set(findobj(gca, 'Tag', 'Upper Whisker'), 'Color', cBox, 'LineWidth', 1.0);
set(findobj(gca, 'Tag', 'Lower Whisker'), 'Color', cBox, 'LineWidth', 1.0);
set(findobj(gca, 'Tag', 'Upper Adjacent Value'), 'Color', cBox, 'LineWidth', 1.0);
set(findobj(gca, 'Tag', 'Lower Adjacent Value'), 'Color', cBox, 'LineWidth', 1.0);

% threshold reference lines
% yline(3.0, '--', '3 mm', 'LineWidth', 1.0);
% yline(5.0, '--', '5 mm', 'LineWidth', 1.0);

ylim([0 10]);

% exportgraphics(gcf, 'boxplot_overall_error_filtered.eps', 'ContentType','vector');

% ===== print statistics =====
fprintf('\n===== Overall trajectory error after filtering Stage 2 kick =====\n');

fprintf('Stage 1 kept: N=%d\n', numel(err_stage1_keep));
fprintf('Stage 2 total: N=%d | kept after filtering: N=%d | removed kick/outlier: N=%d\n', ...
    n_stage2_total, n_stage2_keep, n_stage2_drop);

fprintf('Overall filtered trajectory: mean=%.3f, median=%.3f, std=%.3f, max=%.3f, N=%d\n', ...
    mean(err_overall_filtered,'omitnan'), ...
    median(err_overall_filtered,'omitnan'), ...
    std(err_overall_filtered,'omitnan'), ...
    max(err_overall_filtered,[],'omitnan'), ...
    numel(err_overall_filtered));

fprintf('Stage 1 included: mean=%.3f, median=%.3f, max=%.3f, N=%d\n', ...
    mean(err_stage1_keep,'omitnan'), ...
    median(err_stage1_keep,'omitnan'), ...
    max(err_stage1_keep,[],'omitnan'), ...
    numel(err_stage1_keep));

fprintf('Stage 2 included after filtering: mean=%.3f, median=%.3f, max=%.3f, N=%d\n', ...
    mean(err_stage2_keep,'omitnan'), ...
    median(err_stage2_keep,'omitnan'), ...
    max(err_stage2_keep,[],'omitnan'), ...
    numel(err_stage2_keep));

%% ========= 5.1) Violin plot of overall tip deviation after filtering Stage 2 kick =========

tipErr_violin = err_overall_filtered(:);
tipErr_violin = tipErr_violin(isfinite(tipErr_violin));

figure('Name','Violin Plot of Overall Tip Deviation After Filtering Stage 2 Kick', ...
       'Position',[260, 220, 380, 340]);

hold on; box on;

% ===== violin density =====
[yDensity, yGrid] = ksdensity(tipErr_violin, ...
    'NumPoints', 200, ...
    'Support', 'positive');

% ===== make violin narrower =====
violinWidth = 0.1;   % 原来 0.35，这里改窄
if max(yDensity) > 0
    xDensity = yDensity / max(yDensity) * violinWidth;
else
    xDensity = zeros(size(yDensity));
end

xCenter = 1;

% ===== violin patch =====
patch([xCenter - xDensity, fliplr(xCenter + xDensity)], ...
      [yGrid, fliplr(yGrid)], ...
      cBox, ...
      'FaceAlpha', 0.30, ...
      'EdgeColor', cBox, ...
      'LineWidth', 1.0);

% ===== overlay narrower boxplot inside violin =====
boxplot(tipErr_violin, ...
    ones(numel(tipErr_violin),1), ...
    'Positions', xCenter, ...
    'Widths', 0.08, ...      % 原来 0.16，这里改窄
    'Labels', {'Tip deviation'}, ...
    'Symbol', '');           % 不显示异常值点

% ===== style boxplot =====
set(findobj(gca, 'Tag', 'Box'), 'Color', [0.1 0.1 0.1], 'LineWidth', 1.0);
set(findobj(gca, 'Tag', 'Median'), 'Color', cRed, 'LineWidth', 1.5);

set(findobj(gca, 'Tag', 'Whisker'), 'Color', [0.1 0.1 0.1], 'LineWidth', 0.9);
set(findobj(gca, 'Tag', 'Upper Whisker'), 'Color', [0.1 0.1 0.1], 'LineWidth', 0.9);
set(findobj(gca, 'Tag', 'Lower Whisker'), 'Color', [0.1 0.1 0.1], 'LineWidth', 0.9);

% ===== remove the top/bottom horizontal cap lines =====
set(findobj(gca, 'Tag', 'Upper Adjacent Value'), 'Visible', 'off');
set(findobj(gca, 'Tag', 'Lower Adjacent Value'), 'Visible', 'off');

% % ===== reference lines =====
% yline(3.0, '--', '3 mm', 'LineWidth', 0.9);
% yline(5.0, '--', '5 mm', 'LineWidth', 0.9);

ylabel('Tip deviation error (mm)');
title(sprintf('Overall tip deviation after removing Stage 2 kick | N=%d', ...
    numel(tipErr_violin)));


ylim([0 10]);

set(gca, 'XTick', 1, 'XTickLabel', {'Tip deviation'});
grid on;

% exportgraphics(gcf, 'violin_tip_deviation_filtered.eps', 'ContentType','vector');
% exportgraphics(gcf, 'violin_tip_deviation_filtered.png', 'Resolution', 600);

%% ========= 6) Repeated experiments: separate Stage 1 and Stage 2 boxplots =========

% measFiles_repeat = { ...
%     'meas_points_stable_1.csv', ...
%     'meas_points_stable_2.csv', ...
%     'meas_points_stable_3.csv', ...
%     'meas_points_stable_4.csv', ...
%     'meas_points_stable_5.csv' ...
% };
% 
% expLabels = {'Exp1','Exp2','Exp3','Exp4','Exp5'};
% 
% allErr_s1 = [];
% group_s1  = [];
% 
% allErr_s2 = [];
% group_s2  = [];
% 
% mean_s1   = nan(numel(measFiles_repeat),1);
% median_s1 = nan(numel(measFiles_repeat),1);
% std_s1    = nan(numel(measFiles_repeat),1);
% max_s1    = nan(numel(measFiles_repeat),1);
% 
% mean_s2   = nan(numel(measFiles_repeat),1);
% median_s2 = nan(numel(measFiles_repeat),1);
% std_s2    = nan(numel(measFiles_repeat),1);
% max_s2    = nan(numel(measFiles_repeat),1);
% 
% for i = 1:numel(measFiles_repeat)
% 
%     if ~isfile(measFiles_repeat{i})
%         warning('File not found: %s. Skip this experiment.', measFiles_repeat{i});
%         continue;
%     end
% 
%     Ti = readtable(measFiles_repeat{i});
% 
%     assert(any(strcmp(Ti.Properties.VariableNames, 'stage')), ...
%         'Missing column "stage" in %s', measFiles_repeat{i});
% 
%     if any(strcmp(Ti.Properties.VariableNames, 'err_mm'))
%         err_i = Ti.err_mm;
%     else
%         needCols_i = {'x','y','z','x_ref','y_ref','z_ref'};
%         for j = 1:numel(needCols_i)
%             assert(any(strcmp(Ti.Properties.VariableNames, needCols_i{j})), ...
%                 'Missing column "%s" in %s', needCols_i{j}, measFiles_repeat{i});
%         end
% 
%         err_i = sqrt((Ti.x - Ti.x_ref).^2 + ...
%                      (Ti.y - Ti.y_ref).^2 + ...
%                      (Ti.z - Ti.z_ref).^2);
%     end
% 
%     stage_i = Ti.stage;
% 
%     valid_i = isfinite(err_i) & isfinite(stage_i);
%     err_i = err_i(valid_i);
%     stage_i = stage_i(valid_i);
% 
%     err1_i = err_i(stage_i == 1);
%     err2_i = err_i(stage_i == 2);
% 
%     if ~isempty(err1_i)
%         allErr_s1 = [allErr_s1; err1_i];
%         group_s1  = [group_s1; i * ones(numel(err1_i),1)];
% 
%         mean_s1(i)   = mean(err1_i,'omitnan');
%         median_s1(i) = median(err1_i,'omitnan');
%         std_s1(i)    = std(err1_i,'omitnan');
%         max_s1(i)    = max(err1_i,[],'omitnan');
%     end
% 
%     if ~isempty(err2_i)
%         allErr_s2 = [allErr_s2; err2_i];
%         group_s2  = [group_s2; i * ones(numel(err2_i),1)];
% 
%         mean_s2(i)   = mean(err2_i,'omitnan');
%         median_s2(i) = median(err2_i,'omitnan');
%         std_s2(i)    = std(err2_i,'omitnan');
%         max_s2(i)    = max(err2_i,[],'omitnan');
%     end
% end
% 
% figure('Name','Repeated Experiments Stage-wise Error Boxplots', ...
%        'Position',[200, 200, 850, 330]);
% 
% subplot(1,2,1);
% boxplot(allErr_s1, group_s1, 'Labels', expLabels);
% box on;
% ylabel('Error (mm)');
% title('Stage 1 repeated experiments');
% ylim([0 20]);
% 
% subplot(1,2,2);
% boxplot(allErr_s2, group_s2, 'Labels', expLabels);
% box on;
% ylabel('Error (mm)');
% title('Stage 2 repeated experiments');
% ylim([0 20]);
% 
% exportgraphics(gcf, 'boxplot_repeated_experiments_stagewise.eps', 'ContentType','vector');
% 
% Stats_repeat = table( ...
%     expLabels(:), ...
%     mean_s1, median_s1, std_s1, max_s1, ...
%     mean_s2, median_s2, std_s2, max_s2, ...
%     'VariableNames', { ...
%         'Experiment', ...
%         'Stage1_Mean', 'Stage1_Median', 'Stage1_Std', 'Stage1_Max', ...
%         'Stage2_Mean', 'Stage2_Median', 'Stage2_Std', 'Stage2_Max'} );
% 
% disp(Stats_repeat);
% 
% writetable(Stats_repeat, 'repeated_experiment_stagewise_error_stats.csv');
%% ===== plot repeated experiment boxplots =====
% figure('Name','Repeated Experiments: Stage-wise Error Boxplots', ...
%        'Position',[200, 200, 900, 350]);
% 
% tiledlayout(1,2, 'TileSpacing','compact', 'Padding','compact');
% 
% % ---------- Stage 1 ----------
% nexttile;
% if ~isempty(allErr_s1)
%     boxplot(allErr_s1, group_s1, 'Labels', expLabels);
%     box on;
%     ylabel('Error (mm)');
%     title('Stage 1 error distribution');
%     styleBoxplot();
% else
%     title('Stage 1: no data');
% end
% 
% % 如果想统一 y 范围
% ylim([0 20]);
% 
% % ---------- Stage 2 ----------
% nexttile;
% if ~isempty(allErr_s2)
%     boxplot(allErr_s2, group_s2, 'Labels', expLabels);
%     box on; 
%     ylabel('Error (mm)');
%     title('Stage 2 error distribution');
%     styleBoxplot();
% else
%     title('Stage 2: no data');
% end
% 
% % 如果想统一 y 范围
% ylim([0 20]);
% 
% exportgraphics(gcf, 'boxplot_repeated_experiments_stagewise.eps', 'ContentType','vector');
% 
% 
% function styleBoxplot()
%     cBox = [31 102 130] / 255;
%     cRed = [246 153 141] / 255;
% 
%     set(findobj(gca, 'Tag', 'Box'), 'Color', cBox, 'LineWidth', 1.2);
%     set(findobj(gca, 'Tag', 'Median'), 'Color', cRed, 'LineWidth', 1.5);
% 
%     set(findobj(gca, 'Tag', 'Outliers'), ...
%         'MarkerEdgeColor', cRed, ...
%         'Marker', '+');
% 
%     set(findobj(gca, 'Tag', 'Whisker'), ...
%         'Color', cBox, ...
%         'LineWidth', 1.0);
% 
%     set(findobj(gca, 'Tag', 'Upper Whisker'), ...
%         'Color', cBox, ...
%         'LineWidth', 1.0);
% 
%     set(findobj(gca, 'Tag', 'Lower Whisker'), ...
%         'Color', cBox, ...
%         'LineWidth', 1.0);
% 
%     set(findobj(gca, 'Tag', 'Upper Adjacent Value'), ...
%         'Color', cBox, ...
%         'LineWidth', 1.0);
% 
%     set(findobj(gca, 'Tag', 'Lower Adjacent Value'), ...
%         'Color', cBox, ...
%         'LineWidth', 1.0);
% end

function export_trajectory_overlay_png(axSrc, outPng, dpi)
    % 透明PNG(带alpha)：除了轨迹/marker，其余全部透明
    % 原理：
    % 1) 用品红背景临时导出"只有轨迹"的图
    % 2) 根据与品红背景的颜色距离生成 alpha mask
    % 3) 去掉边缘品红污染
    % 4) 写成真正带 alpha 的 PNG
    
    if nargin < 3, dpi = 600; end
    
    % ===== 读取原轴像素尺寸 =====
    posAx = getpixelposition(axSrc, true);
    w = max(50, round(posAx(3)));
    h = max(50, round(posAx(4)));
    
    % ===== 品红背景 =====
    bg = [1 0 1];
    tmpPng = [tempname '.png'];
    
    % ===== 新建临时 figure / axes =====
    figO = figure('Color', bg, 'Renderer', 'opengl');
    set(figO, 'Units', 'pixels', 'Position', [100 100 w h]);
    set(figO, 'InvertHardcopy', 'off');
    
    axO = axes(figO, 'Units', 'normalized', 'Position', [0 0 1 1]);
    hold(axO, 'on');
    set(axO, 'Color', bg);
    
    % ===== 复制原轴的视角和范围 =====
    apply_axis_view_and_limits(axO, axSrc);
    
    % 关键：这里只复制轨迹对象，不复制坐标轴/标题/标签/legend
    % 对你的3D trajectory图来说，plot3 和 marker 都是 Type='line'
    hLineSrc = flipud(findall(axSrc, 'Type', 'line'));
    
    if isempty(hLineSrc)
        warning('No line objects found in axSrc.');
    end
    
    copyobj(hLineSrc, axO);
    
    % 关闭坐标轴显示
    axis(axO, 'equal');
    axis(axO, 'off');
    box(axO, 'off');
    grid(axO, 'off');
    
    drawnow;
    
    % ===== 临时导出 =====
    exportgraphics(figO, tmpPng, 'Resolution', dpi);
    close(figO);
    
    % ===== 读回临时PNG =====
    rgb = imread(tmpPng);          % uint8 HxWx3
    rgbd = double(rgb) / 255;
    bg3  = reshape(bg, 1, 1, 3);
    
    % ===== 生成 alpha mask =====
    d = sqrt(sum((rgbd - bg3).^2, 3));   % 与背景色的距离
    
    t0 = 0.02;   % 全透明阈值
    t1 = 0.10;   % 全不透明阈值
    aMask = (d - t0) / (t1 - t0);
    aMask = max(0, min(1, aMask));
    
    % ===== 去掉边缘品红污染 =====
    fg = zeros(size(rgbd));
    den = max(aMask, 1e-6);
    for c = 1:3
        fg(:,:,c) = (rgbd(:,:,c) - (1-aMask).*bg(c)) ./ den;
    end
    fg = max(0, min(1, fg));
    
    outRGB   = uint8(round(255 * fg));
    outAlpha = uint8(round(255 * aMask));   % 轨迹完全不透明，背景透明
    
    imwrite(outRGB, outPng, 'Alpha', outAlpha);
    
    if exist(tmpPng, 'file'), delete(tmpPng); end
    fprintf('Exported transparent trajectory PNG: %s\n', outPng);
end

function apply_axis_view_and_limits(axDst, axSrc)
    % Copy axis limits
    xlim(axDst, xlim(axSrc));
    ylim(axDst, ylim(axSrc));
    zlim(axDst, zlim(axSrc));

    % Copy view angle
    view(axDst, axSrc.View);

    % Copy projection mode
    camproj(axDst, axSrc.Projection);

    % Copy aspect settings
    daspect(axDst, daspect(axSrc));
    pbaspect(axDst, pbaspect(axSrc));

    % Copy camera settings for consistent 3D appearance
    axDst.CameraPosition = axSrc.CameraPosition;
    axDst.CameraTarget = axSrc.CameraTarget;
    axDst.CameraUpVector = axSrc.CameraUpVector;
    axDst.CameraViewAngle = axSrc.CameraViewAngle;

    % Copy axis direction
    axDst.XDir = axSrc.XDir;
    axDst.YDir = axSrc.YDir;
    axDst.ZDir = axSrc.ZDir;

    axis(axDst, 'manual');
end


