clc; clear; close all;

measFile = 'meas_points_stable_K.csv';
errFile  = 'tracking_error_stable_K.csv';

%% ========= 1) Read measured/reference data =========
T = readtable(measFile);

ERR_YLIM = [1 2];   % 统一误差图纵轴范围

% ---- column names expected in your CSV ----
% meas: x,y,z   ref: x_ref,y_ref,z_ref
needCols = {'x','y','z','x_ref','y_ref','z_ref'};
for i = 1:numel(needCols)
    assert(any(strcmp(T.Properties.VariableNames, needCols{i})), ...
        'Missing column "%s" in %s', needCols{i}, measFile);
end

x  = T.x;   y  = T.y;   z  = T.z;
xr = T.x_ref; yr = T.y_ref; zr = T.z_ref;

%% ========= 2) Original Fig 1: 3D Trajectory (keep unchanged) =========
% cDes  = [0 0 0];   % desired = black
% cMeas = [1 0 0];   % actual  = pure red
% 
% figure;
% ax = axes; 
% hold(ax,'on'); 
% box(ax,'on');
% 
% % desired trajectory: black dashed line
% hRef = plot3(ax, xr, yr, zr, '--', ...
%     'LineWidth', 1.8, 'Color', cDes);
% 
% % measured trajectory: pure red
% hMeas = plot3(ax, x, y, z, '.', ...
%     'MarkerSize', 6, 'Color', cMeas);
% 
% % desired start / end
% hRefStart = plot3(ax, xr(1), yr(1), zr(1), 'o', ...
%     'MarkerSize', 8, 'LineWidth', 1.5, ...
%     'Color', cDes, 'MarkerEdgeColor', cDes, 'MarkerFaceColor', cDes);
% 
% hRefEnd = plot3(ax, xr(end), yr(end), zr(end), 's', ...
%     'MarkerSize', 8, 'LineWidth', 1.5, ...
%     'Color', cDes, 'MarkerEdgeColor', cDes, 'MarkerFaceColor', cDes);
% 
% % measured start / end
% hMeasStart = plot3(ax, x(1), y(1), z(1), 'o', ...
%     'MarkerSize', 8, 'LineWidth', 1.5, ...
%     'Color', cMeas, 'MarkerEdgeColor', cMeas, 'MarkerFaceColor', cMeas);
% 
% hMeasEnd = plot3(ax, x(end), y(end), z(end), 's', ...
%     'MarkerSize', 8, 'LineWidth', 1.5, ...
%     'Color', cMeas, 'MarkerEdgeColor', cMeas, 'MarkerFaceColor', cMeas);
% 
% axis equal
% box on
% xlim([-100 100]);
% ylim([-100 100]);
% zlim([0 300]);
% camproj('perspective')
% view([-57 25]);
% drawnow;
% set(gcf,'color','w');

%% ========= 2) Fig 1: 3D trajectory with error colorbar =========
cDes = [0 0 0];   % desired = black

% 先计算每个点的直接误差（单位 mm）
err_direct = sqrt((x - xr).^2 + (y - yr).^2 + (z - zr).^2);

figure;
ax = axes;
hold(ax,'on');
box(ax,'on');

% desired trajectory: black dashed line
hRef = plot3(ax, xr, yr, zr, '--', ...
    'LineWidth', 1.8, 'Color', cDes);

% measured trajectory: use error as color
hMeas = scatter3(ax, x, y, z, ...
    12, ...                 % 点大小，可改成 8 / 10 / 15 等
    err_direct, ...         % 颜色由误差决定
    'filled');              % 实心点

% desired start / end
hRefStart = plot3(ax, xr(1), yr(1), zr(1), 'o', ...
    'MarkerSize', 8, 'LineWidth', 1.5, ...
    'Color', cDes, 'MarkerEdgeColor', cDes, 'MarkerFaceColor', cDes);

hRefEnd = plot3(ax, xr(end), yr(end), zr(end), 's', ...
    'MarkerSize', 8, 'LineWidth', 1.5, ...
    'Color', cDes, 'MarkerEdgeColor', cDes, 'MarkerFaceColor', cDes);

% measured start / end
% 这里让 start/end 也按照其误差着色
hMeasStart = scatter3(ax, x(1), y(1), z(1), ...
    60, err_direct(1), 'filled', 'MarkerEdgeColor', 'k');

hMeasEnd = scatter3(ax, x(end), y(end), z(end), ...
    60, err_direct(end), 's', 'filled', 'MarkerEdgeColor', 'k');

axis equal
box on
xlim([-100 100]);
ylim([-100 100]);
zlim([0 300]);
camproj('perspective')
view([-57 25]);
drawnow;
set(gcf,'color','w');

% colormap 和 colorbar
colormap(ax, jet);   % 也可改成 parula / turbo / hot
cb = colorbar(ax);
cb.Label.String = 'Tracking error (mm)';

% 设置颜色范围（可按需要改）
clim([min(err_direct) max(err_direct)]);
% 例如如果你想固定显示 0~2 mm：
% caxis([0 2]);

title('3D trajectory colored by point-to-point error');
xlabel('X (mm)');
ylabel('Y (mm)');
zlabel('Z (mm)');

% 导出"只有轨迹"的透明PNG
export_trajectory_overlay_png(ax, 'trajectory_overlay.png', 600);
%% ========= 4) NEW Fig 3: Direct point-to-point error (same row, same time) =========
err_direct = sqrt((x - xr).^2 + (y - yr).^2 + (z - zr).^2);

if any(strcmp(T.Properties.VariableNames,'t_s'))
    t_direct = T.t_s;
    xLabelStr2 = 'Time (s)';
else
    t_direct = (1:height(T))';
    xLabelStr2 = 'Sample index';
end

cLine = [107 165 187] / 255;

figure('Name','Direct Point-to-Point Error (Same Row)','Position',[200, 200, 600, 300]);
plot(t_direct, err_direct, '-', 'LineWidth', 1.2, 'Color', cLine); hold on; 
yline(1.0, '--', 'LineWidth', 1.5);

ylim(ERR_YLIM);

xlabel(xLabelStr2);
ylabel('Error (mm)');
title(sprintf(['Direct row-wise error (same time / same row) | ', ...
               'mean=%.3f mm, median=%.3f mm, max=%.3f mm'], ...
               mean(err_direct,'omitnan'), ...
               median(err_direct,'omitnan'), ...
               max(err_direct,[],'omitnan')));
legend({'Direct error','1 mm threshold'}, 'Location','best');
% 
% exportgraphics(gcf, '3.eps', 'ContentType','vector');

%% ========= NEW Fig: Downsampled direct error (take every 10th point) =========
step_ds = 50;   % 每隔100个点取1个

idx_ds = 1:step_ds:numel(err_direct);

% 保证最后一个点也包含进去（可选）
if idx_ds(end) ~= numel(err_direct)
    idx_ds = [idx_ds, numel(err_direct)];
end

t_direct_ds   = t_direct(idx_ds);
err_direct_ds = err_direct(idx_ds);

cErr = [146 191 209] / 255;

% ===== 在降采样点之间做更密的插值，使曲线更平滑 =====
t_smooth = linspace(t_direct_ds(1), t_direct_ds(end), 500);   % 500个插值点
err_smooth_ds = interp1(t_direct_ds, err_direct_ds, t_smooth, 'pchip');

figure('Name','Downsampled Direct Error (Smoothed)', ...
       'Position',[200, 200, 300, 300]);

plot(t_smooth, err_smooth_ds, '-', ...
    'LineWidth', 1.8, ...
    'Color', cErr);
hold on;

% 原始降采样点也保留出来
% plot(t_direct_ds, err_direct_ds, 'o', ...
%     'MarkerSize', 4, ...
%     'LineWidth', 1.0, ...
%     'Color', cErr, ...
%     'MarkerEdgeColor', cErr, ...
%     'MarkerFaceColor', cErr);

yline(1.0, '--', 'LineWidth', 1.5);

ylim(ERR_YLIM);

xlabel(xLabelStr2);
ylabel('Error (mm)');
title(sprintf(['Downsampled direct row-wise error (every %d points, smoothed) | ', ...
               'N=%d | mean=%.3f mm | median=%.3f mm | max=%.3f mm'], ...
               step_ds, numel(err_direct_ds), ...
               mean(err_direct_ds,'omitnan'), ...
               median(err_direct_ds,'omitnan'), ...
               max(err_direct_ds,[],'omitnan')));

legend({'Smoothed curve','Downsampled points','1 mm threshold'}, ...
       'Location','best');

exportgraphics(gcf, '4.eps', 'ContentType','vector');

%% ========= 5) NEW Fig 4: Boxplot of direct row-wise error for 5 repeated experiments =========
% 这里填你的5个重复实验 meas 文件
measFiles_box = { ...
    'meas_points_stable_C.csv', ...

    };

expLabels = {'Exp1'};

allErr_box = [];
group_box  = [];

mean_each   = nan(numel(measFiles_box),1);
median_each = nan(numel(measFiles_box),1);
std_each    = nan(numel(measFiles_box),1);
max_each    = nan(numel(measFiles_box),1);

for i = 1:numel(measFiles_box)
    Ti = readtable(measFiles_box{i});

    % 检查列名
    needCols_i = {'x','y','z','x_ref','y_ref','z_ref'};
    for j = 1:numel(needCols_i)
        assert(any(strcmp(Ti.Properties.VariableNames, needCols_i{j})), ...
            'Missing column "%s" in %s', needCols_i{j}, measFiles_box{i});
    end

    xi  = Ti.x;    yi  = Ti.y;    zi  = Ti.z;
    xri = Ti.x_ref; yri = Ti.y_ref; zri = Ti.z_ref;

    % 当前实验的逐行误差
    err_i = sqrt((xi - xri).^2 + (yi - yri).^2 + (zi - zri).^2);

    % 去掉 NaN / Inf
    valid_i = isfinite(err_i);
    err_i = err_i(valid_i);

    % 累积到总向量
    allErr_box = [allErr_box; err_i];
    group_box  = [group_box; i * ones(numel(err_i),1)];

    % 每组统计量
    mean_each(i)   = mean(err_i,'omitnan');
    median_each(i) = median(err_i,'omitnan');
    std_each(i)    = std(err_i,'omitnan');
    max_each(i)    = max(err_i,[],'omitnan');
end

figure('Name','Boxplot of Direct Row-wise Error (5 Experiments)','Position',[200, 200, 600, 300]);
boxplot(allErr_box, group_box, 'Labels', expLabels);
box on;
ylabel('Error (mm)');
ylim(ERR_YLIM);
title('Boxplot of direct row-wise error for 5 repeated experiments');
% ===== color settings =====
cBox = [31 102 130] / 255;
cRed = [246 153 141] / 255;

% box outline
set(findobj(gca, 'Tag', 'Box'), 'Color', cBox, 'LineWidth', 1.2);

% median line
set(findobj(gca, 'Tag', 'Median'), 'Color', cRed, 'LineWidth', 1.5);

% outliers
set(findobj(gca, 'Tag', 'Outliers'), ...
    'MarkerEdgeColor', cRed, ...
    'Marker', '+');

% 如果你想让 whisker / cap 也跟 box 一样颜色，可以再加这两行
set(findobj(gca, 'Tag', 'Whisker'), 'Color', cBox, 'LineWidth', 1.0);
set(findobj(gca, 'Tag', 'Upper Whisker'), 'Color', cBox, 'LineWidth', 1.0);
set(findobj(gca, 'Tag', 'Lower Whisker'), 'Color', cBox, 'LineWidth', 1.0);
set(findobj(gca, 'Tag', 'Upper Adjacent Value'), 'Color', cBox, 'LineWidth', 1.0);
set(findobj(gca, 'Tag', 'Lower Adjacent Value'), 'Color', cBox, 'LineWidth', 1.0);

exportgraphics(gcf, '5.eps', 'ContentType','vector');

%% ========= 6) NEW Fig 5: Last error of each waypoint segment (line + green/red markers) =========
% 用 reference 发生变化来划分 waypoint 段
refTol = 1e-12;
refPts = [xr, yr, zr];
refChange = any(abs(diff(refPts,1,1)) > refTol, 2);

segStart = [1; find(refChange) + 1];
segEnd   = [find(refChange); height(T)];
nSeg = numel(segStart);

segEndErr   = nan(nSeg,1);
segMinErr   = nan(nSeg,1);
segMaxErr   = nan(nSeg,1);
segMeanErr  = nan(nSeg,1);
segDur      = nan(nSeg,1);
segReached1 = false(nSeg,1);

for k = 1:nSeg
    idx = segStart(k):segEnd(k);
    eSeg = err_direct(idx);

    segEndErr(k)  = eSeg(end);
    segMinErr(k)  = min(eSeg, [], 'omitnan');
    segMaxErr(k)  = max(eSeg, [], 'omitnan');
    segMeanErr(k) = mean(eSeg, 'omitnan');
    segReached1(k)= any(eSeg <= 1.0);

    if any(strcmp(T.Properties.VariableNames,'t_s'))
        segDur(k) = T.t_s(segEnd(k)) - T.t_s(segStart(k));
    else
        segDur(k) = numel(idx);
    end
end

figure('Name','Last Error of Each Waypoint Segment','Position',[200, 200, 600, 300]);
hold on; box on;


% 主折线
plot(1:nSeg, segEndErr, '-', 'LineWidth', 1.8, "Color", [107 165 187]/255);

% 阈值线
yline(1.0, '--', 'LineWidth', 1.5);

% ylim([0 10]);
ylim(ERR_YLIM);

% 分颜色画 marker
idxGood = segEndErr <= 1.0;
idxBad  = segEndErr > 1.0;

cGood = [195 13 35] / 255;
cBad  = [195 13 35] / 255;

plot(find(idxGood), segEndErr(idxGood), 'o', ...
    'MarkerSize', 2, ...
    'LineWidth', 1.5, ...
    'Color', cGood, ...
    'MarkerEdgeColor', cGood, ...
    'MarkerFaceColor', cGood);

plot(find(idxBad), segEndErr(idxBad), 'o', ...
    'MarkerSize', 2, ...
    'LineWidth', 1.5, ...
    'Color', cBad, ...
    'MarkerEdgeColor', cBad, ...
    'MarkerFaceColor', cBad);

xlabel('Waypoint segment index');
ylabel('End error (mm)');
title(sprintf(['Last error of each waypoint segment | segments=%d | ', ...
               'end<=1mm: %d/%d | mean end error=%.3f mm | max end error=%.3f mm'], ...
               nSeg, ...
               sum(segEndErr <= 1.0), nSeg, ...
               mean(segEndErr,'omitnan'), ...
               max(segEndErr,[],'omitnan')));

legend({'End error curve','1 mm threshold','<= 1 mm','> 1 mm'}, ...
       'Location','best');

exportgraphics(gcf, '6.eps', 'ContentType','vector');

%% ========= 7) NEW Fig 6: Real-time control period =========
% if numel(t_direct) >= 2
%     dt = diff(t_direct);
% 
%     figure('Name','Real-time Control Period','Position',[200, 200, 600, 300]);
%     plot(t_direct(2:end), dt, '-', 'LineWidth', 1.2); grid on;
%     xlabel('Time (s)');
%     ylabel('Control period \Deltat (s)');
%     title(sprintf(['Real-time control period | mean=%.4f s | ', ...
%                    'std=%.4f s | min=%.4f s | max=%.4f s'], ...
%                    mean(dt,'omitnan'), ...
%                    std(dt,'omitnan'), ...
%                    min(dt,[],'omitnan'), ...
%                    max(dt,[],'omitnan')));
% else
%     warning('Not enough t_direct samples to compute diff(t_direct).');
% end
% 
% exportgraphics(gcf, '8.eps', 'ContentType','vector');
% 
% %% ========= 8) NEW Fig 7: Instantaneous control frequency =========
% if exist('dt','var') && ~isempty(dt)
%     f_inst = 1 ./ dt;
% 
%     % 去掉非有限值，防止 dt=0 时出现 Inf
%     validF = isfinite(f_inst) & isfinite(t_direct(2:end));
%     t_freq = t_direct(2:end);
%     t_freq = t_freq(validF);
%     f_inst_plot = f_inst(validF);
% 
%     figure('Name','Instantaneous Control Frequency','Position',[200, 200, 600, 300]);
%     plot(t_freq, f_inst_plot, '-', 'LineWidth', 1.2, 'Color', [246 153 141]/255);
%     xlabel('Time (s)');
%     ylabel('Instantaneous frequency (Hz)');
%     title(sprintf(['Instantaneous control frequency | mean=%.3f Hz | ', ...
%                    'std=%.3f Hz | min=%.3f Hz | max=%.3f Hz'], ...
%                    mean(f_inst_plot,'omitnan'), ...
%                    std(f_inst_plot,'omitnan'), ...
%                    min(f_inst_plot,[],'omitnan'), ...
%                    max(f_inst_plot,[],'omitnan')));
% else
%     warning('Instantaneous frequency cannot be computed because dt is unavailable.');
% end
% 
% exportgraphics(gcf, '9.eps', 'ContentType','vector');

%% ========= 9) Optional command window summary =========
fprintf('\n===== Direct row-wise error summary =====\n');
fprintf('Mean error   = %.4f mm\n', mean(err_direct,'omitnan'));
fprintf('Median error = %.4f mm\n', median(err_direct,'omitnan'));
fprintf('Std error    = %.4f mm\n', std(err_direct,'omitnan'));
fprintf('Max error    = %.4f mm\n', max(err_direct,[],'omitnan'));

fprintf('\n===== Waypoint segment summary =====\n');
fprintf('Number of waypoint segments = %d\n', nSeg);
fprintf('Segments with end error <= 1 mm : %d / %d\n', sum(segEndErr <= 1.0), nSeg);
fprintf('Segments with min error <= 1 mm : %d / %d\n', sum(segMinErr <= 1.0), nSeg);
fprintf('Mean of segment end error       = %.4f mm\n', mean(segEndErr,'omitnan'));
fprintf('Max of segment end error        = %.4f mm\n', max(segEndErr,[],'omitnan'));

if exist('dt','var')
    fprintf('\n===== Real-time control period summary =====\n');
    fprintf('Mean dt = %.6f s\n', mean(dt,'omitnan'));
    fprintf('Std  dt = %.6f s\n', std(dt,'omitnan'));
    fprintf('Min  dt = %.6f s\n', min(dt,[],'omitnan'));
    fprintf('Max  dt = %.6f s\n', max(dt,[],'omitnan'));
    fprintf('Mean frequency = %.3f Hz\n', 1/mean(dt,'omitnan'));
end

if exist('f_inst_plot','var')
    fprintf('\n===== Instantaneous frequency summary =====\n');
    fprintf('Mean f = %.6f Hz\n', mean(f_inst_plot,'omitnan'));
    fprintf('Std  f = %.6f Hz\n', std(f_inst_plot,'omitnan'));
    fprintf('Min  f = %.6f Hz\n', min(f_inst_plot,[],'omitnan'));
    fprintf('Max  f = %.6f Hz\n', max(f_inst_plot,[],'omitnan'));
end

if any(strcmp(T.Properties.VariableNames,'err_mm'))
    diffErr = abs(T.err_mm - err_direct);
    fprintf('\n===== Consistency check with T.err_mm =====\n');
    fprintf('max |T.err_mm - err_direct| = %.6e mm\n', max(diffErr,[],'omitnan'));
    fprintf('mean|T.err_mm - err_direct| = %.6e mm\n', mean(diffErr,'omitnan'));
end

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
% 把原轴的3D显示参数复制到新轴

xlim(axDst, xlim(axSrc));
ylim(axDst, ylim(axSrc));
zlim(axDst, zlim(axSrc));

set(axDst, 'DataAspectRatio', get(axSrc, 'DataAspectRatio'));
set(axDst, 'PlotBoxAspectRatio', get(axSrc, 'PlotBoxAspectRatio'));

view(axDst, axSrc.View);

% 相机参数一起复制，保证完全一致
axDst.CameraPosition    = axSrc.CameraPosition;
axDst.CameraTarget      = axSrc.CameraTarget;
axDst.CameraUpVector    = axSrc.CameraUpVector;
axDst.CameraViewAngle   = axSrc.CameraViewAngle;
axDst.Projection        = axSrc.Projection;
end