clc; clear; close all;

%% ========= 1) measured real points =========

% J_new

% % sw
% P = [...
%      0      0      0;
%    1.67 -0.89 20.27;
%    0.56 0.73 50.45;
%    -1.08 1.00 73.62;
%    -2.36 0.60 98.18;
%    -0.09 9.49 133.70;
%    -1.51 36.59 167.47;
%    -2.14 65.46 186.42;
%   -1.46 87.45 197.94];


% co
% P = [...
%      0      0      0;
%    1.02 -0.90 20.92;
%    0.15 0.64 50.62;
%    -0.78 1.00 75.62;
%    -1.23 0.60 98.18;
%    -0.02 6.95 134.48;
%    -0.51 28.54 165.56;
%    -1.14 55.49 185.48;
%   -0.23 85.54 193.94];

% % C_2D_new
% %sw
% P = [...
%      -1.7      -1.69      0;
%    -2.18  -2.01  30.44;
%    -6.91 -6.77  55.65;
%    -14.19 -14.67 79.91;
%    -22.89 -23.55 100.23;
%    -42.87 -39.98 120.53;
%    -56.61 -52.64 131.65;
%    -74.32 -73.12 145.21;
%   -106.79 -98.54 155.00];

% %co
% P = [...
%      3      3      0;
%    -1.09  -2.01  29.98;
%    -6.87 -6.63  55.29;
%    -14.74 -14.69 79.73;
%    -22.54 -23.7 100.73;
%    -42.78 -39.96 121.46;
%    -56.94 -52.67 134.78;
%    -74.08 -69.72 148.04;
%   -106.82 -98.43 161.56];

% S_2D_new
% %sw
% P = [...
%      0      0      0;
%    2.04 2.45 26.42;
%    2.87 8.43 54.40;
%    0.91 18.25 79.19;
%    -2.88 31.37 99.61;
%    0.43 51.37 129.46;
%    1.59 56.27 160.54;
%    2.74 46.75 187.94;
%   0.84 27.86 216.24];

% %co
% P = [...
%      0      0      0;
%    2.19 2.33 26.42;
%    2.48 8.96 54.04;
%    0.63 23.47 85.19;
%    -2.91 30.95 105.24;
%    0.38 51.47 130.46;
%    1.59 61.59 163.54;
%    2.74 49.60 191.94;
%   0.82 34.57 216.09];

% C_3D_new
% %SW
% P = [...
%      0      0      0;
%    0.16 1.27 20.64;
%    -0.72 4.51 44.68;
%    -1.11 9.63 59.93;
%    -5.97 16.12 82.54;
%    -12.32 31.19 108.27;
%    -21.45 45.88 125.48;
%    -65.17 72.84 152.75;
%   -100.23 81.30 165.03];

% %SW1
% P = [...
%      0      0      0;
%    0.16 1.27 20.64;
%    -0.72 4.51 44.68;
%    -1.11 9.63 59.93;
%    -5.97 16.12 82.54;
%    -12.32 31.19 108.27;
%    -30.16 50.78 132.92;
%    -65.17 72.84 152.75;
%   -100.23 81.30 165.03];

% % CO
% P = [...
%      0      0      0;
%    0.16 1.27 20.64;
%    -0.72 4.51 44.68;
%    -3.36 11.55 69.16;
%    -7.64 16.12 82.54;
%    -19.41 32.08 108.93;
%    -29.45 45.88 125.48;
%    -70.17 72.84 152.75;
  % -100.23 81.30 165.03];

% CO1
P = [...
     0      0      0;
   0.16 1.27 20.64;
   -0.72 4.51 44.68;
   -3.36 11.55 69.16;
   -12.07 22.13 92.48;
   -19.41 32.08 108.93;
   -29.45 45.88 125.48;
   -70.17 73.91 152.75;
  -100.23 81.30 165.03];

% S_3D_new
% %SW
% P = [...
%      0      0      0;
%    2.03 1.18 22.49;
%    7.72 5.91 44.68;
%    11.49 13.41 73.87;
%    23.97 27.61 106.98;
%    46.59 36.27 134.23;
%    64.28 39.16 161.01;
%    78.93 26.43 186.36;
%   80.97 12.34 206.99];

% %SW1
% P = [...
%      0      0      0;
%    2.03 1.18 22.49;
%    7.72 5.91 44.68;
%    11.49 13.41 73.87;
%    27.35 24.16 106.15;
%    46.59 36.27 135.69;
%    64.28 39.16 161.01;
%    75.19 26.43 186.36;
%   80.97 12.34 206.99];

% %CO
% P = [...
%      0      0      0;
%    3.16 6.27 20.64;
%    5.72 9.51 44.68;
%    11.49 13.41 73.87;
%    23.97 27.61 106.98;
%    42.75 42.72 134.40;
%    60.82 47.26 159.37;
%    72.83 35.77 187.51;
%   81.11 12.29 207.58];

% %CO1
% P = [...
%      0      0      0;
%    3.16 6.27 20.64;
%    5.72 9.51 44.68;
%    11.49 13.41 73.87;
%    21.82 26.14 105.89;
%    42.75 42.72 134.40;
%    59.27 48.67 160.02;
%    72.83 35.77 187.51;
%   81.11 12.29 207.58];

%% ========= 2) ideal trajectory =========
% 如果你的 trajectory_arc.csv 最后两行是 P1/P2，就去掉
trajAll = readmatrix('trajectory_arc_C3D_NEW.csv');
Q = trajAll(:,1:3);

% 若最后两行是附加点，则取消下面注释
Q = trajAll(1:end-2,:);

%% ========= 3) resample both curves by arc length =========
nSample = 200;

Pm = resample_polyline(P, nSample);   % measured fitting shape
Qi = resample_polyline(Q, nSample);   % ideal trajectory

% ---------- check direction ----------
cost_keep = norm(Pm(1,:)  - Qi(1,:))  + norm(Pm(end,:) - Qi(end,:));
cost_flip = norm(Pm(1,:)  - Qi(end,:)) + norm(Pm(end,:) - Qi(1,:));

if cost_flip < cost_keep
    Qi = flipud(Qi);
end

%% ========= 4) compute path deviation =========
d = sqrt(sum((Pm - Qi).^2, 2));   % pointwise Euclidean distance

E_path_rms = sqrt(mean(d.^2));
E_path_mean = mean(d);
E_tip = norm(Pm(end,:) - Qi(end,:));

fprintf('RMS path deviation = %.3f mm\n', E_path_rms);
fprintf('Mean path deviation = %.3f mm\n', E_path_mean);
fprintf('Tip error = %.3f mm\n', E_tip);

%% ========= 4.5) Shape deviation from measured marker points to ideal trajectory =========
% shape deviation:
% each measured marker point P(i,:) to its closest point on ideal trajectory Q

[shapeErr, closestPts] = point_to_polyline_distances(P, Q);

% 如果你不想把 base 点 [0 0 0] 算进去，就设成 false
includeBasePoint = false;

if includeBasePoint
    shapeErr_plot = shapeErr;
    P_plot = P;
else
    shapeErr_plot = shapeErr(2:end);
    P_plot = P(2:end,:);
end

fprintf('\n===== Shape deviation from measured markers to ideal trajectory =====\n');
fprintf('Mean shape deviation = %.3f mm\n', mean(shapeErr_plot,'omitnan'));
fprintf('Median shape deviation = %.3f mm\n', median(shapeErr_plot,'omitnan'));
fprintf('RMS shape deviation = %.3f mm\n', sqrt(mean(shapeErr_plot.^2,'omitnan')));
fprintf('Max shape deviation = %.3f mm\n', max(shapeErr_plot,[],'omitnan'));
fprintf('N marker points = %d\n', numel(shapeErr_plot));

disp(table((1:numel(shapeErr_plot)).', shapeErr_plot, ...
    'VariableNames', {'MarkerIndex','ShapeDeviation_mm'}));

%% ========= 4.6) Boxplot of shape deviation =========
figure('Name','Boxplot of Shape Deviation', ...
       'Position',[220, 220, 420, 320]);

boxplot(shapeErr_plot, ...
    ones(numel(shapeErr_plot),1), ...
    'Labels', {'Shape deviation'});

box on;
ylabel('Absolute error (mm)');
title(sprintf('Shape deviation of marker points | N=%d', numel(shapeErr_plot)));

% style
cBox = [31 102 130] / 255;
cRed = [246 153 141] / 255;

set(findobj(gca, 'Tag', 'Box'), 'Color', cBox, 'LineWidth', 1.3);
set(findobj(gca, 'Tag', 'Median'), 'Color', cRed, 'LineWidth', 1.8);
set(findobj(gca, 'Tag', 'Outliers'), ...
    'MarkerEdgeColor', cRed, ...
    'Marker', '+');

set(findobj(gca, 'Tag', 'Whisker'), 'Color', cBox, 'LineWidth', 1.1);
set(findobj(gca, 'Tag', 'Upper Whisker'), 'Color', cBox, 'LineWidth', 1.1);
set(findobj(gca, 'Tag', 'Lower Whisker'), 'Color', cBox, 'LineWidth', 1.1);
set(findobj(gca, 'Tag', 'Upper Adjacent Value'), 'Color', cBox, 'LineWidth', 1.1);
set(findobj(gca, 'Tag', 'Lower Adjacent Value'), 'Color', cBox, 'LineWidth', 1.1);

% overlay individual marker errors
% hold on;
% xj = 1 + 0.03 * randn(size(shapeErr_plot));
% scatter(xj, shapeErr_plot, 42, ...
%     'filled', ...
%     'MarkerFaceColor', cRed, ...
%     'MarkerEdgeColor', 'none', ...
%     'MarkerFaceAlpha', 0.75);

% optional threshold lines
% yline(3.0, '--', '3 mm', 'LineWidth', 1.0);
% yline(5.0, '--', '5 mm', 'LineWidth', 1.0);

ylim([0, max(10, ceil(max(shapeErr_plot)+2))]);

% exportgraphics(gcf, 'boxplot_shape_deviation.eps', 'ContentType','vector');
% exportgraphics(gcf, 'boxplot_shape_deviation.png', 'Resolution', 600);

%% ========= 4.7) Violin plot of shape deviation =========

shapeErr_violin = shapeErr_plot(:);
shapeErr_violin = shapeErr_violin(isfinite(shapeErr_violin));

% 去掉 0 error，一般对应 base 点 [0 0 0]
shapeErr_violin = shapeErr_violin(shapeErr_violin > 1e-9);

% 防止极小负数，比如 -1e-12
shapeErr_violin(shapeErr_violin < 0 & shapeErr_violin > -1e-9) = 0;

figure('Name','Violin Plot of Shape Deviation', ...
       'Position',[260, 220, 380, 340]);

hold on; box on;

% ===== colors =====
cBox  = [31 102 130] / 255;      % violin color
cRed  = [246 153 141] / 255;     % median color
cEdge = [0.15 0.15 0.15];        % box/whisker edge color

% ===== robust density estimation =====
if numel(shapeErr_violin) < 2 || numel(unique(shapeErr_violin)) < 2
    y0 = shapeErr_violin(1);
    yGrid = linspace(max(0, y0 - 0.5), y0 + 0.5, 200).';
    yDensity = exp(-((yGrid - y0).^2) / (2 * 0.08^2));
else
    % 不设置 Support，避免 0 值导致报错
    [yDensity, yGrid] = ksdensity(shapeErr_violin, ...
        'NumPoints', 200);

    % 只保留非负误差范围
    keepGrid = yGrid >= 0;
    yGrid = yGrid(keepGrid);
    yDensity = yDensity(keepGrid);
end

% ===== force column vectors to avoid patch size mismatch =====
yGrid = yGrid(:);
yDensity = yDensity(:);

% ===== make violin narrower =====
violinWidth = 0.2;

if ~isempty(yDensity) && max(yDensity) > 0
    xDensity = yDensity / max(yDensity) * violinWidth;
else
    xDensity = zeros(size(yGrid));
end

xDensity = xDensity(:);
xCenter = 1;

% ===== violin patch =====
Xv = [xCenter - xDensity; flipud(xCenter + xDensity)];
Yv = [yGrid;              flipud(yGrid)];

patch(Xv, Yv, cBox, ...
    'FaceAlpha', 0.35, ...
    'EdgeColor', cBox, ...
    'LineWidth', 1.0, ...
    'HandleVisibility', 'off');

% ===== boxplot =====
boxplot(shapeErr_violin, ...
    ones(numel(shapeErr_violin),1), ...
    'Positions', xCenter, ...
    'Widths', 0.08, ...
    'Labels', {'Shape deviation'}, ...
    'Symbol', '');   % no outliers

% ===== style median / whiskers =====
set(findobj(gca, 'Tag', 'Median'), 'Color', cRed, 'LineWidth', 1.6);

set(findobj(gca, 'Tag', 'Whisker'), 'Color', cEdge, 'LineWidth', 0.9);
set(findobj(gca, 'Tag', 'Upper Whisker'), 'Color', cEdge, 'LineWidth', 0.9);
set(findobj(gca, 'Tag', 'Lower Whisker'), 'Color', cEdge, 'LineWidth', 0.9);

% ===== remove upper/lower cap lines =====
set(findobj(gca, 'Tag', 'Upper Adjacent Value'), 'Visible', 'off');
set(findobj(gca, 'Tag', 'Lower Adjacent Value'), 'Visible', 'off');

% ===== fixed axis range =====
ylim([0 20]);


% % ===== fill box interior with white =====
% hBox = findobj(gca, 'Tag', 'Box');
% 
% for k = 1:length(hBox)
%     xBox = get(hBox(k), 'XData');
%     yBox = get(hBox(k), 'YData');
% 
%     % hide original outline
%     set(hBox(k), 'Visible', 'off');
% 
%     % draw white-filled box
%     patch(xBox, yBox, [1 1 1], ...
%         'EdgeColor', cEdge, ...
%         'LineWidth', 1.0, ...
%         'FaceAlpha', 1.0, ...
%         'HandleVisibility', 'off');
% end

% % ===== bring median / whiskers to top =====
% uistack(findobj(gca, 'Tag', 'Median'), 'top');
% uistack(findobj(gca, 'Tag', 'Whisker'), 'top');
% uistack(findobj(gca, 'Tag', 'Upper Whisker'), 'top');
% uistack(findobj(gca, 'Tag', 'Lower Whisker'), 'top');
% 
% % ===== reference lines =====
% yline(3.0, '--', '3 mm', 'LineWidth', 0.9);
% yline(5.0, '--', '5 mm', 'LineWidth', 0.9);
% 
% ylabel('Absolute error (mm)');
% title(sprintf('Shape deviation of marker points | N=%d', numel(shapeErr_violin)));
% 
% xlim([0.75 1.25]);
% ylim([0, max(10, ceil(max(shapeErr_violin)+2))]);
% 
% set(gca, 'XTick', 1, 'XTickLabel', {'Shape deviation'});
% grid on;

% exportgraphics(gcf, 'violin_shape_deviation.eps', 'ContentType','vector');
% exportgraphics(gcf, 'violin_shape_deviation.png', 'Resolution', 600);

%% ========= 5) plotting =========
figure('Color','w','Position',[100 80 1000 800]); hold on; box on; 

% ---- axis range ----
allPts = [Pm; Qi];
xmin = -150; xmax = 150;
ymin = -150; ymax = 150;
zmin = 0;    zmax = 300;

% ---- colors ----
cIdeal = [0.65 0.65 0.65];   % gray ideal trajectory
cMeas  = [0.10 0.10 0.10];   % dark measured fitting shape
cShadow = [0 0 0];           % black shadow
cPlane  = [0.92 0.92 0.92];  % light gray plane
cPts    = [0.85 0.15 0.15];  % measured markers

% % ========= 7) main trajectories =========
% ideal trajectory
plot3(Qi(:,1), Qi(:,2), Qi(:,3), '--', ...
    'Color', cIdeal, 'LineWidth', 2.5);

% measured fitting shape
plot3(Pm(:,1), Pm(:,2), Pm(:,3), '-', ...
    'Color', cMeas, 'LineWidth', 3.0);

% measured raw points
scatter3(P(:,1), P(:,2), P(:,3), 55, ...
    'filled', 'MarkerFaceColor', cPts, 'MarkerEdgeColor', 'none');

%% ========= 8) filled shadow bands + projection lines =========
cBand   = [0 0 0];   % 填充阴影颜色：黑色
alphaXY = 0.3;      % XY 平面阴影透明度
alphaXZ = 0.3;      % XZ 平面阴影透明度
alphaYZ = 0.3;      % YZ 平面阴影透明度

% ===== 先画"填满的shadow带" =====
addShadowBand(Pm, Qi, 'xy', zmin, cBand, alphaXY);
addShadowBand(Pm, Qi, 'xz', -ymin, cBand, alphaXZ);
addShadowBand(Pm, Qi, 'yz', xmax, cBand, alphaYZ);

% % ===== 再画 ideal projection 边界线（灰色虚线）=====
% plot3(Qi(:,1), Qi(:,2), zmin * ones(size(Qi,1),1), '-', ...
%     'Color', [0.5 0.5 0.5], 'LineWidth', 1.5); % XY
% 
% plot3(Qi(:,1), -ymin * ones(size(Qi,1),1), Qi(:,3), '-', ...
%     'Color', [0.5 0.5 0.5], 'LineWidth', 1.5); % XZ
% 
% plot3(xmax * ones(size(Qi,1),1), Qi(:,2), Qi(:,3), '-', ...
%     'Color', [0.5 0.5 0.5], 'LineWidth', 1.5); % YZ
% 
% % ===== 再画 measured projection 边界线（黑色实线）=====
% plot3(Pm(:,1), Pm(:,2), zmin * ones(size(Pm,1),1), '-', ...
%     'Color', [1 0 0], 'LineWidth', 1.8); % XY
% 
% plot3(Pm(:,1), -ymin * ones(size(Pm,1),1), Pm(:,3), '-', ...
%     'Color', [1 0 0], 'LineWidth', 1.8); % XZ
% 
% plot3(xmax * ones(size(Pm,1),1), Pm(:,2), Pm(:,3), '-', ...
%     'Color', [1 0 0], 'LineWidth', 1.8); % YZ

%% ========= 8) filled shadow bands + projection lines =========
cBand   = [0 0 0];
alphaXY = 1;
alphaXZ = 1;
alphaYZ = 1;
% alpha45 = 1;   % x-y=0 plane projection alpha

% ===== 先画填满的 shadow band =====
addShadowBand(Pm, Qi, 'xy',   zmin, cBand, alphaXY);
addShadowBand(Pm, Qi, 'xz',   -ymin, cBand, alphaXZ);
addShadowBand(Pm, Qi, 'yz',   xmax, cBand, alphaYZ);
% addShadowBand(Pm, Qi, 'xmy0', 0,    cBand, alpha45);   % 新增

% ===== 计算 x-y=0 平面上的投影 =====
Pm45 = project_to_xmy0(Pm);
Qi45 = project_to_xmy0(Qi);

% ===== ideal projection 边界线 =====
plot3(Qi(:,1), Qi(:,2), zmin * ones(size(Qi,1),1), '-', ...
    'Color', cBand, 'LineWidth', 1); % XY

plot3(Qi(:,1), -ymin * ones(size(Qi,1),1), Qi(:,3), '-', ...
    'Color', cBand, 'LineWidth', 1); % XZ

plot3(xmax * ones(size(Qi,1),1), Qi(:,2), Qi(:,3), '-', ...
    'Color', cBand, 'LineWidth', 1); % YZ

% plot3(Qi45(:,1), Qi45(:,2), Qi45(:,3), '-', ...
%     'Color', cBand, 'LineWidth', 1.5); % x-y=0  新增

% ===== measured projection 边界线 =====
plot3(Pm(:,1), Pm(:,2), zmin * ones(size(Pm,1),1), '-', ...
    'Color', cBand, 'LineWidth', 1); % XY

plot3(Pm(:,1), -ymin * ones(size(Pm,1),1), Pm(:,3), '-', ...
    'Color', cBand, 'LineWidth', 1); % XZ

plot3(xmax * ones(size(Pm,1),1), Pm(:,2), Pm(:,3), '-', ...
    'Color', cBand, 'LineWidth', 1); % YZ

% plot3(Pm45(:,1), Pm45(:,2), Pm45(:,3), '-', ...
%     'Color', cBand, 'LineWidth', 1.8); % x-y=0  新增

%% ========= 9) formatting =========
xlabel('x [mm]');
ylabel('y [mm]');
zlabel('z [mm]');

title({
    'Measured Fitting Shape vs Ideal Trajectory', ...
    sprintf('RMS path deviation = %.2f mm   |   Tip error = %.2f mm', E_path_rms, E_tip)
    });

axis equal;
xlim([xmin xmax]);
ylim([ymin ymax]);
zlim([zmin zmax]);

view([-63 14]);
camproj('perspective');

% legend({'Ideal trajectory', ...
%         'Measured fitting shape', ...
%         'Measured raw points'}, ...
%         'Location','best');

function Pq = resample_polyline(P, n)
    % P: Nx3 polyline points
    % n: number of resampled points
    % Robust version: removes duplicate/zero-length samples before interp1

    if size(P,1) < 2
        Pq = P;
        return;
    end

    % Keep first 3 columns
    P = P(:,1:3);

    % Remove invalid rows
    P = P(all(isfinite(P),2),:);

    if size(P,1) < 2
        Pq = repmat(P(1,:), n, 1);
        return;
    end

    % Compute segment lengths
    ds = sqrt(sum(diff(P,1,1).^2, 2));

    % Remove zero-length consecutive duplicate points
    keep = [true; ds > 1e-9];
    P = P(keep,:);

    if size(P,1) < 2
        Pq = repmat(P(1,:), n, 1);
        return;
    end

    % Recompute arc length after removing duplicates
    ds = sqrt(sum(diff(P,1,1).^2, 2));
    s  = [0; cumsum(ds)];

    % Extra safety: force unique arc-length samples
    [s_unique, ia] = unique(s, 'stable');
    P_unique = P(ia,:);

    if s_unique(end) < eps
        Pq = repmat(P_unique(1,:), n, 1);
        return;
    end

    % Query points along normalized arc length
    sq = linspace(0, s_unique(end), n).';

    xq = interp1(s_unique, P_unique(:,1), sq, 'linear');
    yq = interp1(s_unique, P_unique(:,2), sq, 'linear');
    zq = interp1(s_unique, P_unique(:,3), sq, 'linear');

    Pq = [xq, yq, zq];
end

function addShadowBand(A, B, planeName, planeValue, bandColor, alphaVal)
    % A: measured curve (Nx3)
    % B: ideal/reference curve (Nx3)
    % planeName: 'xy', 'xz', 'yz', or 'xmy0'
    % planeValue: zmin / ymin / xmax / dummy
    % bandColor: RGB color
    % alphaVal: transparency

    n = min(size(A,1), size(B,1));
    A = A(1:n, :);
    B = B(1:n, :);

    hold on;

    for i = 1:n-1
        switch lower(planeName)
            case 'xy'
                Xp = [A(i,1),   A(i+1,1), B(i+1,1), B(i,1)];
                Yp = [A(i,2),   A(i+1,2), B(i+1,2), B(i,2)];
                Zp = planeValue * ones(1,4);

            case 'xz'
                Xp = [A(i,1),   A(i+1,1), B(i+1,1), B(i,1)];
                Yp = planeValue * ones(1,4);
                Zp = [A(i,3),   A(i+1,3), B(i+1,3), B(i,3)];

            case 'yz'
                Xp = planeValue * ones(1,4);
                Yp = [A(i,2),   A(i+1,2), B(i+1,2), B(i,2)];
                Zp = [A(i,3),   A(i+1,3), B(i+1,3), B(i,3)];

            case 'xmy0'
                a1 = [(A(i,1)+A(i,2))/2,     (A(i,1)+A(i,2))/2,     A(i,3)];
                a2 = [(A(i+1,1)+A(i+1,2))/2, (A(i+1,1)+A(i+1,2))/2, A(i+1,3)];
                b1 = [(B(i,1)+B(i,2))/2,     (B(i,1)+B(i,2))/2,     B(i,3)];
                b2 = [(B(i+1,1)+B(i+1,2))/2, (B(i+1,1)+B(i+1,2))/2, B(i+1,3)];

                Xp = [a1(1), a2(1), b2(1), b1(1)];
                Yp = [a1(2), a2(2), b2(2), b1(2)];
                Zp = [a1(3), a2(3), b2(3), b1(3)];

            otherwise
                error('Unknown planeName: %s. Use xy / xz / yz / xmy0.', planeName);
        end

        patch(Xp, Yp, Zp, bandColor, ...
            'FaceAlpha', alphaVal, ...
            'EdgeColor', 'none', ...
            'HandleVisibility', 'off');
    end
end

function [distMin, closestPts] = point_to_polyline_distances(P, Q)
    % Compute closest Euclidean distance from each point in P to polyline Q.
    %
    % P: Mx3 measured marker points
    % Q: Nx3 ideal trajectory points
    %
    % distMin(i): minimum distance from P(i,:) to ideal trajectory polyline
    % closestPts(i,:): closest point on ideal trajectory polyline

    P = P(:,1:3);
    Q = Q(:,1:3);

    P = P(all(isfinite(P),2),:);
    Q = Q(all(isfinite(Q),2),:);

    assert(size(Q,1) >= 2, 'Ideal trajectory Q must contain at least 2 points.');

    % remove zero-length duplicate segments in Q
    ds = sqrt(sum(diff(Q,1,1).^2, 2));
    keep = [true; ds > 1e-9];
    Q = Q(keep,:);

    nP = size(P,1);
    nSeg = size(Q,1) - 1;

    distMin = nan(nP,1);
    closestPts = nan(nP,3);

    for i = 1:nP
        p = P(i,:);

        bestDist = inf;
        bestPt = [nan nan nan];

        for j = 1:nSeg
            a = Q(j,:);
            b = Q(j+1,:);
            v = b - a;

            vv = dot(v, v);

            if vv < 1e-12
                % zero-length segment fallback
                c = a;
            else
                % projection parameter on segment
                t = dot(p - a, v) / vv;

                % clamp to segment [0,1]
                t = max(0, min(1, t));

                % closest point on this segment
                c = a + t * v;
            end

            d = norm(p - c);

            if d < bestDist
                bestDist = d;
                bestPt = c;
            end
        end

        distMin(i) = bestDist;
        closestPts(i,:) = bestPt;
    end
end

function Pp = project_to_xmy0(P)
    % Orthogonal projection onto plane x - y = 0  (i.e. x = y)
    s = (P(:,1) + P(:,2)) / 2;
    Pp = [s, s, P(:,3)];
end