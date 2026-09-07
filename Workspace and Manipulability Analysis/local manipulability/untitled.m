clc;
clear;
close all;

%% Read data
T = readtable('ext_25point_segment_lengths.csv');

z   = T.target_z_mm;
ds1 = T.ds1_mm;
ds2 = T.ds2_mm;

%% Colors
cSalmon = [246 153 141] / 255;
cMint   = [164 218 204] / 255;

%% Plot
figure('Color','w', ...
       'Position',[200 200 850 500]);

x = 1:height(T);

b = bar(x, [ds1 ds2], ...
    'stacked', ...
    'BarWidth', 0.78, ...
    'EdgeColor','none');

b(1).FaceColor = cMint;
b(2).FaceColor = cSalmon;

%% Axis
xlabel('Tip position z [mm]');
ylabel('Segment length [mm]');

% 只标部分 z，避免25个数字挤在一起
tickIdx = 1:2:height(T);

xticks(tickIdx);
xticklabels(string(z(tickIdx)));

xlim([0.3 height(T)+0.7]);

set(gca, ...
    'FontSize',12, ...
    'LineWidth',1, ...
    'TickDir','out');

box on;

legend({'Segment 1','Segment 2'}, ...
    'Location','northwest', ...
    'Box','off');

%% Export
exportgraphics(gcf, ...
    'ext_segment_lengths_vs_z.pdf', ...
    'ContentType','vector');

exportgraphics(gcf, ...
    'ext_segment_lengths_vs_z.png', ...
    'Resolution',600);