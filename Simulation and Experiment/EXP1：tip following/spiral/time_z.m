clc; clear; close all;

%% 1) 读取 CSV 文件
fileName = 'meas_points_stable.csv';
T = readtable(fileName);

%% 2) 读取时间和点云坐标
t = T.t_s;
x = T.x;
y = T.y;
z = T.z;

%% 3) 如果有 meas_valid，只保留有效测量点
if any(strcmp(T.Properties.VariableNames, 'meas_valid'))
    validIdx = T.meas_valid == 1;
    t = t(validIdx);
    x = x(validIdx);
    y = y(validIdx);
    z = z(validIdx);
end

%% 4) 自定义蓝色 colormap：低 z 浅蓝，高 z 深蓝
nColor = 256;

lightBlue = [0.80, 0.92, 1.00];   % 浅蓝
darkBlue  = [0.00, 0.15, 0.65];   % 深蓝

blueMap = [
    linspace(lightBlue(1), darkBlue(1), nColor)', ...
    linspace(lightBlue(2), darkBlue(2), nColor)', ...
    linspace(lightBlue(3), darkBlue(3), nColor)'
];

%% 5) 画 3D 点云图：颜色由 z 控制
figure;
scatter3(x, y, z, 35, z, 'filled');

colormap(blueMap);
colorbar;

xlabel('X position');
ylabel('Y position');
zlabel('Z position');
title('Point Cloud: Higher Z = Darker Blue');

grid on;
axis equal;
view(3);

cb = colorbar;
cb.Label.String = 'Z position';

%% 6) 可选：时间 - Z 坐标关系图，也用同样蓝色深浅
figure;
scatter(t, z, 30, z, 'filled');

colormap(blueMap);
colorbar;

xlabel('Time (s)');
ylabel('Z position');
title('Z Position Over Time: Higher Z = Darker Blue');

grid on;

cb = colorbar;
cb.Label.String = 'Z position';