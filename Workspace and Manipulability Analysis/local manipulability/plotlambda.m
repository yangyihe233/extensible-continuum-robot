%% plot_lambda_3D_like_paper.m
clc; close all;

%% ====== 读取 CSV ======
fixFile = 'fix.csv';
extFile = 'ext.csv';
assert(exist(fixFile,'file')==2, '找不到 %s', fixFile);
assert(exist(extFile,'file')==2, '找不到 %s', extFile);

Tfix = readtable(fixFile);
Text = readtable(extFile);

% 只取需要列并按 z 排序
Tfix = sortrows(Tfix(:,{'z','lambda1','lambda2','lambda3'}), 'z');
Text = sortrows(Text(:,{'z','lambda1','lambda2','lambda3'}), 'z');

% 对齐相同的 z（保险）
[zCommon, ia, ib] = intersect(Tfix.z, Text.z);
Tfix = Tfix(ia,:);
Text = Text(ib,:);

z  = zCommon(:);

%% ====== 颜色设置（FIX vs EXT 颜色明显不同） ======
cFixBase = [246 153 141]/255;   % 橙
cExtBase = [31 102 130]/255;   % 蓝青

% 同一体系内稍微分层（仍保持 FIX/EXT 主色区别）
shade = [1.00, 0.88, 0.78];    % 对应 λ1,λ2,λ3
mix2white = @(c,s) c*s + (1-s)*1;   % s=1 原色，s小更浅

alphaFace = 0.22;    % 面透明度（可调 0.15~0.35）
lw = 2.2;
ms = 30;

%% ====== 平滑（pchip） ======
zq = linspace(min(z), max(z), 600).';
pchip = @(y) interp1(z, y, zq, 'pchip');

%% ===================== 读取并对齐 z =====================
Tfix = readtable(fixFile);
Text = readtable(extFile);

needVars = {'z','lambda1','lambda2','lambda3','error'};
Tfix = sortrows(rmmissing(Tfix(:,needVars)), 'z');
Text = sortrows(rmmissing(Text(:,needVars)), 'z');

% 对齐共同 z（防止某些点缺失）
[zCommon, ia, ib] = intersect(Tfix.z, Text.z);
Tfix = Tfix(ia,:);
Text = Text(ib,:);

zFix = Tfix.z(:);
zExt = Text.z(:);
zMin = max(min(zFix), min(zExt));
zMax = min(max(zFix), max(zExt));

% 用于平滑线的密集 z
zq = linspace(zMin, zMax, 600).';

% pchip 平滑（不依赖工具箱）
smoothPchip = @(z,y) interp1(z, y, zq, 'pchip', 'extrap');

%% ====== 画 3D 分层图 ======
fig1 = figure('Color','w','Renderer','opengl');
ax = axes(fig1); hold(ax,'on'); box(ax,'on'); grid(ax,'on');

% 纵轴(层)位置：1=λ1, 2=λ2, 3=λ3
yLayers = [1 2 3];
dy = 0.05;            % FIX/EXT 在同一层的左右错开量（避免重叠）
yFix = yLayers - dy;
yExt = yLayers + dy;

% labels
set(ax,'YTick', yLayers, 'YTickLabel', {'\lambda_1','\lambda_2','\lambda_3'});

xlabel(ax,'z [mm] (140:5:260)');
ylabel(ax,'metric');
zlabel(ax,'\lambda value');
title(ax,'3D layered view (paper-like): FIX vs EXT, \lambda_1/\lambda_2/\lambda_3 vs z');

view(ax, [220 22]);         % 视角类似论文图
camproj(ax,'perspective');

% 收集 legend 句柄（只放 FIX/EXT 两类，避免太乱）
hLegFix = plot3(ax, nan, nan, nan, '-', 'LineWidth', lw, 'Color', cFixBase);
hLegExt = plot3(ax, nan, nan, nan, '-', 'LineWidth', lw, 'Color', cExtBase);

lambdaNames = {'lambda1','lambda2','lambda3'};

for k = 1:3
    ykFix = yFix(k);
    ykExt = yExt(k);

    % 当前层颜色（略分层）
    cFix = mix2white(cFixBase, shade(k));
    cExt = mix2white(cExtBase, shade(k));

    % 原始数据
    yFixRaw = Tfix.(lambdaNames{k});
    yExtRaw = Text.(lambdaNames{k});

    % 平滑曲线数据
    yFixSm = pchip(yFixRaw);
    yExtSm = pchip(yExtRaw);

    % --- FIX 面(填充到0) + 平滑线 + scatter ---
    addFilledSheet(ax, zq, ykFix, yFixSm, cFix, alphaFace);
    plot3(ax, zq, ykFix*ones(size(zq)), yFixSm, '-', 'LineWidth', lw, 'Color', cFix);
    scatter3(ax, z,  ykFix*ones(size(z)), yFixRaw, ms, 'o', ...
        'MarkerEdgeColor', cFix, 'MarkerFaceColor','none', 'LineWidth', 1.1);

    % --- EXT 面(填充到0) + 平滑线 + scatter ---
    addFilledSheet(ax, zq, ykExt, yExtSm, cExt, alphaFace);
    plot3(ax, zq, ykExt*ones(size(zq)), yExtSm, '-', 'LineWidth', lw, 'Color', cExt);
    scatter3(ax, z,  ykExt*ones(size(z)), yExtRaw, ms, 's', ...
        'MarkerEdgeColor', cExt, 'MarkerFaceColor','none', 'LineWidth', 1.1);
end

% 轴范围（让底部从0开始更像参考图）
zMaxVal = max([Tfix.lambda1;Tfix.lambda2;Tfix.lambda3;Text.lambda1;Text.lambda2;Text.lambda3]);
zlim(ax, [0, ceil(zMaxVal/10)*10]);

legend(ax, [hLegFix, hLegExt], {'FIX','EXT'}, 'Location','northeast');

%% ===================== 2) sqrt(lambda1*lambda2*lambda3) vs z =====================
fig2 = figure('Color','w');
ax2 = axes(fig2); hold(ax2,'on'); box(ax2,'on'); grid(ax2,'on');

gFix = sqrt(max(Tfix.lambda1 .* Tfix.lambda2 .* Tfix.lambda3, 0));
gExt = sqrt(max(Text.lambda1 .* Text.lambda2 .* Text.lambda3, 0));

plot(ax2, zq, smoothPchip(zFix, gFix), '-', 'LineWidth', lw, 'Color', cFix);
plot(ax2, zq, smoothPchip(zExt, gExt), '-', 'LineWidth', lw, 'Color', cExt);

scatter(ax2, zFix, gFix, ms,  'MarkerEdgeColor', cFix, 'MarkerFaceColor','none', 'LineWidth', 1.2);
scatter(ax2, zExt, gExt, ms, 'MarkerEdgeColor', cExt, 'MarkerFaceColor','none', 'LineWidth', 1.2);

xlabel(ax2, 'z [mm] (140:5:260)');
ylabel(ax2, 'sqrt(\lambda_1 \lambda_2 \lambda_3)');
title(ax2, 'FIX vs EXT: sqrt(\lambda_1\lambda_2\lambda_3) vs z (scatter + smooth)');
legend(ax2, {'FIX smooth','EXT smooth','FIX points','EXT points'}, 'Location','best');

%% ===================== 3) error vs z（平面图） =====================
fig3 = figure('Color','w');
ax3 = axes(fig3); hold(ax3,'on'); box(ax3,'on'); grid(ax3,'on');

eFix = Tfix.error;
eExt = Text.error;

plot(ax3, zq, smoothPchip(zFix, eFix), '-', 'LineWidth', lw, 'Color', cFix);
plot(ax3, zq, smoothPchip(zExt, eExt), '-', 'LineWidth', lw, 'Color', cExt);

scatter(ax3, zFix, eFix, ms, 'MarkerEdgeColor', cFix, 'MarkerFaceColor','none', 'LineWidth', 1.2);
scatter(ax3, zExt, eExt, ms, 'MarkerEdgeColor', cExt, 'MarkerFaceColor','none', 'LineWidth', 1.2);

xlabel(ax3, 'z [mm] (140:5:260)');
ylabel(ax3, 'IK error [mm]');
title(ax3, 'FIX vs EXT: error vs z (scatter + smooth)');
legend(ax3, {'FIX smooth','EXT smooth','FIX points','EXT points'}, 'Location','best');

%% ===================== 4) sqrt(lambda1/lambda3) vs z =====================
fig4 = figure('Color','w');
ax4 = axes(fig4); hold(ax4,'on'); box(ax4,'on'); grid(ax4,'on');

ccFix = sqrt(max(Tfix.lambda1 ./ Tfix.lambda3, 0));
ccExt = sqrt(max(Text.lambda1 ./ Text.lambda3, 0));

plot(ax4, zq, smoothPchip(zFix, ccFix), '-', 'LineWidth', lw, 'Color', cFix);
plot(ax4, zq, smoothPchip(zExt, ccExt), '-', 'LineWidth', lw, 'Color', cExt);

scatter(ax4, zFix, ccFix, ms, 'MarkerEdgeColor', cFix, 'MarkerFaceColor','none', 'LineWidth', 1.2);
scatter(ax4, zExt, ccExt, ms, 'MarkerEdgeColor', cExt, 'MarkerFaceColor','none', 'LineWidth', 1.2);

xlabel(ax4, 'z [mm] (140:5:260)');
ylabel(ax4, 'sqrt(\lambda_1 / \lambda_3)');
title(ax4, 'FIX vs EXT: sqrt(\lambda_1/\lambda_3) vs z (scatter + smooth)');
legend(ax4, {'FIX smooth','EXT smooth','FIX points','EXT points'}, 'Location','best');

%% ===================== 可选导出 =====================
% exportgraphics(fig1, 'lambda1_vs_z.png', 'Resolution', 300);
% exportgraphics(fig2, 'sqrt_lambda123_vs_z.png', 'Resolution', 300);
% exportgraphics(fig3, 'error_vs_z.png', 'Resolution', 300);

disp('Done: 3 planar comparison figures generated.');

%% ====== local function ======
function addFilledSheet(ax, x, yConst, zTop, faceColor, faceAlpha)
% 在 y=yConst 的平面上做 "填充到0 的半透明面"（类似论文图那种幕布）
x = x(:);
zTop = zTop(:);

xp = [x; flipud(x)];
yp = yConst * ones(size(xp));
zp = [zTop; zeros(size(zTop))];

patch(ax, xp, yp, zp, faceColor, ...
    'FaceAlpha', faceAlpha, ...
    'EdgeColor', 'none');
end