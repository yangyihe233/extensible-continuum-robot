function compare_sameTip_analyticEllipsoid()
clc; close all; rng(1);

%% ===================== USER INPUT =====================
pTarget = [80; 20; 140];  

theta1_deg_rng = [1, 90];
theta2_deg_rng = [1, 180];
phi_rng        = [-pi, pi];

ds_rng = [45, 150];
ds_fix = 150;

% IK 随机搜索次数（越大越容易贴近同一 tip）
N_IK_fix = 100000;
N_IK_ext = 150000;

tolWarn = 1;      % mm: 找到的 tip 误差大于这个就 warning

% 椭球显示（你要求 scale=1；你现在用 0.5）
ellScale = 0.5;
    function export_ellipsoid_overlay_png(axSrc, outPng, dpi)

if nargin < 3, dpi = 600; end

% 尺寸对齐
posAx = getpixelposition(axSrc, true);
w = max(50, round(posAx(3)));
h = max(50, round(posAx(4)));

% 找椭球（从原轴读取"你想要的透明度"）
hEllSrc = findall(axSrc, 'Tag','ELLIPSOID');
alphaWanted = 1;
if ~isempty(hEllSrc)
    fa = get(hEllSrc(1), 'FaceAlpha');
    if isnumeric(fa), alphaWanted = fa; end   % 你这里通常是 0.22
end

% 1) 用品红背景导出临时PNG（椭球先画成不透明，避免颜色混合）
bg = [1 0 1];                  % 品红
tmpPng = [tempname '.png'];

figO = figure('Color', bg, 'Renderer','opengl');
set(figO,'Units','pixels','Position',[100 100 w h]);
set(figO,'InvertHardcopy','off');

axO = axes(figO, 'Units','normalized','Position',[0 0 1 1]);
hold(axO,'on');
apply_axis_view_and_limits(axO, axSrc);
axis(axO,'equal'); axis(axO,'off');
set(axO,'Color', bg);

% 只拷贝椭球
if ~isempty(hEllSrc)
    copyobj(hEllSrc, axO);
end

% 关键：临时导出时把椭球设为不透明（拿到正确RGB）
hEllO = findall(axO, 'Tag','ELLIPSOID');
if ~isempty(hEllO)
    set(hEllO, 'FaceAlpha', 1);
end

lighting(axO,'gouraud');
camlight(axO,'headlight');
material(axO,'dull');

exportgraphics(figO, tmpPng, 'Resolution', dpi);
close(figO);

% 2) 读回临时PNG，生成覆盖mask（aMask: 0..1）
rgb = imread(tmpPng);                 % uint8 HxWx3
rgbd = double(rgb)/255;
bg3  = reshape(bg,1,1,3);

d = sqrt(sum((rgbd - bg3).^2, 3));    % 到背景色距离

t0 = 0.02;   % 全透明阈值
t1 = 0.10;   % 全不透明阈值
aMask = (d - t0) / (t1 - t0);
aMask = max(0, min(1, aMask));

% 3) 去边缘"品红污染"（只会出现在抗锯齿边缘）
fg = zeros(size(rgbd));
den = max(aMask, 1e-6);
for c = 1:3
    fg(:,:,c) = (rgbd(:,:,c) - (1-aMask).*bg(c)) ./ den;
end
fg = max(0, min(1, fg));

outRGB   = uint8(round(255*fg));
outAlpha = uint8(round(255*(aMask * alphaWanted)));  % ✅ 这里把透明度写进PNG alpha

imwrite(outRGB, outPng, 'Alpha', outAlpha);

if exist(tmpPng,'file'), delete(tmpPng); end
fprintf('Exported transparent PNG (no color shift): %s\n', outPng);
end
% drawAnimation 参数与坐标系显示
axBox = 160;
lim  = 320;

% 颜色
% EXT: 紫 -> 蓝青
colExt = [0.5765 0.4392 0.8588;
          0.20   0.75   1.00];

% FIX: 橙 -> 黄
colFix = [0.95   0.45   0.20;
          1.00   0.90   0.20];

% 速度上限（决定椭球大小；要体现伸缩优势：dsdotMax别设太小）
thdotMax = deg2rad(40);   % rad/s
phdotMax = deg2rad(60);   % rad/s
dsdotMax = 60;            % mm/s

W_fix = diag(1./([thdotMax phdotMax thdotMax phdotMax].^2));
W_ext = diag(1./([thdotMax phdotMax dsdotMax thdotMax phdotMax dsdotMax].^2));

%% ===================== 1) IK: find configs for same tip =====================
fix = ik_random_fix(pTarget, N_IK_fix, theta1_deg_rng, theta2_deg_rng, phi_rng, ds_fix);
ext = ik_random_ext(pTarget, N_IK_ext, theta1_deg_rng, theta2_deg_rng, phi_rng, ds_rng);

fprintf('\n===== IK RESULT (same target tip) =====\n');
fprintf('Target tip : [%.2f %.2f %.2f]^T\n', pTarget(1),pTarget(2),pTarget(3));
fprintf('FIX tip    : [%.2f %.2f %.2f]^T  err=%.3f mm\n', fix.tip(1),fix.tip(2),fix.tip(3), norm(fix.tip-pTarget));
fprintf('EXT tip    : [%.2f %.2f %.2f]^T  err=%.3f mm\n', ext.tip(1),ext.tip(2),ext.tip(3), norm(ext.tip-pTarget));

if norm(fix.tip-pTarget) > tolWarn, warning('FIX IK not close. Increase N_IK_fix or change pTarget.'); end
if norm(ext.tip-pTarget) > tolWarn, warning('EXT IK not close. Increase N_IK_ext or change pTarget.'); end

%% ===================== 2) Analytic Jacobian -> velocity ellipsoid =====================
Jfix = jacobian_tip_fix_analytic(fix.q, ds_fix);
Jext = jacobian_tip_ext_analytic(ext.q);

Afix = Jfix * (W_fix \ eye(4)) * Jfix.';  Afix = (Afix + Afix.')/2;
Aext = Jext * (W_ext \ eye(6)) * Jext.';  Aext = (Aext + Aext.')/2;

axesFix = ellipsoid_axes_from_A(Afix);
axesExt = ellipsoid_axes_from_A(Aext);

fprintf('\n===== Ellipsoid principal axes (scale=1) =====\n');
fprintf('FIX axes [a1 a2 a3] = [%.4g %.4g %.4g]\n', axesFix(1),axesFix(2),axesFix(3));
fprintf('EXT axes [a1 a2 a3] = [%.4g %.4g %.4g]\n', axesExt(1),axesExt(2),axesExt(3));
% ===== 打印 EXT 两段长度（ds1/ds2）=====
ds1_ext = ext.q(3);
ds2_ext = ext.q(6);
fprintf('EXT segment lengths: ds1 = %.2f mm, ds2 = %.2f mm (ds1+ds2=%.2f mm)\n', ...
        ds1_ext, ds2_ext, ds1_ext+ds2_ext);

%% ===================== 3) Visualize: left FIX, right EXT (same style) =====================
fig = figure('Color','w','Renderer','opengl');
tl = tiledlayout(1,2,'Padding','compact','TileSpacing','compact');

axL = nexttile(tl,1);
render_one_panel(axL, fix.L, axBox, lim, fix.tip, pTarget, Afix, ellScale, colFix, 'FIX (q=[\theta,\phi]x2, ds=150)');

axR = nexttile(tl,2);
render_one_panel(axR, ext.L, axBox, lim, ext.tip, pTarget, Aext, ellScale, colExt, 'EXT (q=[\theta,\phi,ds]x2)');

% 统一相机/透视
linkprop([axL,axR], {'CameraPosition','CameraTarget','CameraUpVector','CameraViewAngle'});

% %% ===================== 4) 导出：矢量(不含椭球) + 透明PNG(仅椭球) =====================
% % --- 每个 panel 单独导出（最适合 Illustrator 对齐叠加）---
% export_axis_base_vector(axL, 'FIX_base.pdf', 'FIX_base.eps');     % ✅ 不含椭球
% export_axis_base_vector(axR, 'EXT_base.pdf', 'EXT_base.eps');     % ✅ 不含椭球
% 
% export_ellipsoid_overlay_png(axL, 'FIX_ellipsoid_overlay.png', 1000); % ✅ 仅椭球，透明背景
% export_ellipsoid_overlay_png(axR, 'EXT_ellipsoid_overlay.png', 1000); % ✅ 仅椭球，透明背景
% 
% disp('Exported: FIX_base.pdf/.eps + FIX_ellipsoid_overlay.png');
% disp('Exported: EXT_base.pdf/.eps + EXT_ellipsoid_overlay.png');

end

%% ========================================================================
%% IK (random search)
%% ========================================================================
function out = ik_random_fix(pTarget, N, th1rng_deg, th2rng_deg, phirng, ds_fix)
bestErr = inf;

for i=1:N
    th1 = deg2rad(randu(th1rng_deg));
    th2 = deg2rad(randu(th2rng_deg));
    ph1 = randu(phirng);
    ph2 = randu(phirng);

    q = [th1; ph1; th2; ph2];
    tip = tip_twoSeg_from_q_fix(q, ds_fix);

    err = norm(tip - pTarget);
    if err < bestErr
        bestErr = err;
        out.q = q;
        out.tip = tip;
        out.L = L_from_theta_phi_ds_twoSeg(th1,ph1,ds_fix, th2,ph2,ds_fix);
    end
end
end

function out = ik_random_ext(pTarget, N, th1rng_deg, th2rng_deg, phirng, ds_rng)
bestErr = inf;

for i=1:N
    th1 = deg2rad(randu(th1rng_deg));
    th2 = deg2rad(randu(th2rng_deg));
    ph1 = randu(phirng);
    ph2 = randu(phirng);
    ds1 = randu(ds_rng);
    ds2 = randu(ds_rng);

    q = [th1; ph1; ds1; th2; ph2; ds2];
    tip = tip_twoSeg_from_q_ext(q);

    err = norm(tip - pTarget);
    if err < bestErr
        bestErr = err;
        out.q = q;
        out.tip = tip;
        out.L = L_from_theta_phi_ds_twoSeg(th1,ph1,ds1, th2,ph2,ds2);
    end
end
end

%% ========================================================================
%% Analytic Jacobians
%% ========================================================================
function J = jacobian_tip_fix_analytic(q, ds_fix)
% q = [th1; ph1; th2; ph2], ds1=ds2=ds_fix
th1=q(1); ph1=q(2); th2=q(3); ph2=q(4);
ds1=ds_fix; ds2=ds_fix;

p2 = seg_p(th2,ph2,ds2);

R1  = Rz(ph1)*Ry(th1)*Rz(-ph1);

dR_dth1 = Rz(ph1)*dRy_dth(th1)*Rz(-ph1);
dR_dph1 = dRz_dph(ph1)*Ry(th1)*Rz(-ph1) + Rz(ph1)*Ry(th1)*dRzminus_dph(ph1);

dp1_dth1 = seg_dp_dth(th1,ph1,ds1);
dp1_dph1 = seg_dp_dph(th1,ph1,ds1);

dp2_dth2 = seg_dp_dth(th2,ph2,ds2);
dp2_dph2 = seg_dp_dph(th2,ph2,ds2);

J = zeros(3,4);
J(:,1) = dp1_dth1 + dR_dth1*p2;
J(:,2) = dp1_dph1 + dR_dph1*p2;
J(:,3) = R1*dp2_dth2;
J(:,4) = R1*dp2_dph2;
end

function J = jacobian_tip_ext_analytic(q)
% q = [th1; ph1; ds1; th2; ph2; ds2]
th1=q(1); ph1=q(2); ds1=q(3);
th2=q(4); ph2=q(5); ds2=q(6);

p2 = seg_p(th2,ph2,ds2);

R1  = Rz(ph1)*Ry(th1)*Rz(-ph1);

dR_dth1 = Rz(ph1)*dRy_dth(th1)*Rz(-ph1);
dR_dph1 = dRz_dph(ph1)*Ry(th1)*Rz(-ph1) + Rz(ph1)*Ry(th1)*dRzminus_dph(ph1);

dp1_dth1 = seg_dp_dth(th1,ph1,ds1);
dp1_dph1 = seg_dp_dph(th1,ph1,ds1);
dp1_dds1 = seg_dp_dds(th1,ph1,ds1);

dp2_dth2 = seg_dp_dth(th2,ph2,ds2);
dp2_dph2 = seg_dp_dph(th2,ph2,ds2);
dp2_dds2 = seg_dp_dds(th2,ph2,ds2);

J = zeros(3,6);
J(:,1) = dp1_dth1 + dR_dth1*p2;
J(:,2) = dp1_dph1 + dR_dph1*p2;
J(:,3) = dp1_dds1;
J(:,4) = R1*dp2_dth2;
J(:,5) = R1*dp2_dph2;
J(:,6) = R1*dp2_dds2;
end

%% ========================================================================
%% FK from q (two-seg)
%% ========================================================================
function tip = tip_twoSeg_from_q_fix(q, ds_fix)
th1=q(1); ph1=q(2); th2=q(3); ph2=q(4);
p1 = seg_p(th1,ph1,ds_fix);
p2 = seg_p(th2,ph2,ds_fix);
R1 = Rz(ph1)*Ry(th1)*Rz(-ph1);
tip = p1 + R1*p2;
end

function tip = tip_twoSeg_from_q_ext(q)
th1=q(1); ph1=q(2); ds1=q(3);
th2=q(4); ph2=q(5); ds2=q(6);
p1 = seg_p(th1,ph1,ds1);
p2 = seg_p(th2,ph2,ds2);
R1 = Rz(ph1)*Ry(th1)*Rz(-ph1);
tip = p1 + R1*p2;
end

%% ========================================================================
%% Single segment: p and analytic partials
%% ========================================================================
function p = seg_p(th, ph, ds)
% p = (ds/th) * [(1-cos th) cph; (1-cos th) sph; sin th]
a = 1 - cos(th);
b = sin(th);
f = ds / max(th,1e-12);
p = f * [a*cos(ph); a*sin(ph); b];
end

function dp = seg_dp_dds(th, ph, ~)
% ∂p/∂ds = (1/th)*[(1-cos th)cph; (1-cos th)sph; sin th]
a = 1 - cos(th);
b = sin(th);
dp = (1 / max(th,1e-12)) * [a*cos(ph); a*sin(ph); b];
end

function dp = seg_dp_dph(th, ph, ds)
% ∂p/∂phi = (ds/th)*[-(1-cos th)sph; (1-cos th)cph; 0]
a = 1 - cos(th);
f = ds / max(th,1e-12);
dp = f * [-a*sin(ph); a*cos(ph); 0];
end

function dp = seg_dp_dth(th, ph, ds)
% ∂p/∂th = f*[ (b - a/th)cph; (b - a/th)sph; (cos th - b/th) ]
a = 1 - cos(th);
b = sin(th);
ct = cos(th);
f = ds / max(th,1e-12);
g = b - a/max(th,1e-12);
h = ct - b/max(th,1e-12);
dp = f * [g*cos(ph); g*sin(ph); h];
end

%% ========================================================================
%% Rotations and derivatives
%% ========================================================================
function R = Rz(ph)
c=cos(ph); s=sin(ph);
R=[c -s 0; s c 0; 0 0 1];
end

function R = Ry(th)
c=cos(th); s=sin(th);
R=[c 0 s; 0 1 0; -s 0 c];
end

function dR = dRz_dph(ph)
c=cos(ph); s=sin(ph);
dR=[-s -c 0; c -s 0; 0 0 0];
end

function dR = dRzminus_dph(ph)
% Rz(-ph) = [ c  s 0; -s c 0; 0 0 1]
% d/dph   = [-s  c 0; -c -s 0; 0 0 0]
c=cos(ph); s=sin(ph);
dR=[-s  c 0; -c -s 0; 0 0 0];
end

function dR = dRy_dth(th)
c=cos(th); s=sin(th);
dR=[-s 0 c; 0 0 0; -c 0 -s];
end

%% ========================================================================
%% Draw panel (must call drawAnimation)
%% ========================================================================
function render_one_panel(axDst, L, axBox, lim, ~, pTarget, A, ellScale, colEll, ttl)
figTmp = figure(520); clf(figTmp);
set(figTmp,'Color','w','Renderer','opengl');

% ✅ 用 drawAnimation 返回的 tip，保证"图上的 tip"和"椭球中心"一致
[~, tipDraw, ~] = drawAnimation(L, axBox);
hold on;
axSrc = gca;

tip = tipDraw(:);

% ---- 椭球（Tag=ELLIPSOID）----
draw_ellipsoid_wire_from_A(axSrc, tip, A, ellScale, colEll);

% ---- 标记点（会进入 base vector 导出）----
plot3(axSrc, pTarget(1),pTarget(2),pTarget(3), 'k*', 'MarkerSize',8, 'LineWidth',1.2);
plot3(axSrc, tip(1),tip(2),tip(3), 'ko', 'MarkerSize',4, 'LineWidth',1.0);

% copy to tiled axis
cla(axDst); hold(axDst,'on');
copyobj(allchild(axSrc), axDst);

axis(axDst,'equal');
set(axDst,'XLim',[-lim/2 lim/2],'YLim',[-lim/2 lim/2],'ZLim',[0 lim]);
view(axDst,[-120 40]);
camproj(axDst,'perspective');
box(axDst,'on');
xlabel(axDst,'x [mm]'); ylabel(axDst,'y [mm]'); zlabel(axDst,'z [mm]');
title(axDst, ttl);

close(figTmp);
end

function draw_ellipsoid_wire_from_A(ax, center, A, Scale, col)
% 透明渐变椭球（surface），col 支持 1x3 或 2x3（两端渐变色）

A = (A + A')/2;
[U,D] = eig(A);
lam = max(diag(D), 0);
r = Scale * sqrt(lam + 1e-12);   % 3x1 半轴长度
c = center(:);

% --- 渐变颜色端点 ---
if size(col,1) == 1
    c1 = col(:).'; c2 = col(:).';
else
    c1 = col(1,:);  c2 = col(2,:);
end

% --- 参数化球面网格 ---
Nu = 80; Nv = 40;
[uu,vv] = meshgrid(linspace(0,2*pi,Nu), linspace(-pi/2,pi/2,Nv));
sx = cos(vv).*cos(uu);
sy = cos(vv).*sin(uu);
sz = sin(vv);

S = [sx(:)'; sy(:)'; sz(:)'];          % 3 x (Nv*Nu)
P = c + U * (r(:) .* S);               % 3 x (Nv*Nu)

X = reshape(P(1,:), Nv, Nu);
Y = reshape(P(2,:), Nv, Nu);
Z = reshape(P(3,:), Nv, Nu);

% --- 渐变：用"局部z(=sz)"做插值（底->顶） ---
t = (sz + 1)/2;  % Nv x Nu, 0..1
C = zeros(Nv,Nu,3);
for k=1:3
    C(:,:,k) = c1(k).*(1-t) + c2(k).*t;
end

% ✅ 椭球对象打 Tag，后续导出只筛它
surf(ax, X, Y, Z, C, ...
    'FaceColor','interp', ...
    'EdgeColor','none', ...
    'FaceAlpha', 0.22, ...
    'Tag','ELLIPSOID');

lighting(ax,'gouraud');
camlight(ax,'headlight');
material(ax,'dull');
end

function axlen = ellipsoid_axes_from_A(A)
A=(A+A')/2;
lam = max(eig(A),0);
axlen = sort(sqrt(lam + 1e-12),'ascend');
end

%% ========================================================================
%% Convert (theta,phi,ds) -> 6 rod lengths (for drawAnimation)
%% ========================================================================
function L = L_from_theta_phi_ds_twoSeg(th1,ph1,ds1, th2,ph2,ds2)
D = 11;
alpha = [0; 2*pi/3; 4*pi/3];

% ✅ 用 "+" 且用 (phi - alpha) 的约定，保证 drawAnimation 反解出来的 phi = 你解析里的 phi
L1 = ds1 + D*th1*cos(ph1 - alpha);
L2 = ds2 + D*th2*cos(ph2 - alpha);

L1 = max(L1, 1e-6);
L2 = max(L2, 1e-6);
L  = [L1; L2];
end

function x = randu(rngv)
x = rngv(1) + (rngv(2)-rngv(1))*rand;
end

%% ========================================================================
%% 导出：base 矢量（不含椭球）
%% ========================================================================
function export_axis_base_vector(axSrc, outPdf, outEps)
% ✅ 直接从原 axSrc 导出（坐标系100%一致）
% 临时隐藏椭球(Tag=ELLIPSOID) -> exportgraphics(axSrc, vector) -> 恢复

fig = ancestor(axSrc,'figure');

% 找椭球
hEll = findall(axSrc, 'Tag','ELLIPSOID');

% 记录当前可见性（可能是 char，也可能是 cell）
vis0 = [];
if ~isempty(hEll)
    vis0 = get(hEll, 'Visible');
    set(hEll, 'Visible', 'off');
end

% 临时切换 renderer（导出矢量更稳定）
ren0 = fig.Renderer;
fig.Renderer = 'painters';

% 导出
exportgraphics(axSrc, outPdf, 'ContentType','vector');
exportgraphics(axSrc, outEps, 'ContentType','vector');

% 恢复 renderer
fig.Renderer = ren0;

% 恢复可见性
if ~isempty(hEll)
    % vis0 可能是 'on' / 'off' 或 cell array
    if iscell(vis0)
        for k = 1:numel(hEll)
            set(hEll(k), 'Visible', vis0{k});
        end
    else
        set(hEll, 'Visible', vis0);
    end
end

fprintf('Exported base vector (same axis): %s / %s\n', outPdf, outEps);
end

%% ========================================================================
%% 导出：椭球透明 PNG（仅椭球，背景透明）
%% ========================================================================
function export_ellipsoid_overlay_png(axSrc, outPng, dpi)
% ✅ 透明PNG(带alpha) + 颜色不被品红污染
% 原理：临时导出时把椭球设为不透明(FaceAlpha=1)得到正确RGB，
% 再用抠图得到覆盖mask，并把 mask * alphaWanted 写入 PNG alpha。

if nargin < 3, dpi = 600; end

% 尺寸对齐
posAx = getpixelposition(axSrc, true);
w = max(50, round(posAx(3)));
h = max(50, round(posAx(4)));

% 找椭球（从原轴读取"你想要的透明度"）
hEllSrc = findall(axSrc, 'Tag','ELLIPSOID');
alphaWanted = 1;
if ~isempty(hEllSrc)
    fa = get(hEllSrc(1), 'FaceAlpha');
    if isnumeric(fa), alphaWanted = fa; end   % 你这里通常是 0.22
end

% 1) 用品红背景导出临时PNG（椭球先画成不透明，避免颜色混合）
bg = [1 0 1];                  % 品红
tmpPng = [tempname '.png'];

figO = figure('Color', bg, 'Renderer','opengl');
set(figO,'Units','pixels','Position',[100 100 w h]);
set(figO,'InvertHardcopy','off');

axO = axes(figO, 'Units','normalized','Position',[0 0 1 1]);
hold(axO,'on');
apply_axis_view_and_limits(axO, axSrc);
axis(axO,'equal'); axis(axO,'off');
set(axO,'Color', bg);

% 只拷贝椭球
if ~isempty(hEllSrc)
    copyobj(hEllSrc, axO);
end

% 关键：临时导出时把椭球设为不透明（拿到正确RGB）
hEllO = findall(axO, 'Tag','ELLIPSOID');
if ~isempty(hEllO)
    set(hEllO, 'FaceAlpha', 1);
end

lighting(axO,'gouraud');
camlight(axO,'headlight');
material(axO,'dull');

exportgraphics(figO, tmpPng, 'Resolution', dpi);
close(figO);

% 2) 读回临时PNG，生成覆盖mask（aMask: 0..1）
rgb = imread(tmpPng);                 % uint8 HxWx3
rgbd = double(rgb)/255;
bg3  = reshape(bg,1,1,3);

d = sqrt(sum((rgbd - bg3).^2, 3));    % 到背景色距离

t0 = 0.02;   % 全透明阈值
t1 = 0.10;   % 全不透明阈值
aMask = (d - t0) / (t1 - t0);
aMask = max(0, min(1, aMask));

% 3) 去边缘"品红污染"（只会出现在抗锯齿边缘）
fg = zeros(size(rgbd));
den = max(aMask, 1e-6);
for c = 1:3
    fg(:,:,c) = (rgbd(:,:,c) - (1-aMask).*bg(c)) ./ den;
end
fg = max(0, min(1, fg));

outRGB   = uint8(round(255*fg));
outAlpha = uint8(round(255*(aMask * alphaWanted)));  % ✅ 这里把透明度写进PNG alpha

imwrite(outRGB, outPng, 'Alpha', outAlpha);

if exist(tmpPng,'file'), delete(tmpPng); end
fprintf('Exported transparent PNG (no color shift): %s\n', outPng);
end

function apply_axis_view_and_limits(axDst, axSrc)
% 把"对齐关键参数"从 axSrc 复制到 axDst（用于 Illustrator 对齐）
set(axDst,'XLim',axSrc.XLim,'YLim',axSrc.YLim,'ZLim',axSrc.ZLim);

% view + camproj
view(axDst, axSrc.View);
camproj(axDst,'perspective');

% camera 关键参数
axDst.CameraPosition  = axSrc.CameraPosition;
axDst.CameraTarget    = axSrc.CameraTarget;
axDst.CameraUpVector  = axSrc.CameraUpVector;
axDst.CameraViewAngle = axSrc.CameraViewAngle;
end