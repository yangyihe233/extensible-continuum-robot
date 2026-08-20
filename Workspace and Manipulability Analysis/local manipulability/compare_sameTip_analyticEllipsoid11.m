function compare_sameTip_analyticEllipsoid11()
clc; close all; rng(1);

%% ===================== USER INPUT =====================
% 单点可视化目标（doScan=false 时才用）
pTarget = [80; 20; 140];   % mm

theta1_deg_rng = [1, 90];
theta2_deg_rng = [1, 180];
phi_rng        = [-pi, pi];

ds_rng = [45, 150];
ds_fix = 150;

% IK 随机搜索次数（单点可视化）
N_IK_fix = 100000;
N_IK_ext = 150000;

tolWarn = 1;      % mm

% 椭球显示 scale
ellScale = 0.5;

% drawAnimation 参数与坐标系显示
axBox = 160;
lim  = 320;

% 颜色（两端渐变色）
colExt = [0.5765 0.4392 0.8588;
          0.20   0.75   1.00];

colFix = [0.95   0.45   0.20;
          1.00   0.90   0.20];

% 速度上限（决定椭球大小；要体现伸缩优势：dsdotMax别太小）
thdotMax = deg2rad(40);   % rad/s
phdotMax = deg2rad(60);   % rad/s
dsdotMax = 60;            % mm/s

W_fix = diag(1./([thdotMax phdotMax thdotMax phdotMax].^2));
W_ext = diag(1./([thdotMax phdotMax dsdotMax thdotMax phdotMax dsdotMax].^2));

%% ===================== SCAN z and export CSV =====================
doScan = true;              % ✅ true: 扫描 z 并输出 fix.csv/ext.csv；false: 单点画图对比
z_list = 140:5:260;         % ✅ 140,145,...,260
xy     = [80; 20];          % ✅ 固定 x=80,y=20

% 扫描用 IK 次数
N_IK_fix_scan = N_IK_fix;
N_IK_ext_scan = N_IK_ext;

if doScan
    scan_z_to_csv(xy, z_list, ...
        N_IK_fix_scan, N_IK_ext_scan, tolWarn, ...
        theta1_deg_rng, theta2_deg_rng, phi_rng, ...
        ds_fix, ds_rng, ...
        W_fix, W_ext);
    return; % ✅ 扫描完直接结束
end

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

%% ===================== 3) Visualize: left FIX, right EXT =====================
fig = figure('Color','w','Renderer','opengl');
tl = tiledlayout(1,2,'Padding','compact','TileSpacing','compact');

axL = nexttile(tl,1);
render_one_panel(axL, fix.L, axBox, lim, fix.tip, pTarget, Afix, ellScale, colFix, 'FIX (q=[\theta,\phi]x2, ds=150)');

axR = nexttile(tl,2);
render_one_panel(axR, ext.L, axBox, lim, ext.tip, pTarget, Aext, ellScale, colExt, 'EXT (q=[\theta,\phi,ds]x2)');

linkprop([axL,axR], {'CameraPosition','CameraTarget','CameraUpVector','CameraViewAngle'});

% %% ===================== 4) Export: vector base + transparent PNG ellipsoid =====================
% export_axis_base_vector(axL, 'FIX_base.pdf', 'FIX_base.eps');
% export_axis_base_vector(axR, 'EXT_base.pdf', 'EXT_base.eps');
% 
% export_ellipsoid_overlay_png(axL, 'FIX_ellipsoid_overlay.png', 1000);
% export_ellipsoid_overlay_png(axR, 'EXT_ellipsoid_overlay.png', 1000);
% 
% disp('Exported: FIX_base.pdf/.eps + FIX_ellipsoid_overlay.png');
% disp('Exported: EXT_base.pdf/.eps + EXT_ellipsoid_overlay.png');

end

%% ========================================================================
%% SCAN helper: z=140:5:260 -> save fix.csv & ext.csv
%% ========================================================================
function scan_z_to_csv(xy, z_list, ...
    N_IK_fix, N_IK_ext, tolWarn, ...
    theta1_deg_rng, theta2_deg_rng, phi_rng, ...
    ds_fix, ds_rng, ...
    W_fix, W_ext)

n = numel(z_list);

lamFixAll = nan(n,3);
lamExtAll = nan(n,3);
errFixAll = nan(n,1);
errExtAll = nan(n,1);

x = xy(1); y = xy(2);

for i = 1:n
    z = z_list(i);
    pTarget = [x; y; z];

    % ---------------- FIX ----------------
    fix = ik_random_fix(pTarget, N_IK_fix, theta1_deg_rng, theta2_deg_rng, phi_rng, ds_fix);
    Jfix = jacobian_tip_fix_analytic(fix.q, ds_fix);
    Afix = Jfix * (W_fix \ eye(4)) * Jfix.';  Afix = (Afix + Afix.')/2;

    lamFix = sort(sqrt(max(eig(Afix),0) + 1e-12), 'descend');   % lambda1<=lambda2<=lambda3
    lamFixAll(i,:) = lamFix(:).';
    errFixAll(i)   = norm(fix.tip - pTarget);

    if errFixAll(i) > tolWarn
        warning('FIX: z=%.1f err=%.2f mm (increase N_IK_fix or change target)', z, errFixAll(i));
    end

    % ---------------- EXT ----------------
    ext = ik_random_ext(pTarget, N_IK_ext, theta1_deg_rng, theta2_deg_rng, phi_rng, ds_rng);
    Jext = jacobian_tip_ext_analytic(ext.q);
    Aext = Jext * (W_ext \ eye(6)) * Jext.';  Aext = (Aext + Aext.')/2;

    lamExt = sort(sqrt(max(eig(Aext),0) + 1e-12), 'descend');
    lamExtAll(i,:) = lamExt(:).';
    errExtAll(i)   = norm(ext.tip - pTarget);

    if errExtAll(i) > tolWarn
        warning('EXT: z=%.1f err=%.2f mm (increase N_IK_ext or change target)', z, errExtAll(i));
    end

    fprintf('z=%5.1f | FIX err=%.2f | EXT err=%.2f\n', z, errFixAll(i), errExtAll(i));
end

Tfix = table( ...
    repmat(x,n,1), repmat(y,n,1), z_list(:), ...
    lamFixAll(:,1), lamFixAll(:,2), lamFixAll(:,3), ...
    errFixAll, ...
    'VariableNames', {'x','y','z','lambda1','lambda2','lambda3','error'});

Text = table( ...
    repmat(x,n,1), repmat(y,n,1), z_list(:), ...
    lamExtAll(:,1), lamExtAll(:,2), lamExtAll(:,3), ...
    errExtAll, ...
    'VariableNames', {'x','y','z','lambda1','lambda2','lambda3','error'});

writetable(Tfix, 'fix.csv');
writetable(Text, 'ext.csv');

disp('Saved: fix.csv');
disp('Saved: ext.csv');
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
    
    q   = [th1; ph1; th2; ph2];
    tip = tip_twoSeg_from_q_fix(q, ds_fix);

    err = norm(tip - pTarget);
    if err < bestErr
        bestErr = err;
        out.q   = q;
        out.tip = tip;
        out.L   = L_from_theta_phi_ds_twoSeg(th1,ph1,ds_fix, th2,ph2,ds_fix);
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

    q   = [th1; ph1; ds1; th2; ph2; ds2];
    tip = tip_twoSeg_from_q_ext(q);

    err = norm(tip - pTarget);
    if err < bestErr
        bestErr = err;
        out.q   = q;
        out.tip = tip;
        out.L   = L_from_theta_phi_ds_twoSeg(th1,ph1,ds1, th2,ph2,ds2);
    end
end
end

function x = randu(rngv)
x = rngv(1) + (rngv(2)-rngv(1))*rand;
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
a = 1 - cos(th);
b = sin(th);
f = ds / max(th,1e-12);
p = f * [a*cos(ph); a*sin(ph); b];
end

function dp = seg_dp_dds(th, ph, ds)
a = 1 - cos(th);
b = sin(th);
dp = (1 / max(th,1e-12)) * [a*cos(ph); a*sin(ph); b];
end

function dp = seg_dp_dph(th, ph, ds)
a = 1 - cos(th);
f = ds / max(th,1e-12);
dp = f * [-a*sin(ph); a*cos(ph); 0];
end

function dp = seg_dp_dth(th, ph, ds)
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

[~, tipDraw, ~] = drawAnimation(L, axBox);
hold on;
axSrc = gca;

tip = tipDraw(:);

draw_ellipsoid_wire_from_A(axSrc, tip, A, ellScale, colEll);

plot3(axSrc, pTarget(1),pTarget(2),pTarget(3), 'k*', 'MarkerSize',8, 'LineWidth',1.2);
plot3(axSrc, tip(1),tip(2),tip(3), 'ko', 'MarkerSize',4, 'LineWidth',1.0);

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
A = (A + A')/2;
[U,D] = eig(A);
lam = max(diag(D), 0);
r = Scale * sqrt(lam + 1e-12);
c = center(:);

if size(col,1) == 1
    c1 = col(:).'; c2 = col(:).';
else
    c1 = col(1,:);  c2 = col(2,:);
end

Nu = 80; Nv = 40;
[uu,vv] = meshgrid(linspace(0,2*pi,Nu), linspace(-pi/2,pi/2,Nv));
sx = cos(vv).*cos(uu);
sy = cos(vv).*sin(uu);
sz = sin(vv);

S = [sx(:)'; sy(:)'; sz(:)'];
P = c + U * (r(:) .* S);

X = reshape(P(1,:), Nv, Nu);
Y = reshape(P(2,:), Nv, Nu);
Z = reshape(P(3,:), Nv, Nu);

t = (sz + 1)/2;
C = zeros(Nv,Nu,3);
for k=1:3
    C(:,:,k) = c1(k).*(1-t) + c2(k).*t;
end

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

L1 = ds1 + D*th1*cos(ph1 - alpha);
L2 = ds2 + D*th2*cos(ph2 - alpha);

L1 = max(L1, 1e-6);
L2 = max(L2, 1e-6);
L  = [L1; L2];
end

%% ========================================================================
%% Export: base vector (hide ellipsoid) - same axis
%% ========================================================================
function export_axis_base_vector(axSrc, outPdf, outEps)
fig = ancestor(axSrc,'figure');

hEll = findall(axSrc, 'Tag','ELLIPSOID');

vis0 = [];
if ~isempty(hEll)
    vis0 = get(hEll, 'Visible');
    set(hEll, 'Visible', 'off');
end

ren0 = fig.Renderer;
fig.Renderer = 'painters';

exportgraphics(axSrc, outPdf, 'ContentType','vector');
exportgraphics(axSrc, outEps, 'ContentType','vector');

fig.Renderer = ren0;

if ~isempty(hEll)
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
%% Export: ellipsoid only -> transparent PNG with correct color (no shift)
%% ========================================================================
function export_ellipsoid_overlay_png(axSrc, outPng, dpi)
if nargin < 3, dpi = 600; end

posAx = getpixelposition(axSrc, true);
w = max(50, round(posAx(3)));
h = max(50, round(posAx(4)));

hEllSrc = findall(axSrc, 'Tag','ELLIPSOID');
alphaWanted = 1;
if ~isempty(hEllSrc)
    fa = get(hEllSrc(1), 'FaceAlpha');
    if isnumeric(fa), alphaWanted = fa; end
end

bg = [1 0 1];
tmpPng = [tempname '.png'];

figO = figure('Color', bg, 'Renderer','opengl');
set(figO,'Units','pixels','Position',[100 100 w h]);
set(figO,'InvertHardcopy','off');

axO = axes(figO, 'Units','normalized','Position',[0 0 1 1]);
hold(axO,'on');
apply_axis_view_and_limits(axO, axSrc);
axis(axO,'equal'); axis(axO,'off');
set(axO,'Color', bg);

if ~isempty(hEllSrc)
    copyobj(hEllSrc, axO);
end

hEllO = findall(axO, 'Tag','ELLIPSOID');
if ~isempty(hEllO)
    set(hEllO, 'FaceAlpha', 1); % 关键：保证RGB不被背景混色
end

lighting(axO,'gouraud');
camlight(axO,'headlight');
material(axO,'dull');

exportgraphics(figO, tmpPng, 'Resolution', dpi);
close(figO);

rgb  = imread(tmpPng);
rgbd = double(rgb)/255;
bg3  = reshape(bg,1,1,3);

d = sqrt(sum((rgbd - bg3).^2, 3));
t0 = 0.02; t1 = 0.10;
aMask = (d - t0) / (t1 - t0);
aMask = max(0, min(1, aMask));

fg  = zeros(size(rgbd));
den = max(aMask, 1e-6);
for c = 1:3
    fg(:,:,c) = (rgbd(:,:,c) - (1-aMask).*bg(c)) ./ den;
end
fg = max(0, min(1, fg));

outRGB   = uint8(round(255*fg));
outAlpha = uint8(round(255*(aMask * alphaWanted)));

imwrite(outRGB, outPng, 'Alpha', outAlpha);

if exist(tmpPng,'file'), delete(tmpPng); end
fprintf('Exported transparent PNG (no color shift): %s\n', outPng);
end

function apply_axis_view_and_limits(axDst, axSrc)
set(axDst,'XLim',axSrc.XLim,'YLim',axSrc.YLim,'ZLim',axSrc.ZLim);
view(axDst, axSrc.View);
camproj(axDst,'perspective');
axDst.CameraPosition  = axSrc.CameraPosition;
axDst.CameraTarget    = axSrc.CameraTarget;
axDst.CameraUpVector  = axSrc.CameraUpVector;
axDst.CameraViewAngle = axSrc.CameraViewAngle;
end