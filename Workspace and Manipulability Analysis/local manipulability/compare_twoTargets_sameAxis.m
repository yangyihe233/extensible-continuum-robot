function compare_twoTargets_sameAxis()
clc; close all; rng(1);

%% ===================== Targets (EXT two positions) =====================
pTarget1 = [80; 20; 260];
pTarget2 = [80; 20; 140];
pTargets = [pTarget1, pTarget2];

%% ===================== IK ranges & settings =====================
theta1_deg_rng = [1, 90];
theta2_deg_rng = [1, 180];
phi_rng        = [-pi, pi];
ds_rng         = [45, 150];

N_IK_ext = 150000;
tolWarn  = 10;         % mm

%% ===================== Ellipsoid (velocity constraint) =====================
ellScale = 0.5;        % 你之前用的 0.5
ellAlpha = 0.22;       % 想让PNG里自带透明度就用0.22；想AI里再调就设1

thdotMax = deg2rad(40);   % rad/s
phdotMax = deg2rad(60);   % rad/s
dsdotMax = 50;            % mm/s
W_ext = diag(1./([thdotMax phdotMax dsdotMax thdotMax phdotMax dsdotMax].^2));

%% ===================== View / axis =====================
axBox = 160;
lim  = 320;

% 两个姿态颜色
col1 = [0.20 0.75 1.00];   % 蓝青
col2 = [0.20 0.75 1.00];   % 橙
colGrad{1} = [0.65*col1; min(col1+0.35,1)];
colGrad{2} = [0.65*col2; min(col2+0.35,1)];

%% ===================== 1) IK for both targets (EXT) =====================
cfg = repmat(struct('q',[],'tip',[],'L',[],'pTarget',[],'J',[],'A',[]), 1, 2);

for i = 1:2
    pT = pTargets(:,i);

    out = ik_random_ext(pT, N_IK_ext, theta1_deg_rng, theta2_deg_rng, phi_rng, ds_rng);
    out.pTarget = pT;

    % Jacobian + ellipsoid matrix A = J W^{-1} J^T
    J = jacobian_tip_ext_analytic(out.q);
    A = J * (W_ext \ eye(6)) * J.';  A = (A + A.')/2;

    cfg(i).q = out.q;
    cfg(i).tip = out.tip;
    cfg(i).L = out.L;
    cfg(i).pTarget = out.pTarget;
    cfg(i).J = J;
    cfg(i).A = A;

    err = norm(out.tip - pT);
    fprintf('Target #%d: [%.1f %.1f %.1f], tip=[%.1f %.1f %.1f], err=%.2f mm\n', ...
        i, pT(1),pT(2),pT(3), out.tip(1),out.tip(2),out.tip(3), err);
    if err > tolWarn
        warning('Target #%d IK not close (err=%.2f). Increase N_IK_ext or change target.', i, err);
    end
end

%% ===================== 2) Draw BOTH poses in ONE axis =====================
fig = figure('Color','w','Renderer','opengl');
ax  = axes(fig); hold(ax,'on'); box(ax,'on');
axis(ax,'equal');
set(ax,'XLim',[-lim/2 lim/2],'YLim',[-lim/2 lim/2],'ZLim',[0 lim]);
view(ax,[180 30]); % 180 30； -90 30； 180 90
camproj(ax,'perspective');
xlabel(ax,'x [mm]'); ylabel(ax,'y [mm]'); zlabel(ax,'z [mm]');
title(ax,'EXT: two targets (two poses) in the same frame + two ellipsoids');

% base 参考线
baseHalf = 35;
plot3(ax, [-baseHalf baseHalf], [0 0], [0 0], 'k-', 'LineWidth', 4);

for i = 1:2
    if i==1, col = col1; else, col = col2; end

    % (a) drawAnimation 画机器人并 copy 到主轴（返回"图上的 tip"）
    tipDraw = copy_drawAnimation_to_axis(ax, cfg(i).L, axBox);

    % (b) 椭球（中心用 tipDraw，保证对齐）
    tagName = sprintf('ELLIPSOID_%d', i);
    draw_ellipsoid_from_A(ax, tipDraw, cfg(i).A, ellScale, ellAlpha, colGrad{i}, tagName);

    % (c) 标记 target 和 tip
    plot3(ax, cfg(i).pTarget(1), cfg(i).pTarget(2), cfg(i).pTarget(3), ...
        'k*', 'MarkerSize', 9, 'LineWidth', 1.2);
    plot3(ax, tipDraw(1), tipDraw(2), tipDraw(3), ...
        'o', 'MarkerSize', 6, 'LineWidth', 1.2, 'Color', col);

end

% %% ===================== 3) Export (vector base + transparent PNG overlays) =====================
% export_axis_base_vector_sameAxis(ax, 'twoPose_EXT_base.pdf', 'twoPose_EXT_base.eps');
% 
% % 每个椭球单独导出透明PNG（颜色不变、带alpha）
% export_ellipsoid_overlay_png_by_tag(ax, 'ELLIPSOID_1', 'pose1_ellipsoid_overlay.png', 600);
% export_ellipsoid_overlay_png_by_tag(ax, 'ELLIPSOID_2', 'pose2_ellipsoid_overlay.png', 600);
% 
% disp('Exported: twoPose_EXT_base.pdf/.eps');
% disp('Exported: pose1_ellipsoid_overlay.png, pose2_ellipsoid_overlay.png');

end

%% ========================================================================
%% Helper: call drawAnimation in temp fig, then copy into target axis
%% ========================================================================
function tipDraw = copy_drawAnimation_to_axis(axDst, L, axBox)
figTmp = figure(520); clf(figTmp);
set(figTmp,'Color','w','Renderer','opengl');

[~, tipDraw, ~] = drawAnimation(L, axBox);
axSrc = gca;

% ✅ 只拷贝，不修改任何属性 -> 保持 drawAnimation 原本样式
copyobj(allchild(axSrc), axDst);

close(figTmp);
tipDraw = tipDraw(:);
end

%% ========================================================================
%% Draw ellipsoid surface (tagged)
%% ========================================================================
function draw_ellipsoid_from_A(ax, center, A, Scale, FaceAlpha, col, tagName)
A = (A + A')/2;
[U,D] = eig(A);
lam = max(diag(D), 0);
r = Scale * sqrt(lam + 1e-12);
c = center(:);

% gradient endpoints
if size(col,1)==1
    c1 = col; c2 = col;
else
    c1 = col(1,:); c2 = col(2,:);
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
    'FaceAlpha', FaceAlpha, ...
    'Tag', tagName);

lighting(ax,'gouraud');
camlight(ax,'headlight');
material(ax,'dull');
end

%% ========================================================================
%% Export base vector from SAME axis (hide all ellipsoids)
%% ========================================================================
function export_axis_base_vector_sameAxis(axSrc, outPdf, outEps)
fig = ancestor(axSrc,'figure');

% hide all ellipsoids (Tag starts with 'ELLIPSOID_')
hSurf = findall(axSrc,'Type','Surface');
hEll  = [];
for i=1:numel(hSurf)
    tg = get(hSurf(i),'Tag');
    if ischar(tg) && startsWith(tg,'ELLIPSOID_')
        hEll(end+1) = hSurf(i); %#ok<AGROW>
    end
end

vis0 = [];
if ~isempty(hEll)
    vis0 = get(hEll,'Visible');
    set(hEll,'Visible','off');
end

ren0 = fig.Renderer;
fig.Renderer = 'painters';

exportgraphics(axSrc, outPdf, 'ContentType','vector');
exportgraphics(axSrc, outEps, 'ContentType','vector');

fig.Renderer = ren0;

% restore visibility
if ~isempty(hEll)
    if iscell(vis0)
        for k=1:numel(hEll), set(hEll(k),'Visible',vis0{k}); end
    else
        set(hEll,'Visible',vis0);
    end
end

fprintf('Exported base vector: %s / %s\n', outPdf, outEps);
end

%% ========================================================================
%% Export ONE ellipsoid (by tag) as transparent PNG with correct color
%% (no color shift): render opaque on magenta -> build alpha -> decontaminate
%% ========================================================================
function export_ellipsoid_overlay_png_by_tag(axSrc, tagName, outPng, dpi)
if nargin < 4, dpi = 600; end

posAx = getpixelposition(axSrc, true);
w = max(50, round(posAx(3)));
h = max(50, round(posAx(4)));

hEllSrc = findall(axSrc, 'Tag', tagName);
if isempty(hEllSrc)
    warning('No surface found with Tag=%s', tagName);
    return;
end

% read intended alpha from original
alphaWanted = get(hEllSrc(1),'FaceAlpha');
if ~isnumeric(alphaWanted), alphaWanted = 0.22; end

bg = [1 0 1]; % magenta
tmpPng = [tempname '.png'];

% --- temp render (opaque) ---
figO = figure('Color', bg, 'Renderer','opengl');
set(figO,'Units','pixels','Position',[100 100 w h]);
set(figO,'InvertHardcopy','off');

axO = axes(figO, 'Units','normalized','Position',[0 0 1 1]);
hold(axO,'on');
apply_axis_view_and_limits(axO, axSrc);
axis(axO,'equal'); axis(axO,'off');
set(axO,'Color', bg);

copyobj(hEllSrc, axO);
hEllO = findall(axO, 'Tag', tagName);
set(hEllO,'FaceAlpha',1); % key: keep RGB clean

lighting(axO,'gouraud');
camlight(axO,'headlight');
material(axO,'dull');

exportgraphics(figO, tmpPng, 'Resolution', dpi);
close(figO);

% --- build mask + decontaminate ---
rgb = imread(tmpPng);
rgbd = double(rgb)/255;
bg3 = reshape(bg,1,1,3);

d = sqrt(sum((rgbd - bg3).^2, 3));
t0 = 0.02; t1 = 0.10;
aMask = (d - t0) / (t1 - t0);
aMask = max(0, min(1, aMask));

fg = zeros(size(rgbd));
den = max(aMask, 1e-6);
for c = 1:3
    fg(:,:,c) = (rgbd(:,:,c) - (1-aMask).*bg(c)) ./ den;
end
fg = max(0, min(1, fg));

outRGB   = uint8(round(255*fg));
outAlpha = uint8(round(255*(aMask * alphaWanted)));  % PNG自带透明度

imwrite(outRGB, outPng, 'Alpha', outAlpha);

if exist(tmpPng,'file'), delete(tmpPng); end
fprintf('Exported transparent PNG: %s\n', outPng);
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

%% ========================================================================
%% IK (random search) - EXT
%% ========================================================================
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
%% Analytic Jacobian (EXT): q=[th1 ph1 ds1 th2 ph2 ds2]^T
%% ========================================================================
function J = jacobian_tip_ext_analytic(q)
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
%% FK (EXT)
%% ========================================================================
function tip = tip_twoSeg_from_q_ext(q)
th1=q(1); ph1=q(2); ds1=q(3);
th2=q(4); ph2=q(5); ds2=q(6);
p1 = seg_p(th1,ph1,ds1);
p2 = seg_p(th2,ph2,ds2);
R1 = Rz(ph1)*Ry(th1)*Rz(-ph1);
tip = p1 + R1*p2;
end

%% ========================================================================
%% Single segment p and analytic partials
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

function x = randu(rngv)
x = rngv(1) + (rngv(2)-rngv(1))*rand;
end