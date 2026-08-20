clear
clc
close all
tic


% % ======================================================
% 竖直平面心形轨迹：接近手绘这种形状
% 输出:
%   viaPoint = [x_tip; y_tip; z_tip]
% % ======================================================


%% ---------- 每段采样点 ----------
N1 = 70;
N2 = 55;
N3 = 40;
N4 = 32;
N5 = 32;
N6 = 40;
N7 = 55;
N8 = 70;

%% ======================================================
% 关键点（单位：mm）
% 在 X-Z 平面构造，Y=0
%% ======================================================

P0 = [  0;  90];   % 底部尖端（起点）
P1 = [ 30; 120];
P2 = [ 50; 162];
P3 = [ 26; 186];
P4 = [  0; 180];   % 顶部中间凹口：比上一版更高、更浅
P5 = [-26; 186];
P6 = [-50; 162];
P7 = [-30; 120];

%% ======================================================
% 8 段三次 Bezier
%% ======================================================

% P0 -> P1
seg1 = cubicBezier2D(P0, [  8;  96], [ 24; 110], P1, N1);

% P1 -> P2
seg2 = cubicBezier2D(P1, [ 42; 136], [ 56; 152], P2, N2);

% P2 -> P3
seg3 = cubicBezier2D(P2, [ 54; 176], [ 36; 188], P3, N3);

% P3 -> P4   右上到中间凹口（更平缓）
seg4 = cubicBezier2D(P3, [ 18; 186], [  8; 181], P4, N4);

% P4 -> P5   中间凹口到左上（对称）
seg5 = cubicBezier2D(P4, [ -8; 181], [-18; 186], P5, N5);

% P5 -> P6
seg6 = cubicBezier2D(P5, [-36; 188], [-54; 176], P6, N6);

% P6 -> P7
seg7 = cubicBezier2D(P6, [-56; 152], [-42; 136], P7, N7);

% P7 -> P0
seg8 = cubicBezier2D(P7, [-24; 110], [ -8;  96], P0, N8);

%% ======================================================
% 拼接闭合曲线
%% ======================================================
heart2D = [ ...
    seg1(:,1:end-1), ...
    seg2(:,1:end-1), ...
    seg3(:,1:end-1), ...
    seg4(:,1:end-1), ...
    seg5(:,1:end-1), ...
    seg6(:,1:end-1), ...
    seg7(:,1:end-1), ...
    seg8 ...
    ];

%% ======================================================
% 均匀重采样（更顺）
%% ======================================================
Nout = 320;
heart2D = resampleClosedCurve2D(heart2D, Nout);

%% ======================================================
% 再做一次轻微平滑，只让整体更顺
% 不要太强，否则底部尖端会被抹掉
%% ======================================================
heart2D = smoothClosedCurve2D(heart2D, 0.12, 3);

%% ======================================================
% 确保第一个点仍是底部尖端 [0;90]
%% ======================================================
[~, idx_min] = min(heart2D(2,:));
heart2D = heart2D(:, [idx_min:end, 1:idx_min-1]);

heart2D(1,:) = heart2D(1,:) - heart2D(1,1);
heart2D(2,:) = heart2D(2,:) - heart2D(2,1) + 90;

%% ======================================================
% 组装成 3D 轨迹：竖直平面，Y=0
%% ======================================================
x_tip = heart2D(1,:);
y_tip = zeros(size(x_tip));
z_tip = heart2D(2,:);

viaPoint = [x_tip; y_tip; z_tip];






save('viaPointData.mat', 'viaPoint');

%% =========================================================
%  2) 实验拟合数据（根据你图里的点做近似数字化）
%     你后面可直接替换成自己的精确实验数据
%% ==========================================================
fitData.L1_data      = [45 70 85 105 125 150];
fitData.theta1_deg   = [38 52 80 88 93 95];

fitData.L2_data      = [45 65 85 105 125 150];
fitData.theta2_deg   = [68 135 160 178 192 218];

fitData.Lsum_data    = [105 130 170 200 250 300];
fitData.thetaSum_deg = [95 150 178 196 205 225];

fitData.safety = 1.00;  % 一开始先用 1.00，后续可改成 0.95 更保守

%% =========================================================
%  3) 优化初始化
%% ==========================================================
Dgeom = 11;                      % 几何参数
ax    = 70;

L0    = 45 * ones(6,1);
Lprev = L0;

nPts = size(viaPoint, 2);

L        = zeros(6, nPts);
tip      = zeros(3, nPts);
fval     = zeros(1, nPts);
exitflag = zeros(1, nPts);

ds1_hist      = zeros(1, nPts);
ds2_hist      = zeros(1, nPts);
theta1_hist   = zeros(1, nPts);
theta2_hist   = zeros(1, nPts);
thetaSum_hist = zeros(1, nPts);
err_hist     = zeros(1, nPts);
dz_hist      = zeros(1, nPts);

theta1Max_hist   = zeros(1, nPts);
theta2Max_hist   = zeros(1, nPts);
thetaSumMax_hist = zeros(1, nPts);

viol1_hist = zeros(1, nPts);
viol2_hist = zeros(1, nPts);
viol3_hist = zeros(1, nPts);

tip_fk = zeros(3, nPts);


lb = 45 * ones(6,1);
ub = 150 * ones(6,1);

w1 = 10;     % 位置项
w2 = 0.1;    % 平滑项

options = optimoptions('fmincon', ...
    'Display', 'iter', ...
    'Algorithm', 'sqp', ...
    'MaxIterations', 5000, ...
    'MaxFunctionEvaluations', 20000, ...
    'ConstraintTolerance', 1e-6, ...
    'OptimalityTolerance', 1e-8);

%% =========================================================
%  4) 主优化
%     目标函数不变，只加长度-最大弯曲角耦合约束
%% ==========================================================
for i = 1:nPts

    task = viaPoint(:,i);

    % 当前优化目标函数
    fun = @(x) w1 * norm(task - fwk(x, Dgeom))^2 + ...
               w2 * norm(x - Lprev)^2;

    % 非线性长度-角度耦合约束
    nonlcon = @(x) lengthThetaCouplingConstraints(x, fitData, Dgeom);

    [xsol, fval(i), exitflag(i)] = fmincon(fun, Lprev, [], [], [], [], lb, ub, nonlcon, options);
    
    L(:,i)   = xsol;
    tip(:,i) = fwk(xsol, Dgeom);
    
    % 记录指标
    [ds1, ds2, th1_deg, th2_deg, thSum_deg, th1max_deg, th2max_deg, thSummax_deg] = ...
        evaluateCouplingMetrics(xsol, fitData, Dgeom);
    
    ds1_hist(i)      = ds1;
    ds2_hist(i)      = ds2;
    theta1_hist(i)   = th1_deg;
    theta2_hist(i)   = th2_deg;
    thetaSum_hist(i) = thSum_deg;
    
    % 记录误差
    err_hist(i) = norm(task - tip(:, i));
    
    theta1Max_hist(i)   = th1max_deg;
    theta2Max_hist(i)   = th2max_deg;
    thetaSumMax_hist(i) = thSummax_deg;
    
    viol1_hist(i) = th1_deg   - th1max_deg;
    viol2_hist(i) = th2_deg   - th2max_deg;
    viol3_hist(i) = thSum_deg - thSummax_deg;
    
    % warm start
    Lprev = xsol;
end

toc

%% =========================================================
%  5) 结果可视化
%% ==========================================================

% --- 目标轨迹 vs 优化后轨迹 ---
figure('Name','Desired vs Fitted trajectory');
plot3(viaPoint(1,:), viaPoint(2,:), viaPoint(3,:), 'k--', 'LineWidth', 1.5); hold on;
plot3(tip(1,:), tip(2,:), tip(3,:), 'r-', 'LineWidth', 1.5);
grid on; axis equal;
xlabel('x [mm]'); ylabel('y [mm]'); zlabel('z [mm]');
legend('Desired', 'Optimized tip', 'Location','best');
title('Desired vs Optimized Trajectory');
view(3);

% --- X-Z 平面更直观 ---
figure('Name','Desired vs Fitted in X-Z plane');
plot(viaPoint(1,:), viaPoint(3,:), 'k--', 'LineWidth', 1.5); hold on;
plot(tip(1,:), tip(3,:), 'r-', 'LineWidth', 1.5);
grid on; axis equal;
xlabel('x [mm]'); ylabel('z [mm]');
legend('Desired', 'Optimized tip', 'Location','best');
title('Desired vs Optimized (X-Z plane)');

% --- ds1, ds2 ---
figure('Name','Average segment lengths');
subplot(2,1,1);
plot(ds1_hist, 'b', 'LineWidth', 1.5); hold on;
yline(min(fitData.L1_data), '--k');
yline(max(fitData.L1_data), '--k');
grid on;
xlabel('Point index'); ylabel('ds1 [mm]');
title('Segment-1 average length');

subplot(2,1,2);
plot(ds2_hist, 'r', 'LineWidth', 1.5); hold on;
yline(min(fitData.L2_data), '--k');
yline(max(fitData.L2_data), '--k');
grid on;
xlabel('Point index'); ylabel('ds2 [mm]');
title('Segment-2 average length');

% --- 约束是否满足 ---
figure('Name','Length-angle coupling constraints');

subplot(3,1,1);
plot(theta1_hist, 'b', 'LineWidth', 1.5); hold on;
plot(theta1Max_hist, 'k--', 'LineWidth', 1.5);
xlabel('Waypoint'); ylabel('\theta_1 [deg]');
legend('\theta_1', '\theta_{1,max}(ds_1)', 'Location','best');
title('Constraint 1: \theta_1 \le \theta_{1,max}(ds_1)');

subplot(3,1,2);
plot(theta2_hist, 'r', 'LineWidth', 1.5); hold on;
plot(theta2Max_hist, 'k--', 'LineWidth', 1.5);
xlabel('Waypoint'); ylabel('\theta_2 [deg]');
legend('\theta_2', '\theta_{2,max}(ds_2)', 'Location','best');
title('Constraint 2: \theta_2 \le \theta_{2,max}(ds_2)');

subplot(3,1,3);
plot(thetaSum_hist, 'm', 'LineWidth', 1.5); hold on;
plot(thetaSumMax_hist, 'k--', 'LineWidth', 1.5);
xlabel('Waypoint'); ylabel('\theta_1+\theta_2 [deg]');
legend('\theta_1+\theta_2', '\theta_{\Sigma,max}(ds_1+ds_2)', 'Location','best');
title('Constraint 3: \theta_1+\theta_2 \le \theta_{\Sigma,max}(ds_1+ds_2)');

% --- 约束裕度（应 <= 0） ---
figure('Name','Constraint violation history');
plot(viol1_hist, 'LineWidth', 1.2); hold on;
plot(viol2_hist, 'LineWidth', 1.2);
plot(viol3_hist, 'LineWidth', 1.2);
yline(0, '--k');
grid on;
xlabel('Point index');
ylabel('Violation [deg]');
legend('c_1', 'c_2', 'c_3', 'Location','best');
title('Constraint violations (must be <= 0)');


% --- (e) 跟踪误差 ---
figure('Name','Tracking error');
plot(err_hist, 'LineWidth', 1.5);
ylim([0,1]);
xlabel('Waypoint');
ylabel('Tracking error [mm]');
title('Tracking error');


% --- (f) z目标与段长关系 ---
figure('Name','Target z and segment lengths');
yyaxis left
plot(viaPoint(3,:), 'k', 'LineWidth', 1.5);
ylabel('Target z [mm]');
yyaxis right
plot(ds1_hist, 'b--', 'LineWidth', 1.2); hold on;
plot(ds2_hist, 'r--', 'LineWidth', 1.2);
ylabel('Segment length [mm]');
xlabel('Waypoint');
legend('Target z', 'ds1', 'ds2', 'Location', 'best');
title('Relation between target z and segment lengths');

%% =========================================================
%  6) 可选动画（如果 drawAnimation 存在）
%% ==========================================================
if exist('drawAnimation','file') == 2
    gif_filename = 'animation.gif';

    figure('Name','Animation');
    for i = 1:size(L, 2)
        [~, tip_anim(:, i), ~] = drawAnimation(L(:, i), ax); %#ok<ASGLU>
        plot3(viaPoint(1,:), viaPoint(2,:), viaPoint(3,:), 'k--', 'LineWidth', 1.5);

        hold on;
        plot3(tip_anim(1, 1:i), tip_anim(2, 1:i), tip_anim(3, 1:i), 'r-', 'LineWidth', 1.5);
        hold off;

        frame = getframe(gcf);
        img = frame2im(frame);
        [img_indexed, cmap] = rgb2ind(img, 256);

        if i == 1
            imwrite(img_indexed, cmap, gif_filename, 'gif', 'LoopCount', inf, 'DelayTime', 0.1);
        else
            imwrite(img_indexed, cmap, gif_filename, 'gif', 'WriteMode', 'append', 'DelayTime', 0.1);
        end
    end

    exportgraphics(gcf, 'simulation.eps', 'ContentType', 'vector');
else
    warning('drawAnimation.m not found. Skip animation block.');
end

%% =========================================================
%  Local functions
%% ==========================================================

function viaPoint = buildVerticalHeartTrajectory(scale, N)
% 竖直心形：起点为最低点，并平移到 [0;0;90]

    if nargin < 1
        scale = 5;
    end
    if nargin < 2
        N = 200;
    end

    t = linspace(0, 2*pi, N);

    x_raw = scale * 12 .* sin(t).^3;
    z_raw = scale * (10*cos(t) - 5*cos(2*t) - 2*cos(3*t) - cos(4*t));

    % 找最低点（心尖）
    [~, idx_min] = min(z_raw);

    % 循环移位，让最低点成为第一个点
    x_raw = x_raw([idx_min:end, 1:idx_min-1]);
    z_raw = z_raw([idx_min:end, 1:idx_min-1]);

    % 平移：起点在 x=0, z=90
    x_raw = x_raw - x_raw(1);
    z_raw = z_raw - z_raw(1) + 90;

    y_raw = zeros(size(x_raw));

    viaPoint = [x_raw; y_raw; z_raw];
end

function p = fwk(L, D)
% 只返回末端位置

    L = L(:);

    ds1 = mean(L(1:3));
    ds2 = mean(L(4:6));

    sum1 = sum(L(1:3));
    sum2 = sum(L(4:6));

    term1 = sum(L(1:3).^2) - (L(1)*L(2) + L(2)*L(3) + L(3)*L(1));
    term2 = sum(L(4:6).^2) - (L(4)*L(5) + L(5)*L(6) + L(6)*L(4));
    term1 = max(0, term1);
    term2 = max(0, term2);

    k1 = 2*sqrt(term1) / (D*sum1);
    k2 = 2*sqrt(term2) / (D*sum2);
    k1 = max(k1, 1e-6);
    k2 = max(k2, 1e-6);

    phi1 = atan2( 3*(L(2)-L(3)), -sqrt(3)*(L(2)+L(3)-2*L(1)) );
    phi2 = atan2( 3*(L(5)-L(6)), -sqrt(3)*(L(5)+L(6)-2*L(4)) );

    th1 = k1 * ds1;
    th2 = k2 * ds2;

    p01 = [ (1/k1)*(1-cos(th1))*cos(phi1);
            (1/k1)*(1-cos(th1))*sin(phi1);
            (1/k1)*sin(th1) ];

    R01 = rotz_local(phi1) * roty_local(th1) * rotz_local(-phi1);

    p12 = [ (1/k2)*(1-cos(th2))*cos(phi2);
            (1/k2)*(1-cos(th2))*sin(phi2);
            (1/k2)*sin(th2) ];

    p = p01 + R01 * p12;
end

function [c, ceq] = lengthThetaCouplingConstraints(L, fitData, D)
% c(L) <= 0
%
% c1 = theta1 - theta1_max(ds1)
% c2 = theta2 - theta2_max(ds2)
% c3 = theta1+theta2 - thetaSum_max(ds1+ds2)

    [ds1, ds2, th1_deg, th2_deg] = segmentLengthAndAngle(L, D);

    thSum_deg = th1_deg + th2_deg;

    th1max_deg   = fitData.safety * pchip_clip(fitData.L1_data,   fitData.theta1_deg,   ds1);
    th2max_deg   = fitData.safety * pchip_clip(fitData.L2_data,   fitData.theta2_deg,   ds2);
    thSummax_deg = fitData.safety * pchip_clip(fitData.Lsum_data, fitData.thetaSum_deg, ds1 + ds2);

    c1 = th1_deg   - th1max_deg;
    c2 = th2_deg   - th2max_deg;
    c3 = thSum_deg - thSummax_deg;

    c = [c1; c2; c3];
    ceq = [];
end

function [ds1, ds2, th1_deg, th2_deg] = segmentLengthAndAngle(L, D)

    L = L(:);

    ds1 = mean(L(1:3));
    ds2 = mean(L(4:6));

    sum1 = sum(L(1:3));
    sum2 = sum(L(4:6));

    term1 = sum(L(1:3).^2) - (L(1)*L(2) + L(2)*L(3) + L(3)*L(1));
    term2 = sum(L(4:6).^2) - (L(4)*L(5) + L(5)*L(6) + L(6)*L(4));
    term1 = max(0, term1);
    term2 = max(0, term2);

    k1 = 2*sqrt(term1) / (D*sum1);
    k2 = 2*sqrt(term2) / (D*sum2);

    th1 = k1 * ds1;   % rad
    th2 = k2 * ds2;   % rad

    th1_deg = rad2deg(th1);
    th2_deg = rad2deg(th2);
end

function [ds1, ds2, th1_deg, th2_deg, thSum_deg, th1max_deg, th2max_deg, thSummax_deg] = ...
    evaluateCouplingMetrics(L, fitData, D)

    [ds1, ds2, th1_deg, th2_deg] = segmentLengthAndAngle(L, D);
    thSum_deg = th1_deg + th2_deg;

    th1max_deg   = fitData.safety * pchip_clip(fitData.L1_data,   fitData.theta1_deg,   ds1);
    th2max_deg   = fitData.safety * pchip_clip(fitData.L2_data,   fitData.theta2_deg,   ds2);
    thSummax_deg = fitData.safety * pchip_clip(fitData.Lsum_data, fitData.thetaSum_deg, ds1 + ds2);
end

function yq = pchip_clip(xd, yd, xq)
% 为了避免超出实验区间时外推过于激进，这里做clip后再pchip

    xq = min(max(xq, xd(1)), xd(end));
    yq = interp1(xd, yd, xq, 'pchip');
end

function R = rotz_local(a)
    ca = cos(a); sa = sin(a);
    R = [ca -sa 0;
         sa  ca 0;
         0   0  1];
end

function R = roty_local(a)
    ca = cos(a); sa = sin(a);
    R = [ ca 0 sa;
          0  1 0;
         -sa 0 ca];
end

function Pout = smooth_resample_closed_curve(Pin, Nout, alpha, nIter)
% 闭合曲线:
%   1) 去重复点
%   2) 周期平滑
%   3) 高密度插值
%   4) 按弧长均匀重采样

    if nargin < 3, alpha = 0.045; end
    if nargin < 4, nIter = 5; end

    P = Pin;

    % 去除连续重复点
    d = vecnorm(diff(P,1,2), 2, 1);
    keep = [true, d > 1e-10];
    P = P(:, keep);

    % 若首尾重复，删掉最后一个
    if norm(P(:,1) - P(:,end)) < 1e-10
        P = P(:,1:end-1);
    end

    % 保存原始起点
    pStart = P(:,1);

    % 周期平滑
    Q = P;
    for k = 1:nIter
        Q = (1 - 2*alpha) * Q ...
          + alpha * circshift(Q, [0,  1]) ...
          + alpha * circshift(Q, [0, -1]);
    end

    % 建立闭合弧长参数
    Dclose = diff([Q, Q(:,1)], 1, 2);
    ds = vecnorm(Dclose, 2, 1);
    L  = sum(ds);

    s = [0, cumsum(ds(1:end-1))];

    % 周期扩展
    M = size(Q,2);
    nWrap = min(30, M-1);
    idxPre  = M-nWrap+1 : M;
    idxPost = 1:nWrap;

    sExt = [s(idxPre)-L, s, s(idxPost)+L];
    xExt = [Q(1,idxPre), Q(1,:), Q(1,idxPost)];
    yExt = [Q(2,idxPre), Q(2,:), Q(2,idxPost)];
    zExt = [Q(3,idxPre), Q(3,:), Q(3,idxPost)];

    % 高密度采样
    Ndense = max(5000, 6*Nout);
    sdense = linspace(0, L, Ndense+1);
    sdense(end) = [];

    xd = interp1(sExt, xExt, sdense, 'pchip');
    yd = interp1(sExt, yExt, sdense, 'pchip');
    zd = interp1(sExt, zExt, sdense, 'pchip');

    Pd = [xd; yd; zd];

    % 再按真实弧长均匀重采样
    Dd = diff([Pd, Pd(:,1)], 1, 2);
    dsd = vecnorm(Dd, 2, 1);
    Ld  = sum(dsd);

    sd2 = [0, cumsum(dsd(1:end-1))];

    sq = linspace(0, Ld, Nout+1);
    sq(end) = [];

    xq = interp1(sd2, Pd(1,:), sq, 'linear');
    yq = interp1(sd2, Pd(2,:), sq, 'linear');
    zq = interp1(sd2, Pd(3,:), sq, 'linear');

    Pout = [xq; yq; zq];

    % 让第一点尽量回到原始起点附近
    distToStart = vecnorm(Pout - pStart, 2, 1);
    [~, i0] = min(distToStart);
    Pout = circshift(Pout, [0, 1-i0]);
end

function pts = cubicBezier2D(P0, P1, P2, P3, N)
    t = linspace(0,1,N);
    B0 = (1-t).^3;
    B1 = 3*(1-t).^2 .* t;
    B2 = 3*(1-t) .* t.^2;
    B3 = t.^3;

    pts = P0.*B0 + P1.*B1 + P2.*B2 + P3.*B3;
end

function pts_out = resampleClosedCurve2D(pts_in, Nout)
    % 去掉相邻重复点
    d = diff(pts_in, 1, 2);
    keep = [true, vecnorm(d,2,1) > 1e-9];
    pts = pts_in(:, keep);

    % 如果首尾几乎重合，删掉最后一个
    if norm(pts(:,end) - pts(:,1)) < 1e-9
        pts(:,end) = [];
    end

    % 闭合
    P = [pts, pts(:,1)];

    % 去掉零长度段
    ds = vecnorm(diff(P,1,2), 2, 1);
    keep_seg = ds > 1e-9;
    P = [P(:,1), P(:, find(keep_seg)+1)];

    if norm(P(:,end) - P(:,1)) > 1e-9
        P = [P, P(:,1)];
    end

    ds = vecnorm(diff(P,1,2), 2, 1);
    s = [0, cumsum(ds)];
    L = s(end);

    s_new = linspace(0, L, Nout+1);
    s_new(end) = [];

    x_new = interp1(s, P(1,:), [s_new, L], 'pchip');
    z_new = interp1(s, P(2,:), [s_new, L], 'pchip');

    pts_out = [x_new(1:end-1); z_new(1:end-1)];
end

function pts_out = smoothClosedCurve2D(pts_in, alpha, nIter)
    pts = pts_in;
    N = size(pts,2);

    for k = 1:nIter
        pts_new = pts;
        for i = 1:N
            im1 = mod(i-2, N) + 1;
            ip1 = mod(i,   N) + 1;
            pts_new(:,i) = pts(:,i) + alpha * (0.5*(pts(:,im1)+pts(:,ip1)) - pts(:,i));
        end
        pts = pts_new;
    end

    pts_out = pts;
end