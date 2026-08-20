clear
clc
close all
tic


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

%% =========================
%  拟合角度数据
% ==========================
fitData.L1_data      = [45 70 85 105 125 150];
fitData.theta1_deg   = [38 52 80 88 93 95];

fitData.L2_data      = [45 65 85 105 125 150];
fitData.theta2_deg   = [68 135 160 178 192 218];

fitData.Lsum_data    = [105 130 170 200 250 300];
fitData.thetaSum_deg = [95 150 178 196 205 225];

fitData.safety = 1.00;   % 后续你也可以改成 0.95



% 可视化目标轨迹（先检查一下轨迹本身）
figure('Name','Desired trajectory');
plot3(viaPoint(1,:), viaPoint(2,:), viaPoint(3,:), 'k--', 'LineWidth', 1.5);
grid on; axis equal;
xlabel('x [mm]'); ylabel('y [mm]'); zlabel('z [mm]');
title('Desired trajectory');
view(3);

figure('Name','Desired trajectory in X-Z plane');
plot(viaPoint(1,:), viaPoint(3,:), 'k-', 'LineWidth', 1.5);
grid on; axis equal;
xlabel('x [mm]'); ylabel('z [mm]');
title('Desired trajectory (X-Z plane)');

%% =========================
%  2) 优化初始化
% ==========================
ax = 70;
Dgeom = 11;

L0     = [45; 45; 45; 45; 45; 45];
L_prev = L0;

nPts = size(viaPoint, 2);

L        = zeros(6, nPts);
fval     = zeros(1, nPts);
exitflag = zeros(1, nPts);

ds1_hist     = zeros(1, nPts);
ds2_hist     = zeros(1, nPts);
ds_total_hist= zeros(1, nPts);
err_hist     = zeros(1, nPts);
dz_hist      = zeros(1, nPts);

theta1_hist      = zeros(1, nPts);
theta2_hist      = zeros(1, nPts);
thetaSum_hist    = zeros(1, nPts);

theta1Max_hist   = zeros(1, nPts);
theta2Max_hist   = zeros(1, nPts);
thetaSumMax_hist = zeros(1, nPts);

viol1_hist = zeros(1, nPts);
viol2_hist = zeros(1, nPts);
viol3_hist = zeros(1, nPts);

Jpos_hist    = zeros(1, nPts);
Jsmooth_hist = zeros(1, nPts);
Jlen_hist    = zeros(1, nPts);
Jdir_hist    = zeros(1, nPts);

tip_fk = zeros(3, nPts);

% 是否使用非线性约束
useNonlcon = (exist('phaseAngleConstraints','file') == 2) || ...
             (exist('phaseAngleConstraints','builtin') == 5);

if useNonlcon
    nonlcon = @(x) phaseAngleConstraints(x);
else
    nonlcon = [];
    warning('phaseAngleConstraints not found. Nonlinear constraint is disabled.');
end

% 优化选项
options = optimoptions('fmincon', ...
    'Display', 'iter', ...
    'Algorithm', 'sqp', ...
    'MaxIterations', 5000, ...
    'MaxFunctionEvaluations', 20000, ...
    'ConstraintTolerance', 1e-6, ...
    'OptimalityTolerance', 1e-8);

%% =========================
%  3) 主优化循环
% ==========================
for i = 1:nPts

    task = viaPoint(:, i);

    if i > 1
        dz_hist(i) = viaPoint(3,i) - viaPoint(3,i-1);
    else
        dz_hist(i) = 0;
    end

    % -------- 权重设置 --------
    % 上升/平移：允许长度增长
    % 下降：更强烈鼓励缩短长度，且更重地惩罚继续变长
    w.wp = 10;      % 位置项

    if dz_hist(i) < 0
        % 下降阶段
        w.ws = 0.05;    % 平滑项稍微减弱
        w.wl = 0.20;    % 更强的"总长度回缩"偏好
        w.wd = 0.30;    % 对继续变长进行额外惩罚
    else
        % 上升/平移阶段
        w.ws = 0.10;
        w.wl = 0.01;
        w.wd = 0.00;
    end

    % 当前步目标函数
    fun = @(x) objectiveWithShrink(x, task, L_prev, w);

    % 边界
    A  = [];
    b  = [];
    lb = 45 * ones(6,1);
    ub = 150 * ones(6,1);

    % 调用 fmincon
    [x_sol, fval(i), exitflag(i)] = fmincon(fun, L_prev, A, b, [], [], lb, ub, nonlcon, options);

       % 保存结果
    L(:, i) = x_sol;

    % 记录前向运动学结果
    tip_fk(:, i) = fwk(x_sol);

    % 记录长度
    ds1_hist(i)      = mean(x_sol(1:3));
    ds2_hist(i)      = mean(x_sol(4:6));
    ds_total_hist(i) = ds1_hist(i) + ds2_hist(i);

    % 计算 theta1 / theta2 / thetaSum 及其拟合上限
    [ds1, ds2, th1_deg, th2_deg, thSum_deg, th1max_deg, th2max_deg, thSummax_deg] = ...
        evaluateCouplingMetrics(x_sol, fitData, Dgeom);

    theta1_hist(i)   = th1_deg;
    theta2_hist(i)   = th2_deg;
    thetaSum_hist(i) = thSum_deg;

    theta1Max_hist(i)   = th1max_deg;
    theta2Max_hist(i)   = th2max_deg;
    thetaSumMax_hist(i) = thSummax_deg;

    viol1_hist(i) = th1_deg   - th1max_deg;
    viol2_hist(i) = th2_deg   - th2max_deg;
    viol3_hist(i) = thSum_deg - thSummax_deg;

    % 记录误差
    err_hist(i) = norm(task - tip_fk(:, i));

    % 记录各目标函数分量（用于分析）
    [Jpos_hist(i), Jsmooth_hist(i), Jlen_hist(i), Jdir_hist(i)] = ...
        objectiveTerms(x_sol, task, L_prev, w);

    % 最后再更新 warm start
    L_prev = x_sol;

end

toc

%% =========================
%  4) q 计算与打印
% ==========================
q = zeros(6, size(L, 2));

fprintf('\nAll lengths for the trajectory:\n');
for i = 1:size(L, 2)

    q_11 = L(1,i) - 45;
    q_12 = L(2,i) - 45;
    q_13 = L(3,i) - 45;

    q_14 = (L(1,i) + L(3,i)) / 2 - 45;
    q_15 = (L(1,i) + L(2,i)) / 2 - 45;
    q_16 = (L(2,i) + L(3,i)) / 2 - 45;

    q_24 = L(4,i) - 45;
    q_25 = L(5,i) - 45;
    q_26 = L(6,i) - 45;

    q_1 = q_11;
    q_2 = q_12;
    q_3 = q_13;
    q_4 = q_14 + q_24;
    q_5 = q_15 + q_25;
    q_6 = q_16 + q_26;

    q(:,i) = [q_1; q_2; q_3; q_4; q_5; q_6];

    fprintf('Point %d:\n', i);
    for j = 1:6
        fprintf('  L%d = %.6f mm\n', j, L(j, i));
    end
    fprintf('  ds1 = %.6f mm\n', ds1_hist(i));
    fprintf('  ds2 = %.6f mm\n', ds2_hist(i));
    fprintf('  total length = %.6f mm\n', ds_total_hist(i));

    for n = 1:6
        fprintf('  q%d = %.6f mm\n', n, q(n, i));
    end
end

%% =========================================================
%  5) 结果可视化
%  画图逻辑与 opt.m / opt_cl.m 保持一致：
%  1) 两段平均长度
%  2) 长度-最大弯曲角耦合关系
%  3) 约束裕度
%  4) 跟踪误差
%  5) 目标高度与段长关系
%  6) drawAnimation 动画，并叠加目标轨迹和实际末端轨迹
%% ==========================================================

% 是否显示额外诊断图。默认关闭，使主要图形与参考文件保持一致。
showExtraDiagnostics = false;

%% ---------- (a) 两段平均长度 ----------
figure('Name','Average segment lengths','Color','w');

subplot(2,1,1);
plot(ds1_hist, 'b', 'LineWidth', 1.5); hold on;
yline(min(fitData.L1_data), '--k', 'LineWidth', 1.0);
yline(max(fitData.L1_data), '--k', 'LineWidth', 1.0);
grid on;
xlabel('Point index');
ylabel('ds_1 [mm]');
title('Segment-1 average length');

subplot(2,1,2);
plot(ds2_hist, 'r', 'LineWidth', 1.5); hold on;
yline(min(fitData.L2_data), '--k', 'LineWidth', 1.0);
yline(max(fitData.L2_data), '--k', 'LineWidth', 1.0);
grid on;
xlabel('Point index');
ylabel('ds_2 [mm]');
title('Segment-2 average length');

%% ---------- (b) 长度-角度耦合约束 ----------
figure('Name','Length-angle coupling constraints','Color','w');

subplot(3,1,1);
plot(theta1_hist, 'b', 'LineWidth', 1.5); hold on;
plot(theta1Max_hist, 'k--', 'LineWidth', 1.5);
grid on;
xlabel('Waypoint');
ylabel('\theta_1 [deg]');
legend('\theta_1', '\theta_{1,max}(ds_1)', 'Location','best');
title('Constraint 1: \theta_1 \leq \theta_{1,max}(ds_1)');

subplot(3,1,2);
plot(theta2_hist, 'r', 'LineWidth', 1.5); hold on;
plot(theta2Max_hist, 'k--', 'LineWidth', 1.5);
grid on;
xlabel('Waypoint');
ylabel('\theta_2 [deg]');
legend('\theta_2', '\theta_{2,max}(ds_2)', 'Location','best');
title('Constraint 2: \theta_2 \leq \theta_{2,max}(ds_2)');

subplot(3,1,3);
plot(thetaSum_hist, 'm', 'LineWidth', 1.5); hold on;
plot(thetaSumMax_hist, 'k--', 'LineWidth', 1.5);
grid on;
xlabel('Waypoint');
ylabel('\theta_1+\theta_2 [deg]');
legend('\theta_1+\theta_2', ...
       '\theta_{\Sigma,max}(ds_1+ds_2)', ...
       'Location','best');
title('Constraint 3: \theta_1+\theta_2 \leq \theta_{\Sigma,max}(ds_1+ds_2)');

%% ---------- (c) 约束裕度：应当小于或等于 0 ----------
figure('Name','Constraint violation history','Color','w');
plot(viol1_hist, 'LineWidth', 1.2); hold on;
plot(viol2_hist, 'LineWidth', 1.2);
plot(viol3_hist, 'LineWidth', 1.2);
yline(0, '--k', 'LineWidth', 1.0);
grid on;
xlabel('Point index');
ylabel('Violation [deg]');
legend('c_1', 'c_2', 'c_3', 'Location','best');
title('Constraint violations (must be \leq 0)');

%% ---------- (d) 跟踪误差 ----------
figure('Name','Tracking error','Color','w');
plot(err_hist, 'LineWidth', 1.5);
grid on;
xlabel('Waypoint');
ylabel('Tracking error [mm]');
title('Tracking error');

% 不强制写死 ylim，防止误差超过固定范围时曲线被截断。
if all(isfinite(err_hist)) && ~isempty(err_hist)
    errMax = max(err_hist);
    if errMax <= 1
        ylim([0, 1]);
    elseif errMax <= 5
        ylim([0, 5]);
    end
end

%% ---------- (e) 目标 z 与两段长度 ----------
figure('Name','Target z and segment lengths','Color','w');

yyaxis left
plot(viaPoint(3,:), 'k', 'LineWidth', 1.5);
ylabel('Target z [mm]');

yyaxis right
plot(ds1_hist, 'b--', 'LineWidth', 1.2); hold on;
plot(ds2_hist, 'r--', 'LineWidth', 1.2);
ylabel('Segment length [mm]');

xlabel('Waypoint');
grid on;
legend('Target z', 'ds_1', 'ds_2', 'Location','best');
title('Relation between target z and segment lengths');

%% ---------- 可选额外诊断图 ----------
if showExtraDiagnostics

    % 目标轨迹与正运动学末端轨迹
    figure('Name','Desired vs FK tip trajectory','Color','w');
    plot3(viaPoint(1,:), viaPoint(2,:), viaPoint(3,:), ...
          'k--', 'LineWidth', 1.5); hold on;
    plot3(tip_fk(1,:), tip_fk(2,:), tip_fk(3,:), ...
          'r-', 'LineWidth', 1.5);
    grid on; axis equal;
    xlabel('x [mm]');
    ylabel('y [mm]');
    zlabel('z [mm]');
    legend('Desired', 'FK tip', 'Location','best');
    title('Desired vs FK trajectory');
    view(3);

    % 六根杆长
    figure('Name','Each rod length','Color','w');
    for j = 1:6
        subplot(3,2,j);
        plot(L(j,:), 'LineWidth', 1.2);
        grid on;
        xlabel('Point index');
        ylabel('Length [mm]');
        title(['L_' num2str(j)]);
    end

    % 总平均长度
    figure('Name','Total segment length','Color','w');
    plot(ds_total_hist, 'm', 'LineWidth', 1.5);
    grid on;
    xlabel('Point index');
    ylabel('ds_1 + ds_2 [mm]');
    title('Total average deployed length');

    % 目标函数各分量
    figure('Name','Objective terms','Color','w');
    subplot(4,1,1);
    plot(Jpos_hist, 'LineWidth', 1.2); grid on;
    ylabel('J_{pos}');
    title('Objective terms');

    subplot(4,1,2);
    plot(Jsmooth_hist, 'LineWidth', 1.2); grid on;
    ylabel('J_{smooth}');

    subplot(4,1,3);
    plot(Jlen_hist, 'LineWidth', 1.2); grid on;
    ylabel('J_{len}');

    subplot(4,1,4);
    plot(Jdir_hist, 'LineWidth', 1.2); grid on;
    ylabel('J_{dir}');
    xlabel('Point index');
end

%% =========================================================
%  6) 动画
%  与参考文件一致：
%  红色虚线 = 目标轨迹
%  白色实线 = drawAnimation 返回的实际末端历史轨迹
%% ==========================================================
makeAnimation = true;
gif_filename  = 'animation.gif';
gifDelayTime  = 0.1;

if makeAnimation
    if exist('drawAnimation','file') ~= 2
        warning('drawAnimation.m not found. Skip animation block.');
    else
        tip_anim      = zeros(3, size(L,2));
        sim_angle     = [];
        animationFig  = figure('Name','Animation');

        % 防止旧文件残留影响本次输出。
        if exist(gif_filename, 'file') == 2
            delete(gif_filename);
        end

        for i = 1:size(L, 2)

            figure(animationFig);

            % drawAnimation 负责绘制当前机器人构型，并返回末端位置。
            [~, tip_i, sim_angle_i] = drawAnimation(L(:,i), ax);
            tip_anim(:,i) = tip_i(:);

            % 第一次迭代后再按 drawAnimation 的实际输出维数初始化。
            if i == 1
                sim_angle = zeros(numel(sim_angle_i), size(L,2));
            end
            sim_angle(:,i) = sim_angle_i(:);

            % 在机器人构型上叠加目标轨迹和已走过的实际末端轨迹。
            hold on;
            plot3(viaPoint(1,:), viaPoint(2,:), viaPoint(3,:), ...
                  'k--', 'LineWidth', 1.5);
            plot3(tip_anim(1,1:i), tip_anim(2,1:i), tip_anim(3,1:i), ...
                  'r-', 'LineWidth', 1.5);
            hold off;

            drawnow;

            % 保存 GIF 帧。
            frame = getframe(gcf);
            img = frame2im(frame);
            [img_indexed, cmap] = rgb2ind(img, 256);

            if i == 1
                imwrite(img_indexed, cmap, gif_filename, 'gif', ...
                        'LoopCount', inf, 'DelayTime', gifDelayTime);
            else
                imwrite(img_indexed, cmap, gif_filename, 'gif', ...
                        'WriteMode', 'append', 'DelayTime', gifDelayTime);
            end
        end

        % 导出最后一帧为矢量图。
        exportgraphics(gcf, 'simulation.eps', 'ContentType', 'vector');
    end
end

toc

%% =========================
%  Local functions
% ==========================

function J = objectiveWithShrink(x, task, x_prev, w)
% 目标函数：
% 1) 末端位置跟踪
% 2) 与上一时刻解保持连续
% 3) 鼓励整体长度缩短
% 4) 在下降段，对继续变长进行额外惩罚

    ds1 = mean(x(1:3));
    ds2 = mean(x(4:6));

    J_pos    = norm(task - fwk(x))^2;
    J_smooth = norm(x - x_prev)^2;
    J_len    = (ds1 - 45)^2 + (ds2 - 45)^2;

    dL = x - x_prev;
    J_dir = sum(max(dL, 0).^2);   % 只惩罚"继续伸长"

    J = w.wp * J_pos + ...
        w.ws * J_smooth + ...
        w.wl * J_len + ...
        w.wd * J_dir;
end

function [J_pos, J_smooth, J_len, J_dir] = objectiveTerms(x, task, x_prev, ~)
% 仅用于记录各分量，不重新组合总目标

    ds1 = mean(x(1:3));
    ds2 = mean(x(4:6));

    J_pos    = norm(task - fwk(x))^2;
    J_smooth = norm(x - x_prev)^2;
    J_len    = (ds1 - 45)^2 + (ds2 - 45)^2;

    dL = x - x_prev;
    J_dir = sum(max(dL, 0).^2);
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

function p_m = mirrorZ(p, zc)
    p_m = [p(1); 2*zc - p(2)];
end

function B = cubic_bezier(P0, P1, P2, P3, t)
    B = (1-t).^3 .* P0 + ...
        3*(1-t).^2 .* t .* P1 + ...
        3*(1-t) .* t.^2 .* P2 + ...
        t.^3 .* P3;
end

%% ======================================================
% 函数
%% ======================================================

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
    xq = min(max(xq, xd(1)), xd(end));
    yq = interp1(xd, yd, xq, 'pchip');
end