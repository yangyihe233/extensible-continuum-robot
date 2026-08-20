clear
clc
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


Dgeom = 11;

fitData.L1_data      = [45 70 85 105 125 150];
fitData.theta1_deg   = [38 52 80 88 93 95];

fitData.L2_data      = [45 65 85 105 125 150];
fitData.theta2_deg   = [68 135 160 178 192 218];

fitData.Lsum_data    = [105 130 170 200 250 300];
fitData.thetaSum_deg = [95 150 178 196 205 225];

fitData.safety = 1.00;


ax = 100;
L0 = [45; 45; 45; 45; 45; 45];
L_prev = L0;

nPts = size(viaPoint, 2);

L        = zeros(6, nPts);
fval     = zeros(1, nPts);
tip_fk   = zeros(3, nPts);
err_hist = zeros(1, nPts);
ds1_hist = zeros(1, nPts);
ds2_hist = zeros(1, nPts);

theta1_hist      = zeros(1, nPts);
theta2_hist      = zeros(1, nPts);
thetaSum_hist    = zeros(1, nPts);

theta1Max_hist   = zeros(1, nPts);
theta2Max_hist   = zeros(1, nPts);
thetaSumMax_hist = zeros(1, nPts);

viol1_hist = zeros(1, nPts);
viol2_hist = zeros(1, nPts);
viol3_hist = zeros(1, nPts);

% 如果你还想保留这些
J = cell(1, nPts);
lambda = zeros(1, nPts);

for i = 1:nPts

    task = viaPoint(:,i);

    % if isempty(L_prev)
    %     L_prev = L0;
    %     J{i} = pinv(task/L(:,i));
    % else
    %     J{i} = pinv(task/L(:,i-1));
    % end
    % 
    % [u, s, v] = svd(J{i});
    % lambda(i) = max((eig(s'*s)));

    % 定义目标函数
    w1 = 10;   % 位置权重
    w2 = 0.1;  % 平滑权重
    fun = @(L) w1 * norm(task - fwk(L))^2 + w2 * norm(L - L_prev)^2;
    
    % 优化约束
    A = [];   % 无线性不等式约束
    b = [];
    lb = 45 * ones(6,1);  % 下界（其他）
    ub = 150 * ones(6,1);  % 上界（其他）
    % lb = max(105 * ones(6,1));  % 下界(圆轨迹)
    % ub = min(320 * ones(6,1));  % 上界(圆轨迹)
    
    % 定义非线性约束
    nonlcon = @(L) phaseAngleConstraints(L);

    % 优化选项
    options = optimoptions('fmincon', ...
    'Display', 'iter', ...
    'Algorithm', 'sqp', ...
    'MaxIterations', 5000, ...
    'MaxFunctionEvaluations', 20000, ...
    'ConstraintTolerance', 1e-6, ...
    'OptimalityTolerance', 1e-8);
    
    [L(:,i), fval(i)] = fmincon(fun, L_prev, A, b, [], [], lb, ub, [], options);

    % 当前点的正运动学末端位置
    tip_fk(:,i) = fwk(L(:,i));
    
    % tracking error
    err_hist(i) = norm(task - tip_fk(:,i));
    
    % 两段平均长度
    ds1_hist(i) = mean(L(1:3,i));
    ds2_hist(i) = mean(L(4:6,i));
    
    % 计算 theta1 / theta2 / thetaSum 以及拟合最大值
    [ds1_tmp, ds2_tmp, th1_deg, th2_deg, thSum_deg, th1max_deg, th2max_deg, thSummax_deg] = ...
        evaluateCouplingMetrics(L(:,i), fitData, Dgeom);
    
    theta1_hist(i)   = th1_deg;
    theta2_hist(i)   = th2_deg;
    thetaSum_hist(i) = thSum_deg;
    
    theta1Max_hist(i)   = th1max_deg;
    theta2Max_hist(i)   = th2max_deg;
    thetaSumMax_hist(i) = thSummax_deg;
    
    viol1_hist(i) = th1_deg   - th1max_deg;
    viol2_hist(i) = th2_deg   - th2max_deg;
    viol3_hist(i) = thSum_deg - thSummax_deg;
    
    % warm start
    L_prev = L(:,i);
end

% save('jacobian.m','J','lambda');

% 初始化 q
q = zeros(6, size(L, 2));  % 假设 L 已经定义并有值

% 显示所有路径点对应的 L 值
fprintf('\nAll lengths for the trajectory:\n');
for i = 1:size(L, 2)  % 遍历每个路径点
    
    % 每个电机走的步长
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

    % 存储到 q
    q(:,i) = [q_1; q_2; q_3; q_4; q_5; q_6];

    
    % 打印调试信息
    fprintf('Point %d:\n', i);
    for j = 1:6  % 遍历每个 L 的值
        fprintf('  L%d = %.6f mm\n', j, L(j, i));
    end
     for n = 1:6  % 遍历每个 L 的值
        fprintf('  q%d = %.6f mm\n', n, q(n, i));
    end
end

toc

% 绘制结果
% figure(1)
% hold on
% for j = 1:6
%     subplot(3, 2, j)
%     plot(L(j, 11:end), 'linewidth', 1)
%     ylabel('Length (mm)')
%     xlabel('Point index')
%     title(['L' num2str(j)])
% end

% figure(2);
% plot3(viaPoint(1, :), viaPoint(2, :), viaPoint(3, :), 'r-', 'LineWidth', 1.5);
% hold on;
% for i = 1:size(L, 2)
%     predicted_point = fwk(L(:, i));
%     plot3(predicted_point(1), predicted_point(2), predicted_point(3), 'bo');
% end
% set(gca,'zdir','reverse')
% legend('Target Trajectory', 'Predicted Points');
% title('Trajectory Fitting');

figure('Name','Tracking error');
plot(err_hist, 'LineWidth', 1.5);
ylim([0,5]);
xlabel('Waypoint');
ylabel('Tracking error [mm]');
title('Tracking error');

figure('Name','Target z and segment lengths');
yyaxis left
plot(viaPoint(3,:), 'k', 'LineWidth', 1.5);
ylabel('Target z [mm]');
yyaxis right
plot(ds1_hist, 'b--', 'LineWidth', 1.2); hold on;
plot(ds2_hist, 'r--', 'LineWidth', 1.2); hold on;
plot(ds1_hist+ds2_hist, 'g-', 'LineWidth', 1.2);
ylabel('Segment length [mm]');
xlabel('Waypoint');
legend('Target z', 'ds1', 'ds2', 'Location', 'best');
title('Relation between target z and segment lengths');

figure('Name','Length-angle coupling constraints');

subplot(3,1,1);
plot(theta1_hist, 'b', 'LineWidth', 1.5); hold on;
plot(theta1Max_hist, 'k--', 'LineWidth', 1.5);
xlabel('Waypoint');
ylabel('\theta_1 [deg]');
legend('\theta_1', '\theta_{1,max}(ds_1)', 'Location', 'best');
title('Constraint 1: \theta_1 \leq \theta_{1,max}(ds_1)');

subplot(3,1,2);
plot(theta2_hist, 'r', 'LineWidth', 1.5); hold on;
plot(theta2Max_hist, 'k--', 'LineWidth', 1.5);
xlabel('Waypoint');
ylabel('\theta_2 [deg]');
legend('\theta_2', '\theta_{2,max}(ds_2)', 'Location', 'best');
title('Constraint 2: \theta_2 \leq \theta_{2,max}(ds_2)');

subplot(3,1,3);
plot(thetaSum_hist, 'm', 'LineWidth', 1.5); hold on;
plot(thetaSumMax_hist, 'k--', 'LineWidth', 1.5);
xlabel('Waypoint');
ylabel('\theta_1+\theta_2 [deg]');
legend('\theta_1+\theta_2', '\theta_{\Sigma,max}(ds_1+ds_2)', 'Location', 'best');
title('Constraint 3: \theta_1+\theta_2 \leq \theta_{\Sigma,max}(ds_1+ds_2)');

figure('Name','Constraint violation history');
plot(viol1_hist, 'LineWidth', 1.2); hold on;
plot(viol2_hist, 'LineWidth', 1.2);
plot(viol3_hist, 'LineWidth', 1.2);
yline(0, '--k');
grid on;
xlabel('Waypoint');
ylabel('Violation [deg]');
legend('c_1', 'c_2', 'c_3', 'Location', 'best');
title('Constraint violations (must be <= 0)');

%% This part shows the vertically-placed view using the `drawAnimation()` function. %%
% % GIF 文件名
gif_filename = 'animation.gif';

% 创建动画并保存为 GIF
for i = 1:size(L, 2)

    % 调用 drawAnimation 函数
    [pcplot, tip(:, i), sim_angle(:, i)] = drawAnimation(L(:, i), ax);
    plot3(viaPoint(1,:), viaPoint(2,:), viaPoint(3,:), 'k--', 'LineWidth', 1.5);

    % 更新轨迹线
    hold on;
    plt = plot3(tip(1, 1:i), tip(2, 1:i), tip(3, 1:i), 'r-', 'LineWidth', 1.5);
    hold off;

    % 获取当前帧
    frame = getframe(gcf);
    img = frame2im(frame); % 将帧转换为图像
    [img_indexed, colormap] = rgb2ind(img, 256); % 将图像转换为索引颜色模式

    % 将帧保存为 GIF
    if i == 1
        % 创建 GIF 文件（覆盖模式）
        imwrite(img_indexed, colormap, gif_filename, 'gif', 'LoopCount', inf, 'DelayTime', 0.1);
    else
        % 追加帧到 GIF 文件
        imwrite(img_indexed, colormap, gif_filename, 'gif', 'WriteMode', 'append', 'DelayTime', 0.1);
    end
end





% exportgraphics(gcf, 'simulation.eps', 'ContentType', 'vector');

% GIF 循环结束之后再画
% figure(3);
% subplot(3,1,1);
% plot(tip(1, :), 'LineWidth', 1.5);
% xlabel('Point index'); ylabel('X (mm)');
% 
% subplot(3,1,2);
% plot(tip(2, :), 'LineWidth', 1.5);
% xlabel('Point index'); ylabel('Y (mm)');
% 
% subplot(3,1,3);
% plot(tip(3, :), 'LineWidth', 1.5);
% xlabel('Point index'); ylabel('Z (mm)');
% 
% 
% % Analysis
% gif_name = 'analysis.gif';
% figure(3); % 确保 figure(3) 是当前窗口
% set(gcf, 'color', 'w');
% 
% tic
% for j = 1:size(L,2)
% 
%     % 调用 Analysis，tip 累积
%     [draw, tip] = Analysis(L(:, j), x_tip, y_tip, z_tip, j);
% 
%     % 获取当前帧
%     frame = getframe(gcf); % 获取 figure(3) 的当前图像
%     img = frame2im(frame); % 将帧转换为图像
%     [img_indexed, colormap] = rgb2ind(img, 256); % 转换为索引颜色
% 
%     % 保存为 GIF
%     if j == 1
%         % 创建 GIF 文件（覆盖模式）
%         imwrite(img_indexed, colormap, gif_name, 'gif', 'LoopCount', inf, 'DelayTime', 0.1);
%     else
%         % 追加帧到 GIF 文件
%         imwrite(img_indexed, colormap, gif_name, 'gif', 'WriteMode', 'append', 'DelayTime', 0.1);
%     end

    % % 避免过快刷新
    % pause(0.05)

% end
toc

%%画正运动学轨迹

function viaPoint = buildVerticalTrajectory(x_raw, z_raw, ds_target)
% 将 2D 的 x-z 轨迹变成竖直平面 3D 轨迹：y=0
% 并从初始点 [0;0;90] 平滑连接到轨迹起点
%
% x_raw, z_raw: 原始轨迹点（单位 mm）
% ds_target   : 重采样后的目标点距（单位 mm）

    if nargin < 3
        ds_target = 2.0;   % 默认点距 2 mm
    end

    x_raw = x_raw(:).';
    z_raw = z_raw(:).';
    y_raw = zeros(size(x_raw));

    % 累计弧长
    seg = sqrt(diff(x_raw).^2 + diff(y_raw).^2 + diff(z_raw).^2);
    S = [0, cumsum(seg)];

    % 等弧长重采样
    S_uniform = 0:ds_target:S(end);
    if S_uniform(end) < S(end)
        S_uniform = [S_uniform, S(end)];
    end

    x2 = interp1(S, x_raw, S_uniform, 'pchip');
    y2 = interp1(S, y_raw, S_uniform, 'linear');
    z2 = interp1(S, z_raw, S_uniform, 'pchip');

    viaPoint2 = [x2; y2; z2];

    % 从初始点平滑连到字母起点
    p1 = [0; 0; 90];
    p2 = viaPoint2(:,1);
    tspan1 = 0:0.02:1;

    x1 = (1 - tspan1) * p1(1) + tspan1 * p2(1);
    y1 = (1 - tspan1) * p1(2) + tspan1 * p2(2);
    z1 = (1 - tspan1) * p1(3) + tspan1 * p2(3);

    viaPoint1 = [x1; y1; z1];

    % 合并
    viaPoint = [viaPoint1(:,1:end-1), viaPoint2];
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