function [q, L_hist] = followtrajectory_threeStage_new(csvFile, axRange)
% FOLLOWTRAJECTORY_THREESTAGE
%
% 三阶段策略：
%
%   Stage 1:
%       整体机器人末端 p02 沿着轨迹第一段 arc1 运动，
%       直到 p02 到达轨迹连接点 P1。
%
%   Stage 2:
%       p01 不从 arc1 起点重新走。
%       而是从 Stage 1 结束时 p01 的当前位置开始，
%       在 arc1 上找到最近点，然后 p01 沿 arc1 剩余部分走到 P1。
%       同时 p02 从 arc2 起点开始同步往前走。
%
%   Stage 3:
%       p01 已经到达 P1，固定第一段 L1:3；
%       只优化第二段 L4:6，让 p02 沿 arc2 剩余部分走到 P2。
%
% 依赖：
%   - 已有函数 [p01, p02] = fwk(L)
%   - 已有函数 drawAnimation(L, axRange)

    if nargin < 1 || isempty(csvFile)
        csvFile = 'trajectory_arc_o.csv';
    end

    if nargin < 2 || isempty(axRange)
        axRange = 120;
    end

    assert(isfile(csvFile), '找不到 CSV 文件：%s', csvFile);

    %% ========= 读取与拆分 =========
    trajAll = readmatrix(csvFile);                 % (N+2) x 3
    assert(size(trajAll,2) == 3 && size(trajAll,1) >= 4, ...
        'CSV 应为 (N+2) x 3');

    P1 = trajAll(end-1,:).';                       % 3 x 1
    P2 = trajAll(end,:).';                         % 3 x 1
    traj = trajAll(1:end-2,:);                     % N x 3

    % 以离 P1 最近的点作为初始分界
    [~, idxSplit] = min(vecnorm(traj.' - P1, 2, 1));
    arc1 = traj(1:idxSplit, :);
    arc2 = traj(idxSplit+1:end, :);

    % ---- 方向与端点纠正：确保 arc1 以 P1 结束，arc2 从 P1 开始 ----
    if norm(arc1(end,:).' - P1) > norm(arc1(1,:).' - P1)
        arc1 = flipud(arc1);
    end

    if ~isempty(arc2)
        if norm(arc2(1,:).' - P1) > norm(arc2(end,:).' - P1)
            arc2 = flipud(arc2);
        end
    end

    if isempty(arc2) || norm(arc2(1,:).' - P1) > 1e-9
        arc2 = [P1.'; arc2];
    end

    if norm(arc1(end,:).' - P1) > 1e-9
        arc1 = [arc1; P1.'];
    end

    %% ========= 初始化 =========
    L = 45 * ones(6,1);       % 初始 L
    L_hist = [];              % 6 x N
    frameIdx = 0;
    gifName = 'three_stage_animation.gif';
    
    % 新增：只保存机器人机身 + 理想轨迹，黑色背景，无坐标系
    cleanFrameIdx = 0;
    gifNameClean = 'three_stage_clean_black.gif';
    
    % 避免重复运行时旧 GIF 残留
    if exist(gifNameClean, 'file')
        delete(gifNameClean);
    end

    lb3 = 45  * ones(3,1);
    ub3 = 200 * ones(3,1);

    lb6 = 45  * ones(6,1);
    ub6 = 200 * ones(6,1);

    opts = optimoptions('fmincon', ...
        'Algorithm', 'sqp', ...
        'Display', 'none', ...
        'MaxIterations', 150, ...
        'MaxFunctionEvaluations', 6000, ...
        'ConstraintTolerance', 1e-6, ...
        'OptimalityTolerance', 1e-8, ...
        'StepTolerance', 1e-10);

    % 平滑和限制参数
    delta6 = 8 * ones(6,1);       % Stage 1 / Stage 2 每步 L 最大变化
    delta3 = 8 * ones(3,1);       % Stage 3 每步 L4:6 最大变化

    w_sm  = 0.2;                  % 平滑项
    w_var = 0.02;                 % 三腔均衡项

    w_p01 = 1.0;                  % Stage 2 中 p01 跟踪权重
    w_p02 = 1.0;                  % Stage 2 中 p02 跟踪权重

    lastArc2Idx_stage2 = 1;

    %% ============================================================
    %  Stage 1:
    %  整体机器人末端 p02 沿着 arc1 走到 P1
    % ============================================================
    if ~isempty(arc1)

        disp('======== Stage 1：整体末端 p02 沿 arc1 走到 P1 ========');

        z = L;            % 优化变量：L1~L6
        z_prev = z;

        for i = 1:size(arc1,1)

            p2_target = arc1(i,:).';

            fun = @(zz) obj_stage1_p02(zz, p2_target, z_prev, w_sm, w_var);
            nonl = @(zz) step_limit(zz, z_prev, delta6);

            z = fmincon(fun, z, [], [], [], [], lb6, ub6, nonl, opts);

            L = z;
            z_prev = z;

            L_hist = [L_hist, L];
            frameIdx = frameIdx + 1;

            print_L(frameIdx, L);

            % 可视化
            [~, p02] = fwk(L);
            redraw_scene(L, traj, arc1, arc2, P1, P2, axRange);

            plot3(p02(1), p02(2), p02(3), 'o', ...
                'MarkerSize', 6, ...
                'LineWidth', 1.2, ...
                'Color', [0.6350 0.0780 0.1840]);

            plot3(p2_target(1), p2_target(2), p2_target(3), 'ko', ...
                'MarkerFaceColor', [0.4 0.4 0.4], ...
                'MarkerSize', 5);

            title(sprintf('Stage 1: %d / %d  (p_{02} -> arc1)', ...
                i, size(arc1,1)));

            drawnow;
            write_gif_frame(gifName, frameIdx == 1);
            % 新增：黑背景 clean GIF
            cleanFrameIdx = cleanFrameIdx + 1;
            write_clean_gif_from_main(gifNameClean, cleanFrameIdx == 1, axRange);
        end
    end

    %% ============================================================
    %  Stage 2:
    %  p01 不从 arc1 起点重新走。
    %  而是从 Stage 1 结束时 p01 的当前位置开始，
    %  找到 arc1 上最接近当前 p01 的点。
    %
    %  p01 沿 arc1 剩余部分走到 P1；
    %  p02 同时从 arc2 起点开始走。
    % ============================================================
    if ~isempty(arc1) && ~isempty(arc2)

        disp('======== Stage 2：p01 从当前位置沿 arc1 剩余段走，同时 p02 从 arc2 起点走 ========');

        z = L;            % 优化变量：L1~L6
        z_prev = z;

        % Stage 1 结束后，读取当前 p01
        [p01_now, ~] = fwk(L);

        % 找到当前 p01 在 arc1 上最接近的位置
        [~, idxArc1Start] = min(vecnorm(arc1.' - p01_now, 2, 1));

        % p01 只走 arc1 的剩余部分，不再从 arc1(1) 开始
        arc1_remain = arc1(idxArc1Start:end, :);

        nRemainArc1 = size(arc1_remain, 1);
        nArc2 = size(arc2, 1);

        lastArc2Idx_stage2 = 1;

        fprintf('[Stage 2] 当前 p01 最近的 arc1 index = %d / %d\n', ...
            idxArc1Start, size(arc1,1));

        fprintf('[Stage 2] p01 将从 arc1_remain(1) 走到 P1，共 %d 个点\n', ...
            nRemainArc1);

        % 同步逻辑：
        %   p01 -> arc1_remain(i)
        %   p02 -> arc2(i)
        %
        % 如果 arc2 比 arc1_remain 长，剩余 arc2 留给 Stage 3。
        % 如果 arc2 比 arc1_remain 短，p02 停在 arc2 最后一个点。
        for i = 1:nRemainArc1

            idx2 = min(i, nArc2);

            p1_target = arc1_remain(i,:).';
            p2_target = arc2(idx2,:).';

            fun = @(zz) obj_stage2_p01_p02( ...
                zz, p1_target, p2_target, z_prev, ...
                w_sm, w_var, w_p01, w_p02);

            nonl = @(zz) step_limit(zz, z_prev, delta6);

            z = fmincon(fun, z, [], [], [], [], lb6, ub6, nonl, opts);

            L = z;
            z_prev = z;

            lastArc2Idx_stage2 = idx2;

            L_hist = [L_hist, L];
            frameIdx = frameIdx + 1;

            print_L(frameIdx, L);

            % 可视化
            [p01, p02] = fwk(L);
            redraw_scene(L, traj, arc1, arc2, P1, P2, axRange);

            % 当前 p01
            plot3(p01(1), p01(2), p01(3), 'o', ...
                'MarkerSize', 6, ...
                'LineWidth', 1.2, ...
                'Color', [0 0.4470 0.7410]);

            % 当前 p02
            plot3(p02(1), p02(2), p02(3), 'o', ...
                'MarkerSize', 6, ...
                'LineWidth', 1.2, ...
                'Color', [0.6350 0.0780 0.1840]);

            % p01 target
            plot3(p1_target(1), p1_target(2), p1_target(3), 'ko', ...
                'MarkerFaceColor', [0 0.6 0], ...
                'MarkerSize', 5);

            % p02 target
            plot3(p2_target(1), p2_target(2), p2_target(3), 'ks', ...
                'MarkerFaceColor', [0.4 0.4 0.4], ...
                'MarkerSize', 5);

            title(sprintf('Stage 2: %d / %d  (p_{01}->arc1 remain, p_{02}->arc2)', ...
                i, nRemainArc1));

            drawnow;

            write_gif_frame(gifName, false);
            % 新增：黑背景 clean GIF
            cleanFrameIdx = cleanFrameIdx + 1;
            write_clean_gif_from_main(gifNameClean, cleanFrameIdx == 1, axRange);
        end

    else
        lastArc2Idx_stage2 = 1;
    end

    %% ============================================================
    %  Stage 3:
    %  p01 已到 P1，固定第一段 L1:3；
    %  只优化第二段 L4:6，让 p02 走完 arc2 到 P2
    % ============================================================
    if ~isempty(arc2)

        stage3StartIdx = lastArc2Idx_stage2 + 1;

        if stage3StartIdx <= size(arc2,1)

            disp('======== Stage 3：固定第一段，p02 走完 arc2 到 P2 ========');

            y = L(4:6);       % 只优化第二段
            y_prev = y;

            for i = stage3StartIdx:size(arc2,1)

                p2_target = arc2(i,:).';

                fun = @(yy) obj_stage3_p02(yy, L, p2_target, y_prev, w_sm, w_var);
                nonl = @(yy) step_limit(yy, y_prev, delta3);

                y = fmincon(fun, y, [], [], [], [], lb3, ub3, nonl, opts);

                L(4:6) = y;
                y_prev = y;

                L_hist = [L_hist, L];
                frameIdx = frameIdx + 1;

                print_L(frameIdx, L);

                % 可视化
                [p01, p02] = fwk(L);
                redraw_scene(L, traj, arc1, arc2, P1, P2, axRange);

                % p01 此时应保持在 P1 附近
                plot3(p01(1), p01(2), p01(3), 'o', ...
                    'MarkerSize', 6, ...
                    'LineWidth', 1.2, ...
                    'Color', [0 0.4470 0.7410]);

                % 当前 p02
                plot3(p02(1), p02(2), p02(3), 'o', ...
                    'MarkerSize', 6, ...
                    'LineWidth', 1.2, ...
                    'Color', [0.6350 0.0780 0.1840]);

                % p02 target
                plot3(p2_target(1), p2_target(2), p2_target(3), 'ko', ...
                    'MarkerFaceColor', [0.4 0.4 0.4], ...
                    'MarkerSize', 5);

                title(sprintf('Stage 3: arc2 index %d / %d  (p_{02}->P2)', ...
                    i, size(arc2,1)));

                drawnow;
                write_gif_frame(gifName, false);
                % 新增：黑背景 clean GIF
                cleanFrameIdx = cleanFrameIdx + 1;
                write_clean_gif_from_main(gifNameClean, cleanFrameIdx == 1, axRange);
            end

        else
            disp('======== Stage 3 skipped：Stage 2 已经走完整个 arc2 ========');
        end
    end

    %% ========= 保存 L plan =========
    L_plan = L_hist;

    save('traj_openloop.mat', 'L_plan', 'L_hist');

    fprintf('[SAVE] traj_openloop.mat saved: L_plan(6x%d), L_hist(6x%d)\n', ...
        size(L_plan,2), size(L_hist,2));

    %% ========= 计算每帧的 q =========
    q = zeros(6, size(L_hist,2));

    for i = 1:size(L_hist, 2)

        L = L_hist(:,i);

        q_11 = L(1) - 45;
        q_12 = L(2) - 45;
        q_13 = L(3) - 45;

        q_14 = (L(1) + L(2))/2 - 45;
        q_15 = (L(2) + L(3))/2 - 45;
        q_16 = (L(1) + L(3))/2 - 45;

        q_24 = L(5) - 45;
        q_25 = L(6) - 45;
        q_26 = L(4) - 45;

        q(:,i) = [
            q_11;
            q_12;
            q_13;
            q_14 + q_24;
            q_15 + q_25;
            q_16 + q_26
        ];

        fprintf('Step %4d | q = [%8.3f %8.3f %8.3f | %8.3f %8.3f %8.3f] mm\n', ...
            i, q(1,i), q(2,i), q(3,i), q(4,i), q(5,i), q(6,i));
    end

end


%% ============================================================
% Stage 1 目标函数：
% 优化 L1~L6，让整体末端 p02 沿 arc1 走
%% ============================================================
function f = obj_stage1_p02(z, p2_target, z_prev, w_sm, w_var)

    L_test = z(:);

    [~, p02] = fwk(L_test);

    pos = norm(p02 - p2_target)^2;
    sm  = w_sm * norm(L_test - z_prev)^2;

    eqv = w_var * (var(L_test(1:3)) + var(L_test(4:6)));

    f = pos + sm + eqv;

end


%% ============================================================
% Stage 2 目标函数：
% 同时优化 L1~L6；
% 让 p01 跟踪 arc1 剩余部分；
% 让 p02 跟踪 arc2。
%% ============================================================
function f = obj_stage2_p01_p02( ...
    z, p1_target, p2_target, z_prev, ...
    w_sm, w_var, w_p01, w_p02)

    L_test = z(:);

    [p01, p02] = fwk(L_test);

    pos1 = norm(p01 - p1_target)^2;
    pos2 = norm(p02 - p2_target)^2;

    sm = w_sm * norm(L_test - z_prev)^2;

    eqv = w_var * (var(L_test(1:3)) + var(L_test(4:6)));

    f = w_p01 * pos1 + w_p02 * pos2 + sm + eqv;

end


%% ============================================================
% Stage 3 目标函数：
% 固定 L1~L3，只优化 L4~L6；
% 让 p02 沿 arc2 剩余部分走到 P2
%% ============================================================
function f = obj_stage3_p02(y, L, p2_target, y_prev, w_sm, w_var)

    L_test = L;
    L_test(4:6) = y(:);

    [~, p02] = fwk(L_test);

    pos = norm(p02 - p2_target)^2;
    sm  = w_sm * norm(y(:) - y_prev(:))^2;
    eqv = w_var * var(y(:));

    f = pos + sm + eqv;

end


%% ============================================================
% 硬步长约束：
% x_prev - delta <= x <= x_prev + delta
%% ============================================================
function [c, ceq] = step_limit(x, x_prev, delta)

    x = x(:);
    x_prev = x_prev(:);
    delta = delta(:);

    ceq = [];

    c = [
        x - (x_prev + delta);
       -x + (x_prev - delta)
    ];

end


%% ============================================================
% 重绘场景：
% 原轨迹 + arc1 + arc2 + P1/P2 + 当前机器人形状
%% ============================================================
function redraw_scene(L, traj, arc1, arc2, P1, P2, axRange)

    fig = figure(520);
    clf(fig);
    hold on;

    % 整体轨迹，可根据需要打开
    plot3(traj(:,1), traj(:,2), traj(:,3), 'k--', 'LineWidth', 0.5);

    % arc1
    if ~isempty(arc1)
        plot3(arc1(:,1), arc1(:,2), arc1(:,3), '-', ...
            'Color', [0.65 0.65 0.65], ...
            'LineWidth', 1.5);
    end

    % arc2
    if ~isempty(arc2)
        plot3(arc2(:,1), arc2(:,2), arc2(:,3), '-', ...
            'Color', [0.65 0.65 0.65], ...
            'LineWidth', 1.5);
    end

    % P1
    plot3(P1(1), P1(2), P1(3), 'ko', ...
        'MarkerSize', 4, ...
        'LineWidth', 2);

    text(P1(1), P1(2), P1(3), '  P1', ...
        'Color', [0 0.4470 0.7410], ...
        'FontWeight', 'bold');

    % P2
    plot3(P2(1), P2(2), P2(3), 'ks', ...
        'MarkerSize', 4, ...
        'LineWidth', 2);

    text(P2(1), P2(2), P2(3), '  P2', ...
        'Color', [0.6350 0.0780 0.1840], ...
        'FontWeight', 'bold');

    % 机器人本体
    drawAnimation(L, axRange);

    xlabel('x [mm]');
    ylabel('y [mm]');
    zlabel('z [mm]');

    axis equal;
    box on;

    xlim([-axRange axRange]);
    ylim([-axRange axRange]);
    zlim([0 300]);

    view([-493 6]);
    camproj('perspective');

    set(gcf, 'color', 'w');

end


%% ============================================================
% 写 GIF 帧
%% ============================================================
function write_gif_frame(gifName, isFirst)

    frame = getframe(520);
    [im, map] = rgb2ind(frame2im(frame), 256);

    if isFirst
        imwrite(im, map, gifName, 'gif', ...
            'LoopCount', inf, ...
            'DelayTime', 0.05);
    else
        imwrite(im, map, gifName, 'gif', ...
            'WriteMode', 'append', ...
            'DelayTime', 0.05);
    end

end


%% ============================================================
% 打印 L
%% ============================================================
function print_L(frameIdx, L)

    fprintf('Step %4d | L = [%6.2f %6.2f %6.2f | %6.2f %6.2f %6.2f]\n', ...
        frameIdx, L(1), L(2), L(3), L(4), L(5), L(6));

end

%% ============================================================
% Clean GIF:
% 从 figure(520) 复制已经画好的机器人机身 + 理想轨迹
% 黑色背景，无坐标轴，无标题，无标签
%% ============================================================
function write_clean_gif_from_main(gifName, isFirst, axRange)

    srcFig = figure(520);
    srcAxList = findall(srcFig, 'Type', 'axes');

    if isempty(srcAxList)
        warning('No axes found in figure(520). Clean GIF frame skipped.');
        return;
    end

    % 一般取第一个主 axes
    srcAx = srcAxList(1);

    % 新建 clean figure
    cleanFig = figure(521);
    clf(cleanFig);

    set(cleanFig, ...
        'Color', 'k', ...
        'InvertHardcopy', 'off', ...
        'Renderer', 'opengl', ...
        'Position', [100 100 800 800]);

    cleanAx = axes('Parent', cleanFig);
    hold(cleanAx, 'on');

    set(cleanAx, ...
        'Color', 'k', ...
        'Visible', 'off', ...
        'Position', [0 0 1 1]);

    % ============================================================
    % 只复制 line 对象：
    % 包括理想轨迹线、机器人机身线
    % 排除 P1/P2 marker、target marker 这种 LineStyle='none' 的点
    % ============================================================
    lineObjs = findall(srcAx, 'Type', 'line');

    for k = numel(lineObjs):-1:1

        ls = get(lineObjs(k), 'LineStyle');

        % 跳过只有 marker、没有线的对象
        if strcmp(ls, 'none')
            continue;
        end

        newObj = copyobj(lineObjs(k), cleanAx);

        % 如果原来是黑色线，黑背景下看不见，改成浅灰色
        c = get(newObj, 'Color');
        if isnumeric(c) && numel(c) == 3
            if sum(c) < 0.25
                set(newObj, 'Color', [0.9 0.9 0.9]);
            end
        end

        % 可以稍微加粗一点，黑背景下更清楚
        lw = get(newObj, 'LineWidth');
        set(newObj, 'LineWidth', max(lw, 1.8));
    end

    % ============================================================
    % 如果 drawAnimation 里用了 patch/surface，也一起复制
    % 这部分通常不会影响，如果没有 patch/surface 会自动跳过
    % ============================================================
    patchObjs = findall(srcAx, 'Type', 'patch');
    for k = numel(patchObjs):-1:1
        newObj = copyobj(patchObjs(k), cleanAx);

        fc = get(newObj, 'FaceColor');
        ec = get(newObj, 'EdgeColor');

        if isnumeric(fc) && numel(fc) == 3 && sum(fc) < 0.25
            set(newObj, 'FaceColor', [0.85 0.85 0.85]);
        end

        if isnumeric(ec) && numel(ec) == 3 && sum(ec) < 0.25
            set(newObj, 'EdgeColor', [0.85 0.85 0.85]);
        end
    end

    surfaceObjs = findall(srcAx, 'Type', 'surface');
    for k = numel(surfaceObjs):-1:1
        copyobj(surfaceObjs(k), cleanAx);
    end

    % ============================================================
    % clean view setting
    % ============================================================
    axis(cleanAx, 'equal');

    xlim(cleanAx, [-axRange axRange]);
    ylim(cleanAx, [-axRange axRange]);
    zlim(cleanAx, [0 300]);

    view(cleanAx, [-493 6]);
    camproj(cleanAx, 'perspective');

    axis(cleanAx, 'off');

    set(cleanAx, ...
        'Color', 'k', ...
        'Visible', 'off', ...
        'XColor', 'none', ...
        'YColor', 'none', ...
        'ZColor', 'none', ...
        'Position', [0 0 1 1]);

    set(cleanFig, 'Color', 'k');

    drawnow;

    % ============================================================
    % 保存 GIF
    % ============================================================
    frame = getframe(cleanFig);
    [im, map] = rgb2ind(frame2im(frame), 256);

    if isFirst
        imwrite(im, map, gifName, 'gif', ...
            'LoopCount', inf, ...
            'DelayTime', 0.05);
    else
        imwrite(im, map, gifName, 'gif', ...
            'WriteMode', 'append', ...
            'DelayTime', 0.05);
    end

end