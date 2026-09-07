function [q, L_hist] = followtrajectory_Twostage(csvFile, axRange)
% FOLLOWTRAJECTORY
% 两阶段拟合：
%   1) 固定第二段 L4:6=55，只优化第一段 L1:3，使 p01 逐点跟随 arc1 → P1
%   2) 固定第一段为阶段1最终值，只优化第二段 L4:6，使 p02 逐点跟随 arc2 → P2
% 每帧：打印 L、保存 L_step_XXXX.csv、写 GIF，并叠加绘制原轨迹/arc1/arc2/P1/P2/本体。
%
% 依赖：
%   - 已有的  [p_01, p_02] = fwk(L)
%   - 已有的  drawAnimation(L, axRange)

    if nargin < 1 || isempty(csvFile), csvFile = 'trajectory_arc_o.csv'; end
    if nargin < 2 || isempty(axRange), axRange = 120; end
    assert(isfile(csvFile), '找不到 CSV 文件：%s', csvFile);

    % ========= 读取与拆分 =========
    trajAll = readmatrix(csvFile);                 % (N+2)×3
    assert(size(trajAll,2)==3 && size(trajAll,1)>=4, 'CSV 应为 (N+2)×3');

    P1 = trajAll(end-1,:).';                       % 3×1
    P2 = trajAll(end,:).';                         % 3×1
    traj = trajAll(1:end-2,:);                     % N×3

    % 以离 P1 最近的点作为初始分界
    [~, idxSplit] = min(vecnorm(traj.' - P1, 2, 1));
    arc1 = traj(1:idxSplit, :);
    arc2 = traj(idxSplit+1:end, :);

    % ---- 方向与端点纠正：确保 arc2 从 P1→P2，arc1 以 P1 结束 ----
    if norm(arc1(end,:).' - P1) > norm(arc1(1,:).' - P1), arc1 = flipud(arc1); end
    if ~isempty(arc2)
        if norm(arc2(1,:).' - P1) > norm(arc2(end,:).' - P1), arc2 = flipud(arc2); end
    end
    if isempty(arc2) || norm(arc2(1,:).' - P1) > 1e-9, arc2 = [P1.'; arc2]; end
    if norm(arc1(end,:).' - P1) > 1e-9, arc1 = [arc1; P1.']; end

    % ========= 初始化 =========
    L = 45*ones(6,1); % 初始 L
    L_hist = [];   % 用来保存每一帧的 6×1 L
    frameIdx = 0;
    gifName  = 'two_stage_animation.gif';

        % 新增：只保存机器人机身 + 理想轨迹，黑色背景，无坐标系
    cleanFrameIdx = 0;
    gifNameClean = 'three_stage_clean_black.gif';

    lb = 45*ones(3,1);
    ub = 225*ones(3,1);
    delta1 = 8*ones(3,1);   % Stage 1 每一步最大变化 8 mm
    w_sm1  = 0.2;           % 平滑权重
    w_var1 = 0.02;          % 三根杆均衡项
    opts = optimoptions('fmincon','Algorithm','sqp', ...
        'Display','none','MaxIterations',150,'MaxFunctionEvaluations',6000, ...
        'ConstraintTolerance',1e-6,'OptimalityTolerance',1e-8,'StepTolerance',1e-10);

    % ========= 阶段 1：优化 L1~L3，使 p01 跟随 arc1 =========
    if ~isempty(arc1)
        disp('======== 阶段 1：拟合 arc1（p01 → arc1） ========');
        x = L(1:3);          % 优化变量
        x_prev = x;          % 上一帧
        
        for i = 1:size(arc1,1)
        
            p1_target = arc1(i,:).';
        
            % 位置误差 + 平滑 + 三杆均衡
            fun = @(xx) obj_stage1_pure( ...
                xx, L, p1_target, x_prev, w_sm1, w_var1);
        
            % 每一步最多变化 delta1
            nonl = @(xx) step_limit(xx, x_prev, delta1);
        
            x = fmincon(fun, x, ...
                [],[],[],[], ...
                lb, ub, ...
                nonl, opts);
        
            L(1:3) = x;
        
            % 求解结束以后再更新上一帧
            x_prev = x;

            L_hist = [L_hist, L];   % 保存一帧
            frameIdx = frameIdx + 1;
            fprintf('Step %4d | L = [%6.2f %6.2f %6.2f | %6.2f %6.2f %6.2f]\n', frameIdx, L);

            % 可视化（叠加原轨迹 + 当前 p01）
            [p01, ~] = fwk(L);
            redraw_scene(L, traj, arc1, arc2, P1, P2, axRange);
            plot3(p01(1), p01(2), p01(3), 'o', 'MarkerSize', 6, 'LineWidth', 1.2, 'Color',[0 0.4470 0.7410]);
            plot3(arc1(i,1), arc1(i,2), arc1(i,3), 'ko','MarkerFaceColor',[0 0.6 0],'MarkerSize',5);
            title(sprintf('Stage 1: %d / %d  (p_{01} → arc1)', i, size(arc1,1)));
            drawnow;

            % 写入 GIF
            write_gif_frame(gifName, frameIdx==1);
                        % 新增：黑背景 clean GIF
            cleanFrameIdx = cleanFrameIdx + 1;
            write_clean_gif_from_main(gifNameClean, cleanFrameIdx == 1, axRange);
        end
    end

    % ========= 阶段 2：优化 L4~L6，使 p_02 跟随 arc2 =========
    if ~isempty(arc2)
        disp('======== 阶段 2：拟合 arc2（p_02 → arc2） ========');
        y  = L(4:6);                 % 优化变量
        y_prev = y;                  % <<< 把"上一帧"放在外面
        delta  = 8*ones(3,1);        % 每步最大改动 (mm)；可调为 5~10 更稳
        w_sm   = 0.2;                % 轻微平滑权重
        w_var  = 0.02;               % （可选）均衡三腔的正则（越小越弱）
    
        % --- 热启动：先让 p02 对齐 arc2 的第一个点（即 P1），稳住起步 ---
        p2_target0 = arc2(1,:).';
        fun0  = @(y0) obj_stage2_pure(y0, L, p2_target0, y_prev, w_sm, w_var);
        nonl0 = @(yy) step_limit(yy, y_prev, delta);
        y = fmincon(fun0, y, [],[],[],[], lb, ub, nonl0, opts);
        L(4:6) = y;
        y_prev = y;   % <<< 只在求解完成后更新
    
        for i = 1:size(arc2,1)
            p2_target = arc2(i,:).';
    
            % 纯函数目标 + 硬步长约束（相对上一帧）
            fun   = @(yy) obj_stage2_pure(yy, L, p2_target, y_prev, w_sm, w_var);
            nonl  = @(yy) step_limit(yy, y_prev, delta);
    
            y = fmincon(fun, y, [],[],[],[], lb, ub, nonl, opts);
            L(4:6) = y;
            y_prev = y;   % <<< 只在这一帧求解完成后更新
    
            L_hist = [L_hist, L];   % 保存一帧
            frameIdx = frameIdx + 1;
            fprintf('Step %4d | L = [%6.2f %6.2f %6.2f | %6.2f %6.2f %6.2f]\n', frameIdx, L);

    
            % 可视化
            [~, p02] = fwk(L);
            redraw_scene(L, traj, arc1, arc2, P1, P2, axRange);
            plot3(p02(1), p02(2), p02(3), 'o', 'MarkerSize', 6, 'LineWidth', 1.2, 'Color',[0.6350 0.0780 0.1840]);
            plot3(arc2(i,1), arc2(i,2), arc2(i,3), 'ko','MarkerFaceColor',[0.4 0.4 0.4],'MarkerSize',5);
            title(sprintf('Stage 2: %d / %d  (p_{02} → arc2)', i, size(arc2,1)));
            drawnow;
    
            write_gif_frame(gifName, false);
                        % 新增：黑背景 clean GIF
            cleanFrameIdx = cleanFrameIdx + 1;
            write_clean_gif_from_main(gifNameClean, cleanFrameIdx == 1, axRange);
        end     
    end

    % ===== 只保存 L（给 main_control 用）=====
    L_plan = L_hist;   % 6xN
    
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
        q_15 = (L(1) + L(3))/2 - 45;
        q_16 = (L(2) + L(3))/2 - 45;

        q_24 = L(5) - 45;
        q_25 = L(6) - 45;
        q_26 = L(4) - 45;

        q(:,i) = [q_11; q_12; q_13; q_14 + q_24; q_15 + q_25; q_16 + q_26];

        % D = 11; % Geometry constant
        % 
        % % Segment lengths
        % ds_1 = (L(1) + L(2) + L(3)) / 3;
        % ds_2 = (L(4) + L(5) + L(6)) / 3;
        % 
        % % 计算曲率之前的安全检查
        % sum_L1 = sum(L(1:3));
        % sum_L2 = sum(L(4:6));
        % 
        % % 计算曲率项
        % term1 = sum(L(1:3).^2) - (L(1)*L(2) + L(2)*L(3) + L(3)*L(1));
        % term2 = sum(L(4:6).^2) - (L(4)*L(5) + L(5)*L(6) + L(6)*L(4));
        % 
        % % 确保项为非负
        % term1 = max(0, term1);
        % term2 = max(0, term2);
        % 
        % % 计算曲率
        % k_1 = 2 * sqrt(term1) / (D * sum_L1);
        % k_2 = 2 * sqrt(term2) / (D * sum_L2);
        % 
        % % 防止除零
        % k_1 = max(k_1, 1e-6);
        % k_2 = max(k_2, 1e-6);
        % 
        % % 计算方向角
        % phi_1 = atan2(3*(L(2)-L(3)), sqrt(3)*(L(2) + L(3) - 2*L(1)));
        % phi_2 = atan2(3*(L(5)-L(6)), sqrt(3)*(L(5) + L(6) - 2*L(4)));
        % 
        % % 计算弯曲角
        % theta_1 = k_1 * ds_1;
        % theta_2 = k_2 * ds_2;
        % 
        % q_11 = ds_1 + D * theta_1.*cos(pi/6 - phi_1) - 45;
        % q_12 = ds_1 + D * theta_1.*cos(pi/6 - phi_1 + 4*pi/3) - 45;
        % q_13 = ds_1 + D * theta_1.*cos(pi/6 - phi_1 + 2*pi/3) - 45;
        % 
        % q_14 = ds_1 + D * theta_1.*cos(pi/6 - phi_1 + pi) - 45;
        % q_15 = ds_1 + D * theta_1.*cos(pi/6 - phi_1 + 5*pi/3) - 45;
        % q_16 = ds_1 + D * theta_1.*cos(pi/6 - phi_1 + pi/3) - 45;
        % 
        % q_24 = ds_2 + D * theta_2.*cos(pi/2 - phi_2 + 2*pi/3) - 45;
        % q_25 = ds_2 + D * theta_2.*cos(pi/2 - phi_2 + 4*pi/3) - 45;
        % q_26 = ds_2 + D * theta_2.*cos(pi/2 - phi_2) - 45;
        % 
        % q_1 = q_11;
        % q_2 = q_12;
        % q_3 = q_13;
        % q_4 = q_14 + q_24;
        % q_5 = q_15 + q_25;
        % q_6 = q_16 + q_26;
        % 
        % % 存储到 q
        % q(:,i) = [q_1; q_2; q_3; q_4; q_5; q_6];
       % ===== 像 L 一样，每帧打一行 =====
        fprintf('Step %4d | q = [%8.3f %8.3f %8.3f | %8.3f %8.3f %8.3f] mm\n', ...
            i, q(1,i), q(2,i), q(3,i), q(4,i), q(5,i), q(6,i));
    end  

end


%% ========== 阶段 1 目标：只优化 L1~L3，使 p01 → arc1_i ==========
function f = obj_stage1_pure(x, L, p1_target, x_prev, w_sm, w_var)

    L_test = L;
    L_test(1:3) = x(:);

    [p01, ~] = fwk(L_test);

    % 位置误差
    pos = norm(p01 - p1_target)^2;

    % 和上一帧保持平滑
    sm = w_sm * norm(x(:) - x_prev(:))^2;

    % 避免三根杆差异过于极端
    eqv = w_var * var(x(:));

    f = pos + sm + eqv;

end
%% ========== 阶段 2 目标：只优化 L4~L6，使 p02 → arc2_i ==========
% ---- 纯函数版 Stage-2 目标：位置 + 平滑 + 均衡三腔（可选）----
function f = obj_stage2_pure(y, L, p2_target, y_prev, w_sm, w_var)
    L_test = L; L_test(4:6) = y(:);
    [~, p02] = fwk(L_test);

    pos  = norm(p02 - p2_target)^2;
    sm   = w_sm  * norm(y - y_prev)^2;
    eqv  = w_var * ( var(y) );        % 三腔差异过大时轻微惩罚（可置 0 关闭）

    f = pos + sm + eqv;
end

% ---- 硬步长约束：|y - y_prev| <= delta （逐分量）----
function [c,ceq] = step_limit(y, y_prev, delta)
    ceq = [];
    c = [ y - (y_prev + delta);       % y <= y_prev + delta
         -(y - (y_prev - delta)) ];   % y >= y_prev - delta
end

%% ========== 重绘：原轨迹 + arc1 + arc2 + P1/P2 + 本体 ==========
function redraw_scene(L, traj, arc1, arc2, P1, P2, axRange)
    fig = figure(520); clf(fig); hold on;

    % 整体轨迹（黑虚线）
    % plot3(traj(:,1), traj(:,2), traj(:,3), 'k--', 'LineWidth', 0.01);

    % arc1（绿色虚线）
    if ~isempty(arc1)
        plot3(arc1(:,1), arc1(:,2), arc1(:,3), '-', 'Color',[0.65 0.65 0.65], 'LineWidth', 1.5);
    end
    % arc2（蓝色虚线）
    if ~isempty(arc2)
        plot3(arc2(:,1), arc2(:,2), arc2(:,3), '-', 'Color',[0.65 0.65 0.65], 'LineWidth', 1.5);
    end

    % P1 / P2
    plot3(P1(1), P1(2), P1(3), 'ko', 'MarkerSize',4,'LineWidth',2);
    text(P1(1),P1(2),P1(3),'  P1','Color',[0 0.4470 0.7410],'FontWeight','bold');
    plot3(P2(1), P2(2), P2(3), 'ks', 'MarkerSize',4,'LineWidth',2);
    text(P2(1),P2(2),P2(3),'  P2','Color',[0.6350 0.0780 0.1840],'FontWeight','bold');

    % 画本体（使用你已有的函数）
    drawAnimation(L, axRange);

    xlabel('x [mm]'); ylabel('y [mm]'); zlabel('z [mm]');
    axis equal; box on; xlim([-axRange axRange]); ylim([-axRange axRange]); zlim([0 300]);
    % set(gca,'ydir','reverse');
    view([-493 6]); camproj('perspective');
    set(gcf,'color','w');
end

%% ========== 写 GIF 帧 ==========
function write_gif_frame(gifName, isFirst)
    frame = getframe(520);
    [im,map] = rgb2ind(frame2im(frame), 256);
    if isFirst
        imwrite(im, map, gifName, 'gif', 'LoopCount', inf, 'DelayTime', 0.05);
    else
        imwrite(im, map, gifName, 'gif', 'WriteMode', 'append', 'DelayTime', 0.05);
    end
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