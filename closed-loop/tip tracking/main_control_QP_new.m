function main_control_QP_new()
% 闭环：动捕(Tracker2) -> 位置/姿态/速度 -> task-space PD -> QP逆解 -> 串口下发
%
% 稳定版改进：
% 1) 下降段相关权重采用平滑切换，不再 hard switch
% 2) 固定 dref=[45;45] 改为动态 ds_ref，并限制其每步收缩速度
% 3) 对平均段长变化 E*dL 单独加约束，防止长度突然抽回
% 4) 加入时间连续项 ||dL - dL_prev||^2，减少控制方向突变
%
% 保留：
% - mocap 预测 + 平滑 + 坏帧降级
% - 段内平滑、两段同步、第二段偏置
% - 平均段长回缩项，但已经弱化并改为动态目标

clc; close all;

%% ========= 0) 用户参数 =========
cfg.serverIP   = '10.1.1.198';
cfg.rbID       = 1;
cfg.dt_ctrl    = 0.05;
cfg.usePlot    = true;
cfg.printEvery = 20;
cfg.printVec   = true;

% ===== 原有权重 =====
cfg.w_dls     = 1e-3;    % 原有小正则
cfg.w_smooth  = 1.0;     % 段内平滑（对 dL 差分）
cfg.w_track   = 1.0;     % 跟踪项
cfg.qp_disp   = 'off';

cfg.tip_z_offset_mm = 4.0;   % marker 比真实末端高 4 mm

cfg.w_seg_sync   = 3.0;      % 两段平均增长同步权重
cfg.seg2_penalty = 1.5;      % 第二段额外代价倍率

% ===== 在线QP相关 =====
cfg.w_step   = 1e-3;         % ||dL||^2
cfg.w_temp   = 0.08;         % ||dL - dL_prev||^2  时间连续性项

% 上升/平移时的平均长度回缩权重（很小）
cfg.w_len_up = 0.002;

% 明显下降时的最大回缩权重（比你原来的 0.20 小很多）
cfg.w_len_down_max = 0.03;

% 明显下降时的最大"惩罚继续增长"的权重（比你原来的 0.30 小很多）
cfg.w_dir_down_max = 0.03;

% 用参考切向 z 分量平滑识别下降段
% gamma = 0: 非下降；gamma = 1: 明显下降
cfg.desc_z_soft0 = 0.05;   % 开始激活下降逻辑的阈值（基于 -tau_z）
cfg.desc_z_soft1 = 0.25;   % 完全激活下降逻辑的阈值（基于 -tau_z）

% mocap->world 旋转
cfg.thetaZ_deg = 270;
cfg.alphaY_deg = -5;

% L 的边界
cfg.Lmin = 45.001 * ones(6,1);
cfg.Lmax = 150.000 * ones(6,1);

% 每周期增量限幅（mm/step）
cfg.dLmax = 1.0 * ones(6,1);

% 控制增益
cfg.Kp = diag([0.8, 0.8, 1.2]);
cfg.Kd = diag([0.08, 0.08, 0.1]);

% 动态正则
cfg.lambda0 = 1e-3;

% 一阶滤波（0~1，越小越平滑）
cfg.alpha_dL = 0.4;

% 误差阈值：小于则推进参考点
cfg.err_th = 3.5;  % mm(U: 2.5; K: 3.5; C: 3; H: 2;)

% ===== 动态 ds_ref（平均段长参考）=====
cfg.ds_ref_min      = [45;45];   % 最终最小目标
cfg.dsRefShrinkStep = 0.15;      % 每步最多缩多少 mm/step（慢缩）
cfg.dsRefGrowStep   = 0.60;      % 每步最多放宽多少 mm/step（快放宽）

% ===== E*dL（平均段长变化）单独限速 =====
cfg.ds_shrink_max_flat = 0.03;   % 非下降时，几乎不允许平均段长突然缩短
cfg.ds_shrink_max_desc = 0.15;   % 明显下降时，平均段长最多缩短这么多
cfg.ds_grow_max        = 0.35;   % 平均段长增长上限

% ===== mocap 预测 + 平滑参数 =====
cfg.maxPosJump_mm      = 25.0;   % 相对预测位置允许的最大跳变
cfg.maxMeasSpeed_mm_s  = 250.0;  % 相对预测位置估计出来的最大速度
cfg.beta_pos_valid     = 0.35;   % 正常有效测量时的位置融合权重
cfg.beta_pos_reacq     = 0.20;   % 重捕获后前几帧的位置融合权重
cfg.beta_vel           = 0.25;   % 速度低通融合权重
cfg.vel_decay_lost     = 0.85;   % 丢帧时速度衰减
cfg.reacqBlendFrames   = 5;      % 重捕获后保守融合帧数
cfg.freezeAfterBlind   = 4;      % 连续坏帧达到这个值后冻结控制
cfg.blindSlowdown      = 0.30;   % 短时坏帧时把 dp_des 缩小
cfg.maxBlindStop       = 20;     % 连续坏帧过多则安全退出

% 初始 L
L = 45 * ones(6,1);

% ===== 动态平均段长参考初始化 =====
ds_ref_state = meanSegLengths(L);

% ===== GIF / CSV logging =====
cfg.saveGif   = true;          % 改成 true
cfg.gifFile   = 'plot.gif';
cfg.gifEvery  = 2;             % 每 2 个控制步存 1 帧
cfg.gifDelay  = cfg.dt_ctrl;   % gif 每帧显示时间

cfg.saveTrajGif      = true;                    % 新增：透明轨迹 GIF
cfg.trajGifFile      = 'plot_traj_trans.gif';  % 新文件名
cfg.trajGifBgColor   = [1 0 1];                % 洋红背景，后面设为透明

cfg.saveCSV     = true;
cfg.csvPosFile  = 'meas_points_stable.csv';
cfg.csvErrFile  = 'tracking_error_stable.csv';
cfg.csvQuatFile = 'tip_orientation_stable.csv';

%% ========= 1) 读取参考轨迹 =========
if exist('viaPointData_K_.mat','file')
    S = load('viaPointData_K_.mat','viaPoint');
    viaPoint = S.viaPoint;
else
    error('没找到 viaPointData_K_.mat');
end
Nref = size(viaPoint,2);
kref = 1;

%% ========= 2) 初始化动捕 =========
mocap = mocap_init(cfg); %#ok<NASGU>
cleanupObj = onCleanup(@() mocap_close()); %#ok<NASGU>

%% ========= 3) 画图 =========
if cfg.usePlot
    hFig = figure('Name','Closed-loop Tracking (Stable Version)', ...
                  'Color','w', ...
                  'Position',[100 100 1200 520]);
    clf;

    axTraj = subplot(1,2,1); hold(axTraj,'on'); box(axTraj,'on'); axis(axTraj,'equal');
    xlim(axTraj,[-150 150]);
    ylim(axTraj,[-150 150]);
    zlim(axTraj,[0 300]);
    plot3(axTraj, viaPoint(1,:), viaPoint(2,:), viaPoint(3,:), 'r--','LineWidth',1.2);
    hMeas = plot3(axTraj, NaN,NaN,NaN,'b-','LineWidth',1.5);
    hRef  = plot3(axTraj, NaN,NaN,NaN,'ko','MarkerFaceColor','k');
    xlabel(axTraj,'x [mm]'); ylabel(axTraj,'y [mm]'); zlabel(axTraj,'z [mm]');
    title(axTraj,'Reference vs Measured (filtered)');
    view(axTraj,[297 33]);   % 原 plot.gif 继续保持这个视角
    
    axErr = subplot(1,2,2); hold(axErr,'on'); grid(axErr,'on'); box(axErr,'on');
    hErr = plot(axErr, NaN,NaN,'LineWidth',1.5);
    xlabel(axErr,'t [s]'); ylabel(axErr,'||e|| [mm]');
    title(axErr,'Tracking Error');
end

trajGifInitialized = false;

if cfg.usePlot && isfield(cfg,'saveTrajGif') && cfg.saveTrajGif
    if exist(cfg.trajGifFile, 'file')
        delete(cfg.trajGifFile);
    end

    % 专门给"透明 + 无坐标系 + 新视角"GIF 用的 figure
    hFigTrajGif = figure('Name','Trajectory Transparent GIF', ...
                         'Color', cfg.trajGifBgColor, ...
                         'Position', [150 150 700 700]);
    clf;

    axTrajGif = axes('Parent', hFigTrajGif, ...
                     'Position', [0 0 1 1], ...
                     'Color', cfg.trajGifBgColor);
    hold(axTrajGif,'on');
    axis(axTrajGif,'equal');
    xlim(axTrajGif,[-150 150]);
    ylim(axTrajGif,[-150 150]);
    zlim(axTrajGif,[0 300]);

    % 新 GIF 的内容
    hGifPath = plot3(axTrajGif, viaPoint(1,:), viaPoint(2,:), viaPoint(3,:), ...
                     'r--','LineWidth',1.2);
    hGifMeas = plot3(axTrajGif, NaN,NaN,NaN, 'w-','LineWidth',2);
    hGifRef  = plot3(axTrajGif, NaN,NaN,NaN, 'ko','MarkerFaceColor','k');

    % 不要坐标系
    axis(axTrajGif,'off');

    % 新 GIF 视角
    view(axTrajGif,[297 33]);
end

%% ========= 4) 主闭环 =========
log.t         = [];
log.p         = [];   % filtered position used by controller
log.p_raw     = [];   % raw mocap position
log.p_pred    = [];   % predictor output
log.pref      = [];
log.e         = [];
log.v         = [];   % filtered velocity used by controller
log.eul       = [];
log.q         = [];   % quaternion [w x y z]
log.dir       = [];   % tip z-axis in world
log.L         = [];
log.ds        = [];   % [ds1; ds2]
log.ds_ref    = [];
log.dL        = [];   % filtered dL actually applied
log.kref      = [];
log.gammaDesc = [];
log.tauz      = [];
log.desc      = [];   % 是否下降段（0/1）
log.measValid = [];
log.blindCnt  = [];

dL_filt = zeros(6,1);

% ===== mocap 预测/平滑状态 =====
filt.isInit   = false;
filt.p_est    = zeros(3,1);
filt.v_est    = zeros(3,1);
filt.q_est    = [1;0;0;0];
filt.eul_est  = zeros(3,1);
filt.dir_est  = [0;0;1];
filt.blindCnt = 0;
filt.reacqCnt = 0;

t0 = tic;
lastCtrlTime = 0;

fprintf('\n===== START CLOSED-LOOP (STABLE VERSION) =====\n');
fprintf('Ref points: %d | dt_ctrl=%.3f s | rbID=%d\n', Nref, cfg.dt_ctrl, cfg.rbID);

kCtrl = 0;

gifInitialized = false;
trajGifInitialized = false;

if cfg.usePlot && isfield(cfg,'saveGif') && cfg.saveGif
    if exist(cfg.gifFile, 'file')
        delete(cfg.gifFile);
    end
end

if cfg.usePlot && isfield(cfg,'saveTrajGif') && cfg.saveTrajGif
    if exist(cfg.trajGifFile, 'file')
        delete(cfg.trajGifFile);
    end
end

while true
    % --- 控制周期节拍 ---
    tNow = toc(t0);
    if (tNow - lastCtrlTime) < cfg.dt_ctrl
        pause(0.001);
        continue;
    end
    lastCtrlTime = tNow;

    dt = cfg.dt_ctrl;

    % --- 读取动捕原始数据 ---
    [p_meas, q_meas, eul_meas_deg, ~, ~, ok] = read_tracker2_state(cfg);

    % --- 初始化滤波器：等第一帧有效数据 ---
    if ~filt.isInit
        if ~ok || any(~isfinite(p_meas))
            fprintf('[WAIT] waiting for first valid mocap frame...\n');
            pause(0.01);
            continue;
        end

        filt.isInit   = true;
        filt.p_est    = p_meas;
        filt.v_est    = zeros(3,1);
        filt.q_est    = q_meas(:);
        filt.eul_est  = eul_meas_deg(:);

        R_init = quat2rotm_local(filt.q_est.');
        filt.dir_est = R_init(:,3);

        filt.blindCnt = 0;
        filt.reacqCnt = 0;
    end

    % ===== 先做一步预测 =====
    p_pred = filt.p_est + filt.v_est * dt;
    v_pred = filt.v_est;

    % ===== 测量有效性判定 =====
    measValid = ok && all(isfinite(p_meas));

    if measValid
        posJump   = norm(p_meas - p_pred);
        measSpeed = posJump / max(dt, 1e-6);

        if posJump > cfg.maxPosJump_mm || measSpeed > cfg.maxMeasSpeed_mm_s
            measValid = false;
        end
    else
        posJump   = NaN;
        measSpeed = NaN;
    end

    wasBlind = filt.blindCnt > 0;

    % ===== 融合 / 丢失补偿 =====
    if measValid
        if wasBlind
            filt.reacqCnt = cfg.reacqBlendFrames;
        end
        filt.blindCnt = 0;

        if filt.reacqCnt > 0
            beta_p = cfg.beta_pos_reacq;
            filt.reacqCnt = filt.reacqCnt - 1;
        else
            beta_p = cfg.beta_pos_valid;
        end

        % 位置融合
        p_est_new = beta_p * p_meas + (1 - beta_p) * p_pred;

        % 用滤波后位置差分更新速度，再做低通
        v_from_pos = (p_est_new - filt.p_est) / max(dt, 1e-6);
        v_est_new  = cfg.beta_vel * v_from_pos + (1 - cfg.beta_vel) * filt.v_est;

        % 姿态先采用"有效测量直接更新，坏帧保持"
        filt.q_est   = q_meas(:);
        filt.eul_est = eul_meas_deg(:);
        R_tmp        = quat2rotm_local(filt.q_est.');
        filt.dir_est = R_tmp(:,3);

    else
        filt.blindCnt = filt.blindCnt + 1;

        % 丢帧/坏帧时：只做预测，速度逐步衰减
        p_est_new = p_pred;
        v_est_new = cfg.vel_decay_lost * v_pred;

        if mod(filt.blindCnt, 5) == 1
            fprintf('[WARN] bad mocap frame | blindCnt=%d | posJump=%.2f | measSpeed=%.2f\n', ...
                filt.blindCnt, posJump, measSpeed);
        end
    end

    filt.p_est = p_est_new;
    filt.v_est = v_est_new;

    % ===== 控制器统一使用滤波后的状态 =====
    p          = filt.p_est;
    v          = filt.v_est;
    q_wxyz     = filt.q_est(:).';
    eulZYX_deg = filt.eul_est(:);
    dir_w      = filt.dir_est(:);

    % --- 当前参考点 ---
    p_ref = viaPoint(:,kref);
    e = p_ref - p;

    % --- 只有测量有效时才推进参考点，避免盲追 ---
    if measValid && norm(e) < cfg.err_th && kref < Nref
        kref = kref + 1;
        p_ref = viaPoint(:,kref);
        e = p_ref - p;
    end

    % --- 当前参考切向及平滑下降系数 ---
    tau_ref = getRefTangent_local(viaPoint, kref);
    tau_z   = tau_ref(3);
    gammaDesc = descBlend_local(tau_z, cfg);

    % --- 动态更新平均段长参考 ds_ref ---
    ds_cur = meanSegLengths(L);
    ds_ref_state = updateDsRef_local(ds_ref_state, ds_cur, gammaDesc, cfg);

    % --- Task-space PD ---
    u = cfg.Kp * e - cfg.Kd * v;
    dp_des = u * dt;
    dp_des = clampVec(dp_des, 12.0);

    % --- 短时坏帧降速 / 长时坏帧冻结 ---
    if filt.blindCnt >= cfg.freezeAfterBlind
        dp_des = zeros(3,1);
    elseif filt.blindCnt > 0
        dp_des = cfg.blindSlowdown * dp_des;
    end

    % --- Jacobian ---
    J = numJacobian(@fwk_tip, L, 1e-4);

    % 条件数监控 + 动态正则
    svals = svd(J);
    condJ = svals(1)/max(svals(end),1e-9);
    lambda = cfg.lambda0 * min(max(condJ/50, 1), 50);

    % === QP求解 ===
    [dL, qpInfo] = solveIncrementQP_stable( ...
        L, dL_filt, J, dp_des, viaPoint, kref, Nref, ds_ref_state, cfg, lambda);

    % --- 一阶滤波 ---
    dL_filt = cfg.alpha_dL * dL + (1-cfg.alpha_dL) * dL_filt;

    % --- 再次做边界保护 ---
    lb = max(-cfg.dLmax, cfg.Lmin - L);
    ub = min( cfg.dLmax, cfg.Lmax - L);
    dL_filt = min(max(dL_filt, lb), ub);

    L_cmd = L + dL_filt;

    margin = 2.0;
    nearMax = any(L_cmd >= cfg.Lmax - margin);
    nearMin = any(L_cmd <= cfg.Lmin + margin);

    if nearMax || nearMin
        dL_filt = 0.3 * dL_filt;
        dL_filt = min(max(dL_filt, lb), ub);
        L_cmd = L + dL_filt;
    end

    L_cmd = min(max(L_cmd, cfg.Lmin), cfg.Lmax);

    % ======= DEBUG PRINT =======
    kCtrl = kCtrl + 1;
    if mod(kCtrl, cfg.printEvery) == 0
        ndp = norm(dp_des);
        ndL = norm(dL);
        nLf = norm(dL_filt);

        hitMin = any(L_cmd <= cfg.Lmin + 1e-6);
        hitMax = any(L_cmd >= cfg.Lmax - 1e-6);

        ds_cmd  = meanSegLengths(L_cmd);
        ds_step = meanSegLengths(dL);

        fprintf(['[DBG] t=%.3f s | kref=%d/%d | gamma=%.2f | tau_z=%.3f | desc=%d | measValid=%d | blind=%d | ' ...
                 'condJ=%.2e | lambda=%.2e | ||dp||=%.3f | ||dL||=%.3f | ||dL_f||=%.3f | ' ...
                 'L[min,max]=[%.2f, %.2f] | sat=[%d %d]\n'], ...
                tNow, kref, Nref, qpInfo.gammaDesc, qpInfo.tau_z, qpInfo.isDescending, ...
                measValid, filt.blindCnt, condJ, lambda, ndp, ndL, nLf, ...
                min(L_cmd), max(L_cmd), hitMin, hitMax);

        fprintf(['   ds_cur=[%.3f %.3f] | ds_ref=[%.3f %.3f] | ds_step=[%.3f %.3f] | ' ...
                 'ds_lim=[-%.3f,+%.3f] | activeLB=%d activeUB=%d\n'], ...
                ds_cur(1), ds_cur(2), ...
                ds_ref_state(1), ds_ref_state(2), ...
                ds_step(1), ds_step(2), ...
                qpInfo.ds_shrink_max, qpInfo.ds_grow_max, ...
                qpInfo.activeLB, qpInfo.activeUB);

        if cfg.printVec
            fprintf('   L_cmd = [%.2f %.2f %.2f %.2f %.2f %.2f]\n', ...
                L_cmd(1),L_cmd(2),L_cmd(3),L_cmd(4),L_cmd(5),L_cmd(6));
        end
    end

    % --- 连续丢失过久：安全退出 ---
    if filt.blindCnt >= cfg.maxBlindStop
        fprintf('[SAFE STOP] mocap invalid for too long (blindCnt=%d).\n', filt.blindCnt);
        break;
    end

    % --- 下发到 Arduino（绝对步数） ---
    q_cmd = L_to_q_mm(L_cmd);
    steps = q_to_steps(q_cmd);
    send_serial_data(steps);

    % --- 状态更新 ---
    L = L_cmd;

    % --- 日志 ---
    log.t(end+1,1)         = tNow;
    log.p(:,end+1)         = p;
    log.p_raw(:,end+1)     = p_meas;
    log.p_pred(:,end+1)    = p_pred;
    log.pref(:,end+1)      = p_ref;
    log.e(:,end+1)         = e;
    log.v(:,end+1)         = v;
    log.eul(:,end+1)       = eulZYX_deg(:);
    log.q(:,end+1)         = q_wxyz(:);
    log.dir(:,end+1)       = dir_w(:);
    log.L(:,end+1)         = L;
    log.ds(:,end+1)        = meanSegLengths(L);
    log.ds_ref(:,end+1)    = ds_ref_state;
    log.dL(:,end+1)        = dL_filt;
    log.kref(end+1,1)      = kref;
    log.gammaDesc(end+1,1) = qpInfo.gammaDesc;
    log.tauz(end+1,1)      = qpInfo.tau_z;
    log.desc(end+1,1)      = qpInfo.isDescending;
    log.measValid(end+1,1) = measValid;
    log.blindCnt(end+1,1)  = filt.blindCnt;

    % --- 可视化 ---
    if cfg.usePlot && mod(numel(log.t),2)==0
        % ===== 原来的主窗口 =====
        set(hMeas,'XData',log.p(1,:),'YData',log.p(2,:),'ZData',log.p(3,:));
        set(hRef,'XData',p_ref(1),'YData',p_ref(2),'ZData',p_ref(3));
        set(hErr,'XData',log.t,'YData',vecnorm(log.e,2,1));
    
        % ===== 新透明轨迹窗口 =====
        if cfg.saveTrajGif
            set(hGifMeas,'XData',log.p(1,:),'YData',log.p(2,:),'ZData',log.p(3,:));
            set(hGifRef,'XData',p_ref(1),'YData',p_ref(2),'ZData',p_ref(3));
        end
    
        drawnow;
    
        % ===== 原 plot.gif：完全不动 =====
        if cfg.saveGif && mod(numel(log.t), cfg.gifEvery) == 0
            frame = getframe(hFig);
            im = frame2im(frame);
            [A, map] = rgb2ind(im, 256);
    
            if ~gifInitialized
                imwrite(A, map, cfg.gifFile, 'gif', ...
                    'LoopCount', inf, ...
                    'DelayTime', cfg.gifDelay);
                gifInitialized = true;
            else
                imwrite(A, map, cfg.gifFile, 'gif', ...
                    'WriteMode', 'append', ...
                    'DelayTime', cfg.gifDelay);
            end
        end
    
        % ===== 新 plot_traj_trans.gif =====
        if cfg.saveTrajGif && mod(numel(log.t), cfg.gifEvery) == 0
            trajGifInitialized = appendTransparentGifFrame( ...
                axTrajGif, cfg.trajGifFile, cfg.gifDelay, cfg.trajGifBgColor, trajGifInitialized);
        end
    end

    % --- 退出条件 ---
    if kref >= Nref && norm(e) < cfg.err_th
        fprintf('Reached final ref point with error %.2f mm.\n', norm(e));
        break;
    end
end

% ===== 结束后补存最后一帧 =====
if cfg.usePlot && cfg.saveGif
    drawnow;
    frame = getframe(hFig);
    im = frame2im(frame);
    [A, map] = rgb2ind(im, 256);

    if ~gifInitialized
        imwrite(A, map, cfg.gifFile, 'gif', ...
            'LoopCount', inf, ...
            'DelayTime', cfg.gifDelay);
    else
        imwrite(A, map, cfg.gifFile, 'gif', ...
            'WriteMode', 'append', ...
            'DelayTime', cfg.gifDelay);
    end

    fprintf('[SAVE] GIF saved to %s\n', cfg.gifFile);
end

if cfg.usePlot && cfg.saveTrajGif
    drawnow;
    trajGifInitialized = appendTransparentGifFrame( ...
        axTrajGif, cfg.trajGifFile, cfg.gifDelay, cfg.trajGifBgColor, trajGifInitialized);

    fprintf('[SAVE] Transparent trajectory GIF saved to %s\n', cfg.trajGifFile);
end

save('log_closedloop_stable.mat','log');
fprintf('Saved log to log_closedloop_stable.mat\n');

if isfield(cfg,'saveCSV') && cfg.saveCSV
    err_mm = vecnorm(log.e, 2, 1).';

    % ---- 1) measured / ref / error ----
    Tpos = table( ...
        log.t(:), ...
        log.p(1,:).', log.p(2,:).', log.p(3,:).', ...
        log.pref(1,:).', log.pref(2,:).', log.pref(3,:).', ...
        err_mm, ...
        log.gammaDesc(:), ...
        log.measValid(:), log.blindCnt(:), ...
        'VariableNames', {'t_s','x','y','z','x_ref','y_ref','z_ref','err_mm','gamma_desc','meas_valid','blind_cnt'} );
    writetable(Tpos, cfg.csvPosFile);

    % ---- 2) tracking error only ----
    Terr = table( ...
        log.t(:), err_mm, log.gammaDesc(:), log.measValid(:), log.blindCnt(:), ...
        'VariableNames', {'t_s','err_mm','gamma_desc','meas_valid','blind_cnt'} );
    writetable(Terr, cfg.csvErrFile);

    % ---- 3) tip orientation / quaternion ----
    Tquat = table( ...
        log.t(:), ...
        log.p(1,:).', log.p(2,:).', log.p(3,:).', ...
        log.pref(1,:).', log.pref(2,:).', log.pref(3,:).', ...
        log.dir(1,:).', log.dir(2,:).', log.dir(3,:).', ...
        log.q(1,:).', log.q(2,:).', log.q(3,:).', log.q(4,:).', ...
        log.eul(1,:).', log.eul(2,:).', log.eul(3,:).', ...
        'VariableNames', { ...
            't_s', ...
            'x','y','z', ...
            'x_ref','y_ref','z_ref', ...
            'dir_x','dir_y','dir_z', ...
            'qw','qx','qy','qz', ...
            'yaw_deg','pitch_deg','roll_deg'} );
    writetable(Tquat, cfg.csvQuatFile);

    fprintf('[SAVE] POS CSV: %s | ERR CSV: %s | QUAT CSV: %s\n', ...
        cfg.csvPosFile, cfg.csvErrFile, cfg.csvQuatFile);
end

end

%% ================= helper: solveIncrementQP_stable =================
function [dL, info] = solveIncrementQP_stable(L, dL_prev, J, dp_des, viaPoint, kref, Nref, ds_ref, cfg, lambda)
% 稳定版在线QP：
%
% 1) 跟踪项：      ||J*dL - dp_des||^2
% 2) 一步平滑项：  ||dL||^2
% 3) 时间连续项：  ||dL - dL_prev||^2
% 4) 段内差分项：  ||D*dL||^2
% 5) 两段同步项：  ||Cseg*dL||^2
% 6) 平均长度回缩：||E*dL + (E*L - ds_ref)||^2
% 7) 明显下降时，平滑激活"惩罚平均段长继续增长"
% 8) 显式限制平均段长变化：E*dL 的上下界

    wT     = cfg.w_track;
    wIntra = cfg.w_smooth;
    wStep  = cfg.w_step;
    wSync  = cfg.w_seg_sync;
    wReg   = cfg.w_dls;
    wTemp  = cfg.w_temp;

    % 段内差分矩阵
    D = [ 1 -1  0  0  0  0;
          0  1 -1  0  0  0;
          1  0 -1  0  0  0;
          0  0  0  1 -1  0;
          0  0  0  0  1 -1;
          0  0  0  1  0 -1 ];

    % 两段平均增长同步
    Cseg = [1/3 1/3 1/3 -1/3 -1/3 -1/3];

    % 第二段偏置
    Rseg = diag([1 1 1 cfg.seg2_penalty cfg.seg2_penalty cfg.seg2_penalty]);

    % 平均段长映射矩阵
    E = [1/3 1/3 1/3 0   0   0;
         0   0   0   1/3 1/3 1/3];

    ds_cur = E * L;

    % ===== 用参考切向 z 分量平滑识别下降段 =====
    tau_ref = getRefTangent_local(viaPoint, kref);
    tau_z   = tau_ref(3);
    gammaDesc = descBlend_local(tau_z, cfg);

    % 平滑切换的权重
    wLen = (1 - gammaDesc) * cfg.w_len_up + gammaDesc * cfg.w_len_down_max;
    wDir = gammaDesc * cfg.w_dir_down_max;

    % 平滑切换的平均段长收缩速度上限
    ds_shrink_max = (1 - gammaDesc) * cfg.ds_shrink_max_flat + gammaDesc * cfg.ds_shrink_max_desc;
    ds_grow_max   = cfg.ds_grow_max;

    % ===== 基础二次型 =====
    H_base = 2*( ...
          wT    *(J.'*J) ...
        + wIntra*(D.'*D) ...
        + wSync *(Cseg.'*Cseg) ...
        + (wStep + wTemp + lambda)*eye(6) ...
        + wReg  *Rseg ...
        + wLen  *(E.'*E) );

    f_base = ...
        -2*wT*(J.'*dp_des) ...
        -2*wTemp*dL_prev ...
        + 2*wLen*(E.'*(ds_cur - ds_ref));

    H_base = (H_base + H_base.')/2;

    % dL 边界
    lb = max(-cfg.dLmax, cfg.Lmin - L);
    ub = min( cfg.dLmax, cfg.Lmax - L);

    opts = optimoptions('quadprog','Display',cfg.qp_disp);

    % ===== 增广变量 z = [dL; s], s in R^2 =====
    % s 用于近似 max(E*dL, 0)，在下降段平滑惩罚继续增长
    H = blkdiag(H_base, 2*wDir*eye(2));
    f = [f_base; 0; 0];

    % 约束：
    % 1) E*dL <= ds_grow_max
    % 2) E*dL >= -ds_shrink_max  <=>  -E*dL <= ds_shrink_max
    % 3) E*dL - s <= 0, s>=0
    Aineq = [ E,          zeros(2,2);
             -E,          zeros(2,2);
              E,         -eye(2)   ];
    bineq = [ ds_grow_max   * ones(2,1);
              ds_shrink_max * ones(2,1);
              zeros(2,1) ];

    lb_aug = [lb; 0; 0];
    ub_aug = [ub; inf; inf];

    [z, ~, exitflag] = quadprog(H, f, Aineq, bineq, [], [], lb_aug, ub_aug, [], opts);

    if exitflag <= 0 || any(isnan(z))
        dL = zeros(6,1);
    else
        dL = z(1:6);
    end

    info.gammaDesc    = gammaDesc;
    info.tau_z        = tau_z;
    info.isDescending = gammaDesc > 0.5;
    info.ds_shrink_max = ds_shrink_max;
    info.ds_grow_max   = ds_grow_max;
    info.activeLB = sum(abs(dL - lb) < 1e-6);
    info.activeUB = sum(abs(dL - ub) < 1e-6);
end

%% ================= helper: 动态 ds_ref 更新 =================
function ds_ref_new = updateDsRef_local(ds_ref_old, ds_cur, gammaDesc, cfg)
% 目标：
% - 非下降时：让 ds_ref 快速跟到当前 ds_cur，避免回缩项干扰主跟踪
% - 下降时：目标逐渐朝 ds_ref_min 靠拢，但每步只允许慢速收缩

ds_goal = (1 - gammaDesc) * ds_cur + gammaDesc * cfg.ds_ref_min(:);

ds_ref_new = ds_ref_old(:);

for i = 1:2
    delta = ds_goal(i) - ds_ref_new(i);

    if delta >= 0
        step = min(delta, cfg.dsRefGrowStep);
    else
        step = max(delta, -cfg.dsRefShrinkStep);
    end

    ds_ref_new(i) = ds_ref_new(i) + step;
end

% 不允许低于最小参考
ds_ref_new = max(ds_ref_new, cfg.ds_ref_min(:));
end

%% ================= helper: 参考切向 =================
function tau = getRefTangent_local(viaPoint, kref)
N = size(viaPoint,2);

if N <= 1
    tau = [0;0;1];
    return;
end

if kref <= 1
    d = viaPoint(:,2) - viaPoint(:,1);
elseif kref >= N
    d = viaPoint(:,N) - viaPoint(:,N-1);
else
    d_prev = viaPoint(:,kref)   - viaPoint(:,kref-1);
    d_next = viaPoint(:,kref+1) - viaPoint(:,kref);
    d = d_prev + d_next;
    if norm(d) < 1e-12
        d = d_next;
    end
end

if norm(d) < 1e-12
    tau = [0;0;1];
else
    tau = d / norm(d);
end
end

%% ================= helper: 平滑下降识别 =================
function gamma = descBlend_local(tau_z, cfg)
% 输入 tau_z: 参考切向单位向量的 z 分量
% 下降时 tau_z < 0
% 用 x = -tau_z 做平滑激活

x0 = cfg.desc_z_soft0;
x1 = cfg.desc_z_soft1;

x = (-tau_z - x0) / max(x1 - x0, 1e-9);
x = min(max(x, 0), 1);

% smoothstep: 3x^2 - 2x^3
gamma = x * x * (3 - 2*x);
end

%% ================= helper: meanSegLengths =================
function ds = meanSegLengths(x)
x = x(:);
ds = [mean(x(1:3)); mean(x(4:6))];
end

%% ================= helper: mocap init/close =================
function mocap = mocap_init(cfg)
persistent isInit
if isempty(isInit) || ~isInit
    fprintf('Connecting XINGYING server %s ...\n', cfg.serverIP);
    ret = mXINGYING_Initialize(cfg.serverIP);
    if ret ~= 0
        error('mXINGYING_Initialize failed, ret=%d', ret);
    end
    dd = mXINGYING_GetDataDescriptions(); %#ok<NASGU>
    isInit = true;
end
mocap = true;
end

function mocap_close()
persistent isClosed
if isempty(isClosed) || ~isClosed
    try
        mXINGYING_Uninitialize();
    catch
    end
    isClosed = true;
    fprintf('XINGYING Uninitialized.\n');
end
end

%% ================= read tracker2 pose/vel =================
function [p_w, q_wxyz, eulZYX_deg, v_w, w_deg, ok] = read_tracker2_state(cfg)
% 返回：
%   p_w [3x1] world position (mm)
%   q_wxyz [1x4] quaternion (w x y z) in world
%   eulZYX_deg [3x1] yaw-pitch-roll in deg (ZYX)
%   v_w [3x1] linear velocity in world (mm/s)
%   w_deg [3x1] angular rate approx in deg/s (ZYX diff)

persistent lastP lastEul lastTs Rm2w

if isempty(Rm2w)
    Rz = rotZ(deg2rad(cfg.thetaZ_deg));
    Ry = rotY(deg2rad(cfg.alphaY_deg));
    Rm2w = Ry * Rz;
end
if isempty(lastP),   lastP   = [0;0;0]; end
if isempty(lastEul), lastEul = [0;0;0]; end
if isempty(lastTs),  lastTs  = NaN;     end

data = mXINGYING_GetLastFrameOfMocapData();
ok = false;

if ~isfield(data,'RigidBodies') || isempty(data.RigidBodies)
    p_w = lastP; q_wxyz=[1 0 0 0]; eulZYX_deg=lastEul; v_w=[0;0;0]; w_deg=[0;0;0];
    mXINGYING_FreeFrame(data);
    return;
end

rbIDs = [data.RigidBodies.ID];
idx = find(rbIDs == cfg.rbID, 1);

if isempty(idx)
    p_w = lastP; q_wxyz=[1 0 0 0]; eulZYX_deg=lastEul; v_w=[0;0;0]; w_deg=[0;0;0];
    mXINGYING_FreeFrame(data);
    return;
end

% mocap frame position
p_m = [data.RigidBodies(idx).x;
       data.RigidBodies(idx).y;
       data.RigidBodies(idx).z];

% mocap quaternion (x y z w)
qx = data.RigidBodies(idx).qx;
qy = data.RigidBodies(idx).qy;
qz = data.RigidBodies(idx).qz;
qw = data.RigidBodies(idx).qw;

% 转到 world
p_w = Rm2w * p_m;

% marker 高度补偿
p_w(3) = p_w(3) - cfg.tip_z_offset_mm;

R_m = quat2rotm_local([qw qx qy qz]);  % (w x y z) -> rotm
R_w = Rm2w * R_m;
q_wxyz = rotm2quat_local(R_w);

eulZYX_deg = rotm2eulZYX_deg(R_w);

% dt (s)
ts = double(data.iTimeStamp); % ms
if isnan(lastTs)
    dt = cfg.dt_ctrl;
else
    dt = max((ts - lastTs) / 1000.0, 1e-3);
end

v_w = (p_w - lastP) / dt;
w_deg = (eulZYX_deg - lastEul) / dt;

% update
lastP   = p_w;
lastEul = eulZYX_deg;
lastTs  = ts;

ok = true;
mXINGYING_FreeFrame(data);
end

%% ================= model + jacobian =================
function p = fwk_tip(L)
% 自包含的 fwk（只返回 tip position）
L = L(:);

D = 11;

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

R01 = rotZ(phi1) * rotY(th1) * rotZ(-phi1);

p12 = [ (1/k2)*(1-cos(th2))*cos(phi2);
        (1/k2)*(1-cos(th2))*sin(phi2);
        (1/k2)*sin(th2) ];

p = p01 + R01*p12;
end

function J = numJacobian(f, x, h)
x = x(:);
n = numel(x);
fx = f(x);
m = numel(fx);
J = zeros(m,n);
for i = 1:n
    dx = zeros(n,1);
    dx(i) = h;
    fp = f(x+dx);
    fm = f(x-dx);
    J(:,i) = (fp - fm) / (2*h);
end
end

%% ================= math helpers =================
function v = clampVec(v, vmax)
nv = norm(v);
if nv > vmax
    v = v * (vmax / nv);
end
end

function R = rotZ(a)
ca = cos(a); sa = sin(a);
R = [ ca -sa  0;
      sa  ca  0;
       0   0  1];
end

function R = rotY(a)
ca = cos(a); sa = sin(a);
R = [ ca  0  sa;
       0  1   0;
     -sa  0  ca];
end

function R = quat2rotm_local(q_wxyz)
% q = [w x y z]
w=q_wxyz(1); x=q_wxyz(2); y=q_wxyz(3); z=q_wxyz(4);
n = sqrt(w*w+x*x+y*y+z*z);
if n < 1e-12, R = eye(3); return; end
w=w/n; x=x/n; y=y/n; z=z/n;

R = [1-2*(y*y+z*z),   2*(x*y - z*w),   2*(x*z + y*w);
       2*(x*y + z*w), 1-2*(x*x+z*z),   2*(y*z - x*w);
       2*(x*z - y*w), 2*(y*z + x*w),   1-2*(x*x+y*y)];
end

function q = rotm2quat_local(R)
% return [w x y z]
tr = trace(R);
if tr > 0
    S = sqrt(tr + 1.0) * 2;
    w = 0.25 * S;
    x = (R(3,2) - R(2,3)) / S;
    y = (R(1,3) - R(3,1)) / S;
    z = (R(2,1) - R(1,2)) / S;
else
    if (R(1,1) > R(2,2)) && (R(1,1) > R(3,3))
        S = sqrt(1.0 + R(1,1) - R(2,2) - R(3,3)) * 2;
        w = (R(3,2) - R(2,3)) / S;
        x = 0.25 * S;
        y = (R(1,2) + R(2,1)) / S;
        z = (R(1,3) + R(3,1)) / S;
    elseif (R(2,2) > R(3,3))
        S = sqrt(1.0 + R(2,2) - R(1,1) - R(3,3)) * 2;
        w = (R(1,3) - R(3,1)) / S;
        x = (R(1,2) + R(2,1)) / S;
        y = 0.25 * S;
        z = (R(2,3) + R(3,2)) / S;
    else
        S = sqrt(1.0 + R(3,3) - R(1,1) - R(2,2)) * 2;
        w = (R(2,1) - R(1,2)) / S;
        x = (R(1,3) + R(3,1)) / S;
        y = (R(2,3) + R(3,2)) / S;
        z = 0.25 * S;
    end
end
q = [w x y z];
q = q / max(norm(q), 1e-12);
end

function eul_deg = rotm2eulZYX_deg(R)
yaw   = atan2(R(2,1), R(1,1));
pitch = atan2(-R(3,1), sqrt(R(3,2)^2 + R(3,3)^2));
roll  = atan2(R(3,2), R(3,3));
eul_deg = rad2deg([yaw; pitch; roll]);
end

function q = L_to_q_mm(L)
% L: 6x1, mm
% q: 6x1, mm

L = L(:);

q_11 = L(1) - 45;
q_12 = L(2) - 45;
q_13 = L(3) - 45;

q_14 = (L(1) + L(3))/2 - 45;
q_15 = (L(1) + L(2))/2 - 45;
q_16 = (L(2) + L(3))/2 - 45;

q_24 = L(4) - 45;
q_25 = L(5) - 45;
q_26 = L(6) - 45;

q_1 = q_11;
q_2 = q_12;
q_3 = q_13;
q_4 = q_14 + q_24;
q_5 = q_15 + q_25;
q_6 = q_16 + q_26;

q = [q_1; q_2; q_3; q_4; q_5; q_6];
end

function steps = q_to_steps(q_mm)
lead_mm       = 12;    % mm/rev
steps_per_rev = 3200;  % steps/rev
scale = steps_per_rev / lead_mm;

q_mm = q_mm(:);
steps = -round(q_mm * scale);    % keep your sign convention
end

function gifInitialized = appendTransparentGifFrame(axHandle, gifFile, delayTime, bgColor, gifInitialized)
    frame = getframe(axHandle);
    im = frame2im(frame);

    [A, map] = rgb2ind(im, 256);

    % 找最接近背景色的调色板索引
    bgAll = repmat(bgColor, size(map,1), 1);
    dist2 = sum((map - bgAll).^2, 2);
    [~, idx] = min(dist2);

    transparentIndex = idx - 1;   % GIF 透明索引是 0-based

    if ~gifInitialized
        imwrite(A, map, gifFile, 'gif', ...
            'LoopCount', inf, ...
            'DelayTime', delayTime, ...
            'TransparentColor', transparentIndex);
        gifInitialized = true;
    else
        imwrite(A, map, gifFile, 'gif', ...
            'WriteMode', 'append', ...
            'DelayTime', delayTime, ...
            'TransparentColor', transparentIndex);
    end
end