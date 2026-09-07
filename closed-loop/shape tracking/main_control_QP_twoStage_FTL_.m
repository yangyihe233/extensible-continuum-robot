function main_control_QP_twoStage_FTL(csvFile, planMat)
% Two-stage closed-loop FTL with QP solver
%
% Stage1: rbID=0, update L1:3 to track arc1 / p01
% Stage2: rbID=1, update L4:6 to track arc2 / p02
%
% Pure trajectory GIF version:
%   - Keeps the original QP control logic, kick logic, mocap logic, CSV logging.
%   - Keeps the main two-panel figure for real-time monitoring.
%   - Disables the original two-panel plot.gif saving.
%   - Adds a separate transparent GIF figure that records ONLY the measured trajectory.
%   - No coordinate axes, no Tracking Error subplot, no reference-point marker in the GIF.
%   - Uses gifX/gifY/gifZ arrays as the trajectory data source, not get(hGifMeas,'XData').
%
% Requires:
%   [p01,p02] = fwk(L)
%   send_serial_data(steps)
%   quadprog from Optimization Toolbox

clc; close all;

if nargin < 1 || isempty(csvFile), csvFile = 'trajectory_arc2.csv'; end
if nargin < 2 || isempty(planMat), planMat = 'traj_openloop.mat'; end

assert(isfile(csvFile), 'CSV not found: %s', csvFile);
assert(isfile(planMat), 'plan MAT not found: %s', planMat);
assert(exist('quadprog','file') == 2, 'quadprog not found. Optimization Toolbox is required.');

%% ========= cfg =========
cfg.serverIP   = '10.1.1.198';
cfg.dt_ctrl    = 0.05;
cfg.usePlot    = true;
cfg.printEvery = 5;

cfg.startStage = 1;
cfg.resumeMat  = 'resume_stage2.mat';

cfg.thetaZ_deg = 270;
cfg.alphaY_deg = 0;

cfg.rbID_stage1 = 0;
cfg.rbID_stage2 = 1;

cfg.p0_id0 = [];

% ===== control gains =====
cfg.Kp = diag([0.8, 0.8, 1.2]);
cfg.Kd = diag([0.08, 0.08, 0.10]);

cfg.Lmin = 45.000 * ones(6,1);
cfg.Lmax = 150.000 * ones(6,1);

cfg.dLmax = 3.0 * ones(6,1);
cfg.dLmax(4:6) = 10.0 * ones(3,1);

% 是否用 gamma 更新内部 L
% QP 版本建议先 false，更稳定、更直接
cfg.useGammaState = false;

% ===== QP weights =====
cfg.qp.w_track         = 1.0;     % ||J*dL - dp_des||^2
cfg.qp.w_step          = 1e-3;    % ||dL||^2
cfg.qp.w_time          = 0.35;    % ||dL - dL_prev||^2
cfg.qp.w_intra         = 0.50;    % ||D*dL||^2
cfg.qp.w_seg_sync      = 0.00;    % sequential two-stage: usually keep 0
cfg.qp.w_ds_ref        = 0.03;    % ||E*dL + E*L - ds_ref||^2
cfg.qp.w_down_suppress = 0.10;    % descending penalty

% 平均段长每周期变化限制
% row1 = segment1 average dL bound
% row2 = segment2 average dL bound
cfg.qp.avg_dL_up   = [1.5; 4.0];
cfg.qp.avg_dL_down = [-2.5; -5.0];

% 当目标 z 方向明显下降时，限制平均长度继续增长
cfg.qp.z_desc_th          = -0.05;
cfg.qp.avg_up_when_down   = 0.20;
cfg.qp.down_avg_target    = -0.10;

% 接近终点时增强 tracking
cfg.qp.endBoostStart = 0.85;
cfg.qp.endBoost      = 1.5;

% ===== motion gate =====
cfg.motion_v_th  = 0.5;
cfg.motion_dp_th = 0.02;
cfg.motion_N     = 2;

% ===== kick =====
cfg.kick_eps = 0.20;

cfg.err_th1 = 3;
cfg.err_th2 = 3;

% ===== original two-panel GIF disabled =====
cfg.saveGif     = false;
cfg.gifFile     = 'plot.gif';
cfg.gifEvery    = 2;

% ===== pure trajectory transparent GIF =====
cfg.saveTrajGif      = true;
cfg.trajGifFile      = 'traj_only.gif';
cfg.trajGifEvery     = 2;
cfg.trajGifBgColor   = [1 0 1];        % magenta background -> transparent in GIF
cfg.trajGifView      = [-90 10];
cfg.trajGifPosition  = [150 150 520 520];
cfg.trajGifLineWidth = 2.2;

cfg.saveCSV     = true;
cfg.csvPosFile  = 'meas_points.csv';
cfg.csvErrFile  = 'tracking_error.csv';

% Stage2 short QP kick
cfg.kick2_maxSteps   = 10;
cfg.kick2_dLmax      = 1.0;
cfg.kick2_err_stop   = 1.0;
cfg.kick2_gain       = 1.6;

%% ========= 1) read trajectory =========
trajAll = readmatrix(csvFile);

P1 = trajAll(end-1,:).';
P2 = trajAll(end,:).';
traj = trajAll(1:end-2,:);

[~, idxSplit] = min(vecnorm(traj.' - P1, 2, 1));

arc1 = traj(1:idxSplit, :);
arc2 = traj(idxSplit+1:end, :);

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

N1 = size(arc1,1);
N2 = size(arc2,1);

%% ========= 2) load open-loop plan =========
S = load(planMat);
L_plan = pick_6xN_numeric(S);

fprintf('[PLAN] loaded %s (%dx%d)\n', planMat, size(L_plan,1), size(L_plan,2));

Nplan = size(L_plan,2);
N1p = min(N1, Nplan);
N2p = min(N2, max(Nplan - N1p, 0));

plan1 = L_plan(:, 1:N1p);

plan2 = [];
if N2p > 0
    plan2 = L_plan(:, N1p+1 : N1p+N2p);
end

%% ========= 3) mocap init =========
mocap_init(cfg);
cleanupObj = onCleanup(@() mocap_close()); %#ok<NASGU>

%% ========= 4) init state =========
L = cfg.Lmin;
L_sent = L;

stage = 1;
k1 = 1;
k2 = 1;

p_last = [];
ctrlEnabled = false;

kicked_stage1 = false;
kicked_stage2 = false;

p0_stage1_kick = [];
p0_stage2_kick = [];

stage1_calib_done = false;
stage2_calib_done = false;

motionCnt = 0;

% QP temporal smooth state
dL_prev_full = zeros(6,1);

t0 = tic;
lastCtrlTime = 0;
kCtrl = 0;

fprintf('\n==== START TWO-STAGE QP CLOSED-LOOP ====\n');
fprintf('arc1=%d pts rbID=%d | arc2=%d pts rbID=%d | dt=%.3f\n', ...
    N1, cfg.rbID_stage1, N2, cfg.rbID_stage2, cfg.dt_ctrl);

%% ========= resume stage2 =========
if cfg.startStage == 2
    assert(isfile(cfg.resumeMat), 'resume MAT not found: %s', cfg.resumeMat);
    R = load(cfg.resumeMat, 'L_stage1_final');

    L = R.L_stage1_final;
    L_stage1_final = L;

    stage = 2;
    kicked_stage1 = true;
    kicked_stage2 = false;

    ctrlEnabled = false;
    k2 = 1;
    p_last = [];

    dL_prev_full(:) = 0;

    send_L_as_steps(L);
    L_sent = L;

    fprintf('[RESUME] Start from Stage2. L=[%.2f %.2f %.2f | %.2f %.2f %.2f]\n', L);
end

%% ========= 5) main plot =========
hFigMain = [];
axTraj = [];
axErr  = [];
hMeas  = [];
hRef   = [];
hErr   = [];
tHist  = [];
eHist  = [];

if cfg.usePlot
    hFigMain = figure('Name','Two-stage FTL QP');
    clf(hFigMain);

    axTraj = subplot(1,2,1,'Parent',hFigMain);
    hold(axTraj,'on'); box(axTraj,'on'); axis(axTraj,'equal');
    xlim(axTraj,[-150 150]); ylim(axTraj,[-150 150]); zlim(axTraj,[0 300]);

    plot3(axTraj,traj(:,1),traj(:,2),traj(:,3),'k--','LineWidth',0.5);
    plot3(axTraj,arc1(:,1),arc1(:,2),arc1(:,3),'--','LineWidth',1.2);
    plot3(axTraj,arc2(:,1),arc2(:,2),arc2(:,3),'--','LineWidth',1.2);

    plot3(axTraj,P1(1),P1(2),P1(3),'o','LineWidth',2);
    text(axTraj,P1(1),P1(2),P1(3),' P1');

    plot3(axTraj,P2(1),P2(2),P2(3),'o','LineWidth',2);
    text(axTraj,P2(1),P2(2),P2(3),' P2');

    hMeas = plot3(axTraj,NaN,NaN,NaN,'b-','LineWidth',1.5);
    hRef  = plot3(axTraj,NaN,NaN,NaN,'ko','MarkerFaceColor','k');

    xlabel(axTraj,'x'); ylabel(axTraj,'y'); zlabel(axTraj,'z');
    view(axTraj,[-60 33]);

    axErr = subplot(1,2,2,'Parent',hFigMain);
    hold(axErr,'on'); grid(axErr,'on'); box(axErr,'on');
    hErr = plot(axErr,NaN,NaN,'LineWidth',1.5);
    xlabel(axErr,'t [s]');
    ylabel(axErr,'||e|| [mm]');
    title(axErr,'Tracking Error');
end

if cfg.usePlot && cfg.saveGif
    if exist(cfg.gifFile,'file')
        delete(cfg.gifFile);
    end
end

%% ========= 5b) pure trajectory GIF init =========
trajGifInitialized = false;
gifX = [];
gifY = [];
gifZ = [];
lastGifStage = NaN;

hFigTrajGif = [];
axTrajGif   = [];
hGifMeas    = [];

if isfield(cfg,'saveTrajGif') && cfg.saveTrajGif
    if exist(cfg.trajGifFile, 'file')
        delete(cfg.trajGifFile);
    end

    hFigTrajGif = figure( ...
        'Name', 'Pure Trajectory Transparent GIF', ...
        'Color', cfg.trajGifBgColor, ...
        'Position', cfg.trajGifPosition, ...
        'MenuBar', 'none', ...
        'ToolBar', 'none');

    set(hFigTrajGif, 'InvertHardcopy', 'off');
    clf(hFigTrajGif);

    axTrajGif = axes('Parent', hFigTrajGif, ...
                     'Position', [0 0 1 1], ...
                     'Color', cfg.trajGifBgColor, ...
                     'Visible', 'off');

    hold(axTrajGif, 'on');
    axis(axTrajGif, 'equal');
    axis(axTrajGif, 'off');
    xlim(axTrajGif, [-150 150]);
    ylim(axTrajGif, [-150 150]);
    zlim(axTrajGif, [0 300]);
    view(axTrajGif, cfg.trajGifView);

    % 纯轨迹 GIF：只画实时测量轨迹，不画参考轨迹、不画坐标轴、不画 error subplot。
    hGifMeas = plot3(axTrajGif, NaN, NaN, NaN, ...
        'b-', 'LineWidth', cfg.trajGifLineWidth);

    drawnow;
end

%% ========= logs =========
log_t     = [];
log_tsms  = [];
log_stage = [];
log_rbID  = [];
log_p     = [];
log_pref  = [];
log_err   = [];

%% ========= 6) main loop =========
while true

    tNow = toc(t0);

    if (tNow - lastCtrlTime) < cfg.dt_ctrl
        pause(0.001);
        continue;
    end

    lastCtrlTime = tNow;
    kCtrl = kCtrl + 1;

    %% ===== read mocap and stage reference =====
    if stage == 1
        rbID = cfg.rbID_stage1;

        [p, v, ok, ts] = read_tracker2_pv(cfg, rbID);
        if ~ok, continue; end

        if isempty(p_last), p_last = p; end

        if k1 == 1
            k1 = nearestIdx(arc1, p);
            fprintf('[ALIGN] Stage1 k1=%d/%d\n', k1, N1);
        end

        p_ref = arc1(k1,:).';

        %% ===== Stage1 open-loop kick =====
        if ~kicked_stage1
            idxFirstMove = find_first_move(plan1(1:3,:), cfg.kick_eps);
            idxKick = max(k1, idxFirstMove);
            idxKick = min(idxKick, size(plan1,2));

            L_kick = plan1(:, idxKick);

            L = L_kick;
            send_L_as_steps(L);
            L_sent = L;

            k1 = min(max(idxKick,1), N1);
            p_ref = arc1(k1,:).';

            p0_stage1_kick = arc1(k1,:).';
            stage1_calib_done = false;

            kicked_stage1 = true;
            ctrlEnabled = false;
            motionCnt = 0;
            p_last = p;

            dL_prev_full(:) = 0;

            fprintf('[KICK] Stage1 idxKick=%d firstMove=%d k1=%d\n', ...
                idxKick, idxFirstMove, k1);

            continue;
        end

    else
        rbID = cfg.rbID_stage2;

        [p, v, ok, ts] = read_tracker2_pv(cfg, rbID);
        if ~ok, continue; end

        if isempty(p_last), p_last = p; end

        if k2 == 1
            k2 = nearestIdx(arc2, p);
            fprintf('[ALIGN] Stage2 k2=%d/%d\n', k2, N2);
        end

        p_ref = arc2(k2,:).';

        %% ===== Stage2 QP kick =====
        if ~kicked_stage2

            if isempty(plan2)
                warning('[KICK] plan2 empty. Skip Stage2 kick.');
                kicked_stage2 = true;

            else
                idxFirstMove = find_first_move(plan2(4:6,:), cfg.kick_eps);
                idxKick = max(k2, idxFirstMove);
                idxKick = min(idxKick, size(plan2,2));

                L(1:3) = L_stage1_final(1:3);

                k2 = min(max(idxKick,1), N2);
                p_ref = arc2(k2,:).';

                cfg.p0_id1 = p_ref;
                clear read_tracker2_pv;

                [p, v, ok, ts] = read_tracker2_pv(cfg, cfg.rbID_stage2);
                if ~ok
                    warning('[KICK2] mocap not ok during pre-calib.');
                    continue;
                end

                p_last = p;
                stage2_calib_done = true;

                fprintf('[KICK2-QP] idxKick=%d firstMove=%d k2=%d\n', ...
                    idxKick, idxFirstMove, k2);

                % short QP kick
                cfgKick = cfg;
                cfgKick.dLmax(4:6) = cfg.kick2_dLmax;
                cfgKick.qp.w_track = 3.0;
                cfgKick.qp.w_time   = 0.05;
                cfgKick.qp.w_ds_ref = 0.0;

                for kk = 1:cfg.kick2_maxSteps

                    [p, v, ok, ts] = read_tracker2_pv(cfg, cfg.rbID_stage2);
                    if ~ok, continue; end

                    e2 = p_ref - p;

                    if norm(e2) < cfg.kick2_err_stop
                        fprintf('[KICK2-QP] stop kk=%d, ||e||=%.2f mm\n', kk, norm(e2));
                        break;
                    end

                    y = L(4:6);
                    J2 = numJacobian(@(yy) fwk_p02_with_y(yy, L), y, 1e-4);

                    Jfull = zeros(3,6);
                    Jfull(:,4:6) = J2;

                    dp2 = cfg.kick2_gain * e2;
                    dp2 = clampVec(dp2, 12.0);

                    ds_ref = get_ds_ref(2, k1, k2, plan1, plan2, L, L_stage1_final);

                    [dL_qp, infoQP] = solveIncrementQP_stable( ...
                        L, dL_prev_full, Jfull, dp2, p_ref, k2, N2, ds_ref, cfgKick, 4:6, 2);

                    L = min(max(L + dL_qp, cfg.Lmin), cfg.Lmax);
                    send_L_as_steps(L);
                    L_sent = L;

                    dL_prev_full = dL_qp;

                    fprintf('[KICK2-QP] kk=%d ||e||=%.2f exit=%d avg_dL=[%.2f %.2f]\n', ...
                        kk, norm(e2), infoQP.exitflag, infoQP.avg_dL(1), infoQP.avg_dL(2));

                    pause(cfg.dt_ctrl);
                end

                p0_stage2_kick = arc2(k2,:).';

                kicked_stage2 = true;
                ctrlEnabled = false;
                motionCnt = 0;
                p_last = p;

                continue;
            end
        end
    end

    %% ===== motion gate =====
    dp = p - p_last;
    motionOK = (norm(v) > cfg.motion_v_th) || (norm(dp) > cfg.motion_dp_th);

    if ~ctrlEnabled

        if motionOK
            motionCnt = motionCnt + 1;
        else
            motionCnt = 0;
        end

        if motionCnt >= cfg.motion_N

            if stage == 1 && ~stage1_calib_done && ~isempty(p0_stage1_kick)
                cfg.p0_id0 = p0_stage1_kick;
                clear read_tracker2_pv;

                [p, v, ok, ts] = read_tracker2_pv(cfg, cfg.rbID_stage1);
                if ok
                    p_last = p;
                end

                stage1_calib_done = true;

                fprintf('[CAL1] rbID=0 aligned to arc1(k1)=[%.2f %.2f %.2f]\n', ...
                    cfg.p0_id0(1), cfg.p0_id0(2), cfg.p0_id0(3));
            end

            if stage == 2 && ~stage2_calib_done && ~isempty(p0_stage2_kick)
                cfg.p0_id1 = p0_stage2_kick;
                clear read_tracker2_pv;

                [p, v, ok, ts] = read_tracker2_pv(cfg, cfg.rbID_stage2);
                if ok
                    p_last = p;
                end

                stage2_calib_done = true;

                fprintf('[CAL2] rbID=1 aligned to arc2(k2)=[%.2f %.2f %.2f]\n', ...
                    cfg.p0_id1(1), cfg.p0_id1(2), cfg.p0_id1(3));
            end

            ctrlEnabled = true;
            motionCnt = 0;

            fprintf('[START] close-loop enabled t=%.3f stage=%d rbID=%d ||e||=%.2f\n', ...
                tNow, stage, rbID, norm(p_ref - p));

        else
            fprintf('[GATE] stage=%d rbID=%d ||e||=%.2f ||v||=%.2f ||dp||=%.3f\n', ...
                stage, rbID, norm(p_ref-p), norm(v), norm(dp));

            p_last = p;

            if cfg.usePlot && ~isempty(hRef) && isgraphics(hRef,'line')
                set(hRef, 'XData', p_ref(1), 'YData', p_ref(2), 'ZData', p_ref(3));
                if ~isempty(axTraj) && isgraphics(axTraj,'axes')
                    title(axTraj, sprintf('Stage %d rbID=%d [GATED]', stage, rbID));
                end
                drawnow limitrate;
            end

            continue;
        end
    end

    %% ===== log current point =====
    e = p_ref - p;

    log_t(end+1,1)     = tNow;
    log_tsms(end+1,1)  = ts;
    log_stage(end+1,1) = stage;
    log_rbID(end+1,1)  = rbID;
    log_p(end+1,:)     = p(:).';
    log_pref(end+1,:)  = p_ref(:).';
    log_err(end+1,1)   = norm(e);

    %% ===== waypoint update =====
    if stage == 1

        if norm(e) < cfg.err_th1

            if k1 < N1
                k1 = k1 + 1;
                p_ref = arc1(k1,:).';
                e = p_ref - p;

            else
                L_stage1_final = L_sent;
                L = L_sent;

                cfg.p0_id1 = [];
                clear read_tracker2_pv;

                stage2_calib_done = false;
                p0_stage2_kick = [];

                stage = 2;
                ctrlEnabled = false;
                p_last = [];
                k2 = 1;

                dL_prev_full(:) = 0;

                fprintf('--- SWITCH TO STAGE 2 rbID=%d freeze L1:3 ---\n', cfg.rbID_stage2);

                if cfg.usePlot && ~isempty(hMeas) && isgraphics(hMeas,'line')
                    xd = get(hMeas,'XData');
                    yd = get(hMeas,'YData');
                    zd = get(hMeas,'ZData');
                    set(hMeas, 'XData', [xd NaN], 'YData', [yd NaN], 'ZData', [zd NaN]);
                end

                continue;
            end
        end

    else

        if norm(e) < cfg.err_th2 && k2 < N2
            k2 = k2 + 1;
            p_ref = arc2(k2,:).';
            e = p_ref - p;
        end
    end

    %% ===== task-space PD =====
    u = cfg.Kp * e - cfg.Kd * v;
    dp_des = u * cfg.dt_ctrl;

    if stage == 1
        dp_des = clampVec(dp_des, 8.0);
    else
        dp_des = clampVec(dp_des, 22.0);
    end

    %% ===== QP solve =====
    if stage == 1

        activeIdx = 1:3;

        x = L(1:3);
        Jact = numJacobian(@(xx) fwk_p01_with_x(xx, L), x, 1e-4);

        Jfull = zeros(3,6);
        Jfull(:,1:3) = Jact;

        ds_ref = get_ds_ref(1, k1, k2, plan1, plan2, L, []);

        [dL_qp, infoQP] = solveIncrementQP_stable( ...
            L, dL_prev_full, Jfull, dp_des, p_ref, k1, N1, ds_ref, cfg, activeIdx, stage);

    else

        activeIdx = 4:6;

        y = L(4:6);
        Jact = numJacobian(@(yy) fwk_p02_with_y(yy, L), y, 1e-4);

        Jfull = zeros(3,6);
        Jfull(:,4:6) = Jact;

        ds_ref = get_ds_ref(2, k1, k2, plan1, plan2, L, L_stage1_final);

        [dL_qp, infoQP] = solveIncrementQP_stable( ...
            L, dL_prev_full, Jfull, dp_des, p_ref, k2, N2, ds_ref, cfg, activeIdx, stage);
    end

    L_cmd = min(max(L + dL_qp, cfg.Lmin), cfg.Lmax);

    %% ===== debug print =====
    if mod(kCtrl, cfg.printEvery) == 0

        if stage == 1
            kk = k1; NN = N1;
        else
            kk = k2; NN = N2;
        end

        fprintf('[QP] t=%.3f STG=%d rbID=%d k=%d/%d ||e||=%.2f ||dp_des||=%.2f exit=%d\n', ...
            tNow, stage, rbID, kk, NN, norm(e), norm(dp_des), infoQP.exitflag);

        fprintf('     dL=[%.3f %.3f %.3f %.3f %.3f %.3f]\n', dL_qp);
        fprintf('     Lcmd=[%.2f %.2f %.2f %.2f %.2f %.2f]\n', L_cmd);
        fprintf('     avg_dL=[%.3f %.3f]\n', infoQP.avg_dL(1), infoQP.avg_dL(2));

        [p01m, p02m] = fwk(L_cmd);

        if stage == 1
            fprintf('     ||p_mocap - p01_model||=%.2f\n', norm(p - p01m));
        else
            fprintf('     ||p_mocap - p02_model||=%.2f\n', norm(p - p02m));
        end
    end

    %% ===== send command =====
    send_L_as_steps(L_cmd);
    L_sent = L_cmd;

    %% ===== update internal state =====
    dp_meas = p - p_last;
    dp_pred = Jfull * dL_qp;

    cosNow = dot(dp_pred, dp_meas) / (norm(dp_pred) * norm(dp_meas) + 1e-9);

    if cfg.useGammaState
        gamma = dot(dp_meas, dp_pred) / (dot(dp_pred, dp_pred) + 1e-9);
        gamma = min(max(gamma, 0), 1);

        if stage == 2
            gamma = max(gamma, 0.25);
        end

        L(activeIdx) = L(activeIdx) + gamma * dL_qp(activeIdx);

        inactiveIdx = setdiff(1:6, activeIdx);
        L(inactiveIdx) = L_cmd(inactiveIdx);

        fprintf('     cos=%.3f gamma=%.3f\n', cosNow, gamma);

    else
        L = L_cmd;

        if mod(kCtrl, cfg.printEvery) == 0
            fprintf('     cos(dp_pred, dp_meas)=%.3f\n', cosNow);
        end
    end

    dL_prev_full = dL_qp;
    p_last = p;

    %% ===== main plot =====
    if cfg.usePlot && ~isempty(hFigMain) && isgraphics(hFigMain,'figure')

        if ~isempty(hMeas) && isgraphics(hMeas,'line')
            set(hMeas, ...
                'XData', [get(hMeas,'XData') p(1)], ...
                'YData', [get(hMeas,'YData') p(2)], ...
                'ZData', [get(hMeas,'ZData') p(3)]);
        end

        if ~isempty(hRef) && isgraphics(hRef,'line')
            set(hRef, 'XData', p_ref(1), 'YData', p_ref(2), 'ZData', p_ref(3));
        end

        if ~isempty(axTraj) && isgraphics(axTraj,'axes')
            title(axTraj, sprintf('Stage %d rbID=%d', stage, rbID));
        end

        tHist(end+1) = tNow;
        eHist(end+1) = norm(e);

        if ~isempty(hErr) && isgraphics(hErr,'line')
            set(hErr, 'XData', tHist, 'YData', eHist);
        end

        drawnow limitrate;

        % 原来的双图 GIF 被 cfg.saveGif=false 关闭。这里保留兼容逻辑。
        if cfg.saveGif && mod(kCtrl, cfg.gifEvery) == 0
            fr = getframe(hFigMain);
            im = frame2im(fr);
            [A,map] = rgb2ind(im,256);

            if ~exist(cfg.gifFile,'file')
                imwrite(A, map, cfg.gifFile, 'gif', ...
                    'LoopCount', inf, 'DelayTime', cfg.dt_ctrl * cfg.gifEvery);
            else
                imwrite(A, map, cfg.gifFile, 'gif', ...
                    'WriteMode', 'append', 'DelayTime', cfg.dt_ctrl * cfg.gifEvery);
            end
        end
    end

    %% ===== pure trajectory GIF update =====
    if isfield(cfg,'saveTrajGif') && cfg.saveTrajGif

        if isempty(hFigTrajGif) || ~isgraphics(hFigTrajGif,'figure') || ...
           isempty(hGifMeas)    || ~isgraphics(hGifMeas,'line')

            warning('[GIF] Pure trajectory GIF figure/line was closed or deleted. Stop GIF saving.');
            cfg.saveTrajGif = false;

        else
            % Stage 切换时插入 NaN，避免两段之间被一条直线连接。
            if ~isnan(lastGifStage) && stage ~= lastGifStage
                gifX(end+1,1) = NaN;
                gifY(end+1,1) = NaN;
                gifZ(end+1,1) = NaN;
            end

            % 关键：轨迹历史只存在 gifX/gifY/gifZ，不依赖图线句柄里的旧数据。
            gifX(end+1,1) = p(1);
            gifY(end+1,1) = p(2);
            gifZ(end+1,1) = p(3);
            lastGifStage = stage;

            set(hGifMeas, 'XData', gifX, 'YData', gifY, 'ZData', gifZ);

            % getframe 前必须强制刷新，不用 drawnow limitrate。
            drawnow;

            if ~trajGifInitialized || mod(kCtrl, cfg.trajGifEvery) == 0
                try
                    trajGifInitialized = append_transparent_gif_frame( ...
                        hFigTrajGif, cfg.trajGifFile, cfg.trajGifBgColor, ...
                        cfg.dt_ctrl * cfg.trajGifEvery, trajGifInitialized);
                catch ME
                    warning('[GIF] Failed to write pure trajectory GIF frame: %s', ME.message);
                    cfg.saveTrajGif = false;
                end
            end
        end
    end

    %% ===== stop condition =====
    if stage == 2 && k2 >= N2 && norm(e) < cfg.err_th2
        fprintf('Reached final P2 with error %.2f mm.\n', norm(e));

        % 最后一帧强制写入一次，避免终点状态没保存进 GIF。
        if isfield(cfg,'saveTrajGif') && cfg.saveTrajGif && ...
           ~isempty(hFigTrajGif) && isgraphics(hFigTrajGif,'figure')
            try
                trajGifInitialized = append_transparent_gif_frame( ...
                    hFigTrajGif, cfg.trajGifFile, cfg.trajGifBgColor, ...
                    cfg.dt_ctrl * cfg.trajGifEvery, trajGifInitialized); %#ok<NASGU>
            catch ME
                warning('[GIF] Failed to write final pure trajectory GIF frame: %s', ME.message);
            end
        end

        break;
    end
end

%% ========= save CSV once after loop =========
if cfg.saveCSV && ~isempty(log_t)

    Tpos = table( ...
        log_t, log_tsms, log_stage, log_rbID, ...
        log_p(:,1), log_p(:,2), log_p(:,3), ...
        log_pref(:,1), log_pref(:,2), log_pref(:,3), ...
        log_err, ...
        'VariableNames', {'t_s','ts_ms','stage','rbID', ...
                          'x','y','z','x_ref','y_ref','z_ref','err_mm'} );

    writetable(Tpos, cfg.csvPosFile);

    Terr = table(log_t, log_tsms, log_stage, log_rbID, log_err, ...
        'VariableNames', {'t_s','ts_ms','stage','rbID','err_mm'} );

    writetable(Terr, cfg.csvErrFile);

    if isfield(cfg,'saveTrajGif') && cfg.saveTrajGif
        fprintf('[SAVE] Pure trajectory GIF: %s | POS CSV: %s | ERR CSV: %s\n', ...
            cfg.trajGifFile, cfg.csvPosFile, cfg.csvErrFile);
    else
        fprintf('[SAVE] POS CSV: %s | ERR CSV: %s\n', ...
            cfg.csvPosFile, cfg.csvErrFile);
    end
end

end

%% ========================================================================
%                           QP SOLVER
% ========================================================================

function [dL, info] = solveIncrementQP_stable(L, dL_prev, J, dp_des, viaPoint, kref, Nref, ds_ref, cfg, activeIdx, stage)
% Stable QP:
%
% min:
%   w_track * ||J*dL - dp_des||^2
% + w_step  * ||dL||^2
% + w_time  * ||dL - dL_prev||^2
% + w_intra * ||D*dL||^2
% + w_sync  * ||Cseg*dL||^2
% + w_ds    * ||E*dL + E*L - ds_ref||^2
%
% subject to:
%   Lmin <= L + dL <= Lmax
%   -dLmax <= dL <= dLmax
%   avg_dL_down <= E*dL <= avg_dL_up
%   inactive dL = 0

L = L(:);
dL_prev = dL_prev(:);
dp_des = dp_des(:);
ds_ref = ds_ref(:);

n = 6;

H = zeros(n,n);
f = zeros(n,1);

% matrices
D = [ 1 -1  0  0  0  0;
      0  1 -1  0  0  0;
      0  0  0  1 -1  0;
      0  0  0  0  1 -1 ];

Cseg = [1/3 1/3 1/3 -1/3 -1/3 -1/3];

E = [1/3 1/3 1/3 0   0   0;
     0   0   0   1/3 1/3 1/3];

% progress-based tracking boost
progress = kref / max(Nref, 1);
w_track = cfg.qp.w_track;

if progress >= cfg.qp.endBoostStart
    w_track = w_track * cfg.qp.endBoost;
end

% 1) tracking
[H,f] = addQuadTerm(H, f, J, dp_des, w_track);

% 2) step smooth
[H,f] = addQuadTerm(H, f, eye(n), zeros(n,1), cfg.qp.w_step);

% 3) temporal smooth
[H,f] = addQuadTerm(H, f, eye(n), dL_prev, cfg.qp.w_time);

% 4) intra-segment smooth
[H,f] = addQuadTerm(H, f, D, zeros(size(D,1),1), cfg.qp.w_intra);

% 5) segment sync
% For strict two-stage control, cfg.qp.w_seg_sync is usually 0.
[H,f] = addQuadTerm(H, f, Cseg, 0, cfg.qp.w_seg_sync);

% 6) average length reference
% E*dL + E*L ~= ds_ref  ->  E*dL ~= ds_ref - E*L
b_ds = ds_ref - E * L;
[H,f] = addQuadTerm(H, f, E, b_ds, cfg.qp.w_ds_ref);

% 7) suppress average-length growth during clear downward motion
if dp_des(3) < cfg.qp.z_desc_th && cfg.qp.w_down_suppress > 0
    row = min(max(stage,1),2);
    [H,f] = addQuadTerm(H, f, E(row,:), cfg.qp.down_avg_target, cfg.qp.w_down_suppress);
end

% numerical regularization
H = (H + H.')/2 + 1e-9 * eye(n);

%% ===== bounds =====
lb = max(cfg.Lmin - L, -cfg.dLmax);
ub = min(cfg.Lmax - L,  cfg.dLmax);

activeMask = false(n,1);
activeMask(activeIdx) = true;

inactiveMask = ~activeMask;

lb(inactiveMask) = 0;
ub(inactiveMask) = 0;

%% ===== average dL constraints =====
avgUp = cfg.qp.avg_dL_up(:);
avgDown = cfg.qp.avg_dL_down(:);

if dp_des(3) < cfg.qp.z_desc_th
    avgUp(stage) = min(avgUp(stage), cfg.qp.avg_up_when_down);
end

Aineq = [ E;
         -E ];

bineq = [ avgUp;
         -avgDown ];

%% ===== solve QP =====
opts = optimoptions('quadprog', 'Display', 'off');

[dL, fval, exitflag, output] = quadprog(H, f, Aineq, bineq, [], [], lb, ub, [], opts);

usedFallback = false;

if isempty(dL) || exitflag <= 0
    warning('[QP] quadprog failed, exitflag=%d. Use projected unconstrained fallback.', exitflag);

    dL = -H \ f;
    dL = min(max(dL, lb), ub);

    usedFallback = true;
end

info.exitflag     = exitflag;
info.fval         = fval;
info.output       = output;
info.usedFallback = usedFallback;
info.avg_dL       = E * dL;
info.activeIdx    = activeIdx;
info.progress     = progress;
info.w_track      = w_track;
info.viaPoint     = viaPoint;

end

function [H,f] = addQuadTerm(H, f, A, b, w)
% Add w * ||A*x - b||^2 to quadprog form:
% min 0.5*x'*H*x + f'*x

if isempty(A) || w <= 0
    return;
end

b = b(:);

H = H + 2 * w * (A.' * A);
f = f - 2 * w * (A.' * b);

end

%% ========================================================================
%                           helper functions
% ========================================================================

function ds_ref = get_ds_ref(stage, k1, k2, plan1, plan2, L, L_stage1_final)
% Desired average segment length reference.
% Segment1 ref from plan1 during stage1.
% Segment2 ref from plan2 during stage2.

ds_ref = [mean(L(1:3)); mean(L(4:6))];

if stage == 1
    if ~isempty(plan1)
        idx = min(max(k1,1), size(plan1,2));
        ds_ref(1) = mean(plan1(1:3, idx));
    end

    ds_ref(2) = mean(L(4:6));

else
    if ~isempty(L_stage1_final)
        ds_ref(1) = mean(L_stage1_final(1:3));
    else
        ds_ref(1) = mean(L(1:3));
    end

    if ~isempty(plan2)
        idx = min(max(k2,1), size(plan2,2));
        ds_ref(2) = mean(plan2(4:6, idx));
    else
        ds_ref(2) = mean(L(4:6));
    end
end

end

function send_L_as_steps(L_cmd)
q_cmd = L_to_q_mm(L_cmd);
steps = q_to_steps(q_cmd);
send_serial_data(steps);
end

function idx = find_first_move(Lsub, epsv)
if isempty(Lsub)
    idx = 1;
    return;
end

dev = max(abs(Lsub - 45), [], 1);
idx = find(dev > epsv, 1, 'first');

if isempty(idx)
    idx = 1;
end
end

function L = pick_6xN_numeric(S)
f = fieldnames(S);

for i = 1:numel(f)
    A = S.(f{i});

    if isnumeric(A) && ismatrix(A) && size(A,1) == 6 && size(A,2) >= 2
        L = A;
        return;
    end
end

error('No 6xN numeric matrix found in MAT.');
end

function k = nearestIdx(arc, p)
d = vecnorm(arc.' - p, 2, 1);
[~, k] = min(d);
end

function p = fwk_p01_with_x(x, Lfull)
Ltest = Lfull;
Ltest(1:3) = x(:);
[p, ~] = fwk(Ltest);
end

function p = fwk_p02_with_y(y, Lfull)
Ltest = Lfull;
Ltest(4:6) = y(:);
[~, p] = fwk(Ltest);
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

    fp = f(x + dx);
    fm = f(x - dx);

    J(:,i) = (fp - fm) / (2*h);
end
end

function v = clampVec(v, vmax)
nv = norm(v);

if nv > vmax
    v = v * (vmax / nv);
end
end

function x = clampElementwise(x, xmaxVec)
x = min(max(x, -xmaxVec(:)), xmaxVec(:));
end

%% ========================================================================
%                           mocap functions
% ========================================================================

function mocap_init(cfg)
persistent isInit

if isempty(isInit) || ~isInit
    fprintf('Connecting XINGYING server %s ...\n', cfg.serverIP);

    ret = mXINGYING_Initialize(cfg.serverIP);

    if ret ~= 0
        error('mXINGYING_Initialize failed, ret=%d', ret);
    end

    mXINGYING_GetDataDescriptions();

    isInit = true;
end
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

function [p_w, v_w, ok, ts] = read_tracker2_pv(cfg, rbID)
persistent Rm2w state

if isempty(Rm2w)
    Rz = rotZ(deg2rad(cfg.thetaZ_deg));
    Ry = rotY(deg2rad(cfg.alphaY_deg));
    Rm2w = Ry * Rz;
end

if isempty(state)
    state = struct();
end

key = sprintf('id%d', rbID);

if ~isfield(state, key)
    state.(key).lastP  = [0;0;0];
    state.(key).lastTs = NaN;
end

data = mXINGYING_GetLastFrameOfMocapData();

ok = false;
ts = NaN;

if ~isfield(data,'RigidBodies') || isempty(data.RigidBodies)
    p_w = state.(key).lastP;
    v_w = [0;0;0];
    mXINGYING_FreeFrame(data);
    return;
end

rbIDs = [data.RigidBodies.ID];
idx = find(rbIDs == rbID, 1);

if isempty(idx)
    p_w = state.(key).lastP;
    v_w = [0;0;0];
    mXINGYING_FreeFrame(data);
    return;
end

p_m = [data.RigidBodies(idx).x;
       data.RigidBodies(idx).y;
       data.RigidBodies(idx).z];

p_rot = Rm2w * p_m;

if any(~isfinite(p_rot)) || norm(p_rot) > 2000
    p_w = state.(key).lastP;
    v_w = [0;0;0];
    ok = false;

    mXINGYING_FreeFrame(data);

    fprintf('[MOCAP] rbID=%d bad frame p_rot=[%.1f %.1f %.1f], skip\n', ...
        rbID, p_rot);

    return;
end

if ~isfield(state.(key), 't_w')
    state.(key).t_w = [0;0;0];

    if rbID == 0 && isfield(cfg,'p0_id0') && ~isempty(cfg.p0_id0)

        state.(key).t_w = cfg.p0_id0(:) - p_rot;

        fprintf('[CAL] rbID=0 align t_w=[%.2f %.2f %.2f]\n', ...
            state.(key).t_w);

    elseif rbID == 1 && isfield(cfg,'p0_id1') && ~isempty(cfg.p0_id1)

        % 如果 rbID=1 marker 比真实 tip 高 4 mm，这里用 p_eff 对齐
        p_eff = p_rot - [0;0;4];

        state.(key).t_w = cfg.p0_id1(:) - p_eff;

        fprintf('[CAL] rbID=1 align t_w=[%.2f %.2f %.2f]\n', ...
            state.(key).t_w);
    end
end

p_w = p_rot + state.(key).t_w;

% 对 rbID=1 做 marker offset compensation
if rbID == cfg.rbID_stage2
    p_w = p_w - [0;0;4];
end

ts = double(data.iTimeStamp);

if isnan(state.(key).lastTs)
    dt = cfg.dt_ctrl;
else
    dt = max((ts - state.(key).lastTs)/1000.0, 1e-3);
end

v_w = (p_w - state.(key).lastP) / dt;

state.(key).lastP  = p_w;
state.(key).lastTs = ts;

ok = true;

mXINGYING_FreeFrame(data);
end

function R = rotZ(a)
ca = cos(a);
sa = sin(a);

R = [ ca -sa  0;
      sa  ca  0;
       0   0  1 ];
end

function R = rotY(a)
ca = cos(a);
sa = sin(a);

R = [ ca  0  sa;
       0  1   0;
     -sa  0  ca ];
end

%% ========================================================================
%                           length to motor mapping
% ========================================================================

function q = L_to_q_mm(L)
L = L(:);

q_11 = L(1) - 45;
q_12 = L(2) - 45;
q_13 = L(3) - 45;

q_14 = (L(1) + L(2))/2 - 45;
q_15 = (L(1) + L(3))/2 - 45;
q_16 = (L(2) + L(3))/2 - 45;

q_24 = L(5) - 45;
q_25 = L(6) - 45;
q_26 = L(4) - 45;

q = [q_11;
     q_12;
     q_13;
     q_14 + q_24;
     q_15 + q_25;
     q_16 + q_26];
end

function steps = q_to_steps(q_mm)
lead_mm       = 12;
steps_per_rev = 3200;

scale = steps_per_rev / lead_mm;

q_mm = q_mm(:);

steps = -round(q_mm * scale);
end

%% ========================================================================
%                           pure transparent GIF helper
% ========================================================================

function isInitialized = append_transparent_gif_frame(figHandle, gifFile, bgColor, delayTime, isInitialized)
% Write current figure to GIF and make bgColor transparent.
% Note: GIF supports one transparent color, not full alpha transparency.

if isempty(figHandle) || ~isgraphics(figHandle, 'figure')
    warning('[GIF] Figure handle is invalid. Skip this frame.');
    return;
end

% getframe 前强制刷新，避免保存上一帧或空帧。
drawnow;

fr = getframe(figHandle);
im = frame2im(fr);

[A, map] = rgb2ind(im, 256, 'nodither');

bg255 = double(round(255 * bgColor(:)'));
map255 = double(round(255 * map));

[~, idx] = min(sum((map255 - bg255).^2, 2));
transparentIdx = idx - 1;   % imwrite TransparentColor uses 0-based index

if ~isInitialized || exist(gifFile, 'file') ~= 2
    imwrite(A, map, gifFile, 'gif', ...
        'LoopCount', inf, ...
        'DelayTime', delayTime, ...
        'TransparentColor', transparentIdx);

    isInitialized = true;
else
    imwrite(A, map, gifFile, 'gif', ...
        'WriteMode', 'append', ...
        'DelayTime', delayTime, ...
        'TransparentColor', transparentIdx);
end
end
