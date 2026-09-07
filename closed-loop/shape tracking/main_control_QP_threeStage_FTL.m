function main_control_QP_threeStage_FTL(csvFile, planMat)
% MAIN_CONTROL_QP_THREESTAGE_FTL
%
% Three-stage closed-loop FTL control using QP.
%
% Strategy:
%
%   Stage 1:
%       Use p02, the whole robot tip, to follow arc1.
%       p02 moves along trajectory arc1 until p02 reaches P1.
%
%   Stage 2:
%       p01 does NOT restart from the beginning of arc1.
%       After Stage 1, find the closest point on arc1 to current/model p01.
%       Then p01 follows the remaining part of arc1 toward P1.
%       At the same time, p02 follows arc2 from the beginning.
%
%   Stage 3:
%       p01 has reached P1.
%       Freeze L1:3.
%       Only update L4:6 so p02 follows the remaining arc2 to P2.
%
% QP form:
%
%   min_dL  1/2 * ||J*dL - dp_des||^2 + lambda/2 * ||dL||^2
%
%   subject to:
%       -dLmax <= dL <= dLmax
%       Lmin - L <= dL <= Lmax - L
%
% Requires:
%   [p01,p02] = fwk(L)
%   send_serial_data(steps)
%   quadprog from Optimization Toolbox

clc; close all;

if nargin < 1 || isempty(csvFile)
    csvFile = 'trajectory_arc_S2D_NEW.csv';
end

if nargin < 2 || isempty(planMat)
    planMat = 'traj_openloop.mat';
end

assert(isfile(csvFile), 'CSV not found: %s', csvFile);
assert(isfile(planMat), 'plan MAT not found: %s', planMat);

%% ========= cfg =========
cfg.serverIP   = '10.1.1.198';
cfg.dt_ctrl    = 0.05;
cfg.usePlot    = true;
cfg.printEvery = 5;

cfg.thetaZ_deg = 270;
cfg.alphaY_deg = 0;

% rbID convention
cfg.rbID_p01 = 0;        % first segment endpoint marker
cfg.rbID_p02 = 1;        % whole robot tip marker

% mocap alignment anchors
cfg.p0_id0 = [];
cfg.p0_id1 = [];

% PD control parameters
cfg.Kp = diag([0.8, 0.8, 1.2]);
cfg.Kd = diag([0.08, 0.08, 0.10]);

% QP damping coefficient
cfg.lambda0 = 1e-3;

% QP options
cfg.qpOptions = optimoptions('quadprog', ...
    'Display', 'off', ...
    'Algorithm', 'interior-point-convex', ...
    'MaxIterations', 100);

% If quadprog fails, use damped least-square fallback.
cfg.qpUseFallback = true;

% Filter factors
cfg.alpha_dL_stage1 = 0.35;     % Stage 1: all L1:6, p02 follows arc1
cfg.alpha_dL_stage2 = 0.35;     % Stage 2: all L1:6, p01 and p02 together
cfg.alpha_dL_stage3 = 0.65;     % Stage 3: L4:6 only

% Length limits
cfg.Lmin = 45.000 * ones(6,1);
cfg.Lmax = 150.000 * ones(6,1);

% Per-step length-change limits
cfg.dLmax = 3.0 * ones(6,1);
cfg.dLmax(4:6) = 10.0 * ones(3,1);

% Motion gate
cfg.motion_v_th  = 0.5;       % mm/s
cfg.motion_dp_th = 0.02;      % mm per cycle
cfg.motion_N     = 2;

% Kick
cfg.kick_eps = 0.20;

% Waypoint thresholds
cfg.err_th_stage1 = 4.5;      % p02 to arc1
cfg.err_th_stage2_p01 = 3.0;  % p01 to arc1 remaining
cfg.err_th_stage2_p02 = 3.0;  % p02 to arc2
cfg.err_th_stage3 = 4.0;      % p02 to arc2 remaining

% Task clamp
cfg.dpClamp_stage1 = 10.0;
cfg.dpClamp_stage2_p01 = 8.0;
cfg.dpClamp_stage2_p02 = 8.0;
cfg.dpClamp_stage3 = 10.0;

% Stage 2 task weights
cfg.stage2_w_p01 = 1.0;
cfg.stage2_w_p02 = 1.2;

% Internal gamma lower bound
cfg.gamma_min_stage1 = 0.00;
cfg.gamma_min_stage2 = 0.20;
cfg.gamma_min_stage3 = 0.20;

% Original two-panel GIF
cfg.saveGif     = false;
cfg.gifFile     = 'plot.gif';
cfg.gifEvery    = 2;

% Trajectory-only transparent GIF
cfg.saveTrajGif      = true;
cfg.trajGifFile      = 'traj_only_three_stage.gif';
cfg.trajGifEvery     = 2;
cfg.trajGifBgColor   = [1 0 1];
cfg.trajGifView      = [-120 30];
cfg.trajGifPosition  = [150 150 520 520];

cfg.trajGifShowReferencePath = true;
cfg.trajGifShowCurrentRef    = true;

% CSV output
cfg.saveCSV     = true;
cfg.csvPosFile  = 'meas_points_three_stage.csv';
cfg.csvErrFile  = 'tracking_error_three_stage.csv';

%% ========= 1) Read CSV and split arc1 / arc2 =========
trajAll = readmatrix(csvFile);                 % (N+2) x 3
assert(size(trajAll,2) == 3 && size(trajAll,1) >= 4, ...
    'CSV should be (N+2) x 3');

P1 = trajAll(end-1,:).';
P2 = trajAll(end,:).';
traj = trajAll(1:end-2,:);

[~, idxSplit] = min(vecnorm(traj.' - P1, 2, 1));

arc1 = traj(1:idxSplit, :);
arc2 = traj(idxSplit+1:end, :);

% Ensure arc1 ends at P1
if norm(arc1(end,:).' - P1) > norm(arc1(1,:).' - P1)
    arc1 = flipud(arc1);
end

% Ensure arc2 starts from P1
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

%% ========= 2) Load open-loop plan =========
S = load(planMat);
L_plan = pick_6xN_numeric(S);

fprintf('[PLAN] loaded %s (%dx%d)\n', ...
    planMat, size(L_plan,1), size(L_plan,2));

% For Stage 1 kick, we only need the first arc1-length portion.
Nplan = size(L_plan,2);
N1p = min(N1, Nplan);
planStage1 = L_plan(:, 1:N1p);

%% ========= 3) mocap init =========
mocap_init(cfg);
cleanupObj = onCleanup(@() mocap_close()); %#ok<NASGU>

%% ========= 4) init state =========
L = cfg.Lmin;
L_sent = L;

stage = 1;

% Stage indices
k_arc1_p02 = 1;     % Stage 1: p02 follows arc1
k_arc1_p01 = 1;     % Stage 2: p01 follows remaining arc1
k_arc2_p02 = 1;     % Stage 2/3: p02 follows arc2

L_frozen_1to3 = L(1:3);

dL_filt_stage1 = zeros(6,1);
dL_filt_stage2 = zeros(6,1);
dL_filt_stage3 = zeros(3,1);

p_last_p01 = [];
p_last_p02 = [];

ctrlEnabled = false;
kicked_stage1 = false;
motionCnt = 0;

p0_stage1_kick = [];
stage1_calib_done = false;

dp_pred_prev = []; %#ok<NASGU>

t0 = tic;
lastCtrlTime = 0;
kCtrl = 0;

fprintf('\n==== START THREE-STAGE CLOSED-LOOP FTL WITH QP ====\n');
fprintf('arc1=%d pts | arc2=%d pts | rbID_p01=%d | rbID_p02=%d | dt=%.3f\n', ...
    N1, N2, cfg.rbID_p01, cfg.rbID_p02, cfg.dt_ctrl);

%% ========= 5) main plot =========
hFigMain = [];
axTraj = [];
axErr  = [];

hMeasP01 = [];
hMeasP02 = [];
hRefP01  = [];
hRefP02  = [];
hErr = [];

tHist = [];
eHist = [];
lastPlotStage = NaN;

if cfg.usePlot
    hFigMain = figure('Name','Three-stage FTL with QP');
    clf(hFigMain);

    axTraj = subplot(1,2,1,'Parent',hFigMain);
    hold(axTraj,'on'); box(axTraj,'on'); axis(axTraj,'equal');

    xlim(axTraj,[-150 150]);
    ylim(axTraj,[-150 150]);
    zlim(axTraj,[0 300]);

    plot3(axTraj,traj(:,1),traj(:,2),traj(:,3),'k--','LineWidth',0.5);
    plot3(axTraj,arc1(:,1),arc1(:,2),arc1(:,3),'--','LineWidth',1.2);
    plot3(axTraj,arc2(:,1),arc2(:,2),arc2(:,3),'--','LineWidth',1.2);

    plot3(axTraj,P1(1),P1(2),P1(3),'ko','LineWidth',2);
    text(axTraj,P1(1),P1(2),P1(3),' P1');

    plot3(axTraj,P2(1),P2(2),P2(3),'ks','LineWidth',2);
    text(axTraj,P2(1),P2(2),P2(3),' P2');

    hMeasP01 = plot3(axTraj,NaN,NaN,NaN,'-', ...
        'LineWidth',1.5, 'Color',[0 0.4470 0.7410]);

    hMeasP02 = plot3(axTraj,NaN,NaN,NaN,'-', ...
        'LineWidth',1.5, 'Color',[0.6350 0.0780 0.1840]);

    hRefP01 = plot3(axTraj,NaN,NaN,NaN,'bo', ...
        'MarkerFaceColor',[0 0.4470 0.7410], 'MarkerSize',6);

    hRefP02 = plot3(axTraj,NaN,NaN,NaN,'ro', ...
        'MarkerFaceColor',[0.6350 0.0780 0.1840], 'MarkerSize',6);

    xlabel(axTraj,'x');
    ylabel(axTraj,'y');
    zlabel(axTraj,'z');
    view(axTraj,[-157 25]);

    legend(axTraj, {'traj','arc1','arc2','P1','P2','p01 meas','p02 meas','p01 ref','p02 ref'}, ...
        'Location','best');

    axErr = subplot(1,2,2,'Parent',hFigMain);
    hold(axErr,'on'); grid(axErr,'on'); box(axErr,'on');

    hErr = plot(axErr,NaN,NaN,'LineWidth',1.5);
    xlabel(axErr,'t [s]');
    ylabel(axErr,'combined error [mm]');
    title(axErr,'Tracking Error');
end

if cfg.usePlot && cfg.saveGif
    if exist(cfg.gifFile,'file')
        delete(cfg.gifFile);
    end
end

%% ========= 5b) transparent trajectory-only GIF =========
trajGifInitialized = false;

gifX1 = [];
gifY1 = [];
gifZ1 = [];

gifX2 = [];
gifY2 = [];
gifZ2 = [];

lastGifStage = NaN;

hFigTrajGif = [];
axTrajGif   = [];
hGifP01     = [];
hGifP02     = [];
hGifRefP01  = [];
hGifRefP02  = [];

if cfg.saveTrajGif
    if exist(cfg.trajGifFile, 'file')
        delete(cfg.trajGifFile);
    end

    hFigTrajGif = figure( ...
        'Name', 'Trajectory Only Transparent GIF', ...
        'Color', cfg.trajGifBgColor, ...
        'Position', cfg.trajGifPosition, ...
        'MenuBar', 'none', ...
        'ToolBar', 'none');

    set(hFigTrajGif,'InvertHardcopy','off');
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

    if cfg.trajGifShowReferencePath
        plot3(axTrajGif, traj(:,1), traj(:,2), traj(:,3), ...
            'k--', 'LineWidth', 0.8);
        plot3(axTrajGif, arc1(:,1), arc1(:,2), arc1(:,3), ...
            '--', 'LineWidth', 1.2);
        plot3(axTrajGif, arc2(:,1), arc2(:,2), arc2(:,3), ...
            '--', 'LineWidth', 1.2);
    end

    hGifP01 = plot3(axTrajGif, NaN, NaN, NaN, ...
        '-', 'LineWidth', 2.0, 'Color',[0 0.4470 0.7410]);

    hGifP02 = plot3(axTrajGif, NaN, NaN, NaN, ...
        '-', 'LineWidth', 2.0, 'Color',[0.6350 0.0780 0.1840]);

    if cfg.trajGifShowCurrentRef
        hGifRefP01 = plot3(axTrajGif, NaN, NaN, NaN, ...
            'bo', 'MarkerFaceColor',[0 0.4470 0.7410], 'MarkerSize', 6);
        hGifRefP02 = plot3(axTrajGif, NaN, NaN, NaN, ...
            'ro', 'MarkerFaceColor',[0.6350 0.0780 0.1840], 'MarkerSize', 6);
    else
        hGifRefP01 = plot3(axTrajGif, NaN, NaN, NaN, 'bo', 'Visible','off');
        hGifRefP02 = plot3(axTrajGif, NaN, NaN, NaN, 'ro', 'Visible','off');
    end

    drawnow;
end

%% ========= logs =========
log_t       = [];
log_ts_p01  = [];
log_ts_p02  = [];
log_stage   = [];

log_k_arc1_p01 = [];
log_k_arc1_p02 = [];
log_k_arc2_p02 = [];

log_p01  = [];
log_p02  = [];
log_ref1 = [];
log_ref2 = [];

log_err1 = [];
log_err2 = [];
log_err_total = [];

dL2_apply_prev_stage3 = [];
dp_pred_prev_stage3 = [];

%% ========= 6) main loop =========
while true

    tNow = toc(t0);

    if (tNow - lastCtrlTime) < cfg.dt_ctrl
        pause(0.001);
        continue;
    end

    lastCtrlTime = tNow;
    kCtrl = kCtrl + 1;

    % Common variables for current loop
    p01_meas = [NaN; NaN; NaN];
    p02_meas = [NaN; NaN; NaN];

    p01_ref = [NaN; NaN; NaN];
    p02_ref = [NaN; NaN; NaN];

    ts_p01 = NaN;
    ts_p02 = NaN;

    err1 = NaN;
    err2 = NaN;
    errTotal = NaN;

    %% ============================================================
    %  Stage 1:
    %  p02 follows arc1 until P1.
    %  Control variable: L1:6.
    %  QP variable: dL in R^6.
    %% ============================================================
    if stage == 1

        rbID = cfg.rbID_p02;

        [p02, v02, ok2, ts2] = read_tracker2_pv(cfg, rbID);
        if ~ok2
            continue;
        end

        if isempty(p_last_p02)
            p_last_p02 = p02;
        end

        p02_ref = arc1(k_arc1_p02,:).';

        % ---------- Stage 1 Kick ----------
        if ~kicked_stage1

            idxFirstMove = find_first_move(planStage1, cfg.kick_eps);
            idxKick = max(k_arc1_p02, idxFirstMove);
            idxKick = min(idxKick, size(planStage1,2));
            idxKick = min(idxKick, N1);

            L_kick = planStage1(:, idxKick);

            L = L_kick;
            send_L_as_steps(L);
            L_sent = L;

            k_arc1_p02 = idxKick;
            p02_ref = arc1(k_arc1_p02,:).';

            p0_stage1_kick = p02_ref;
            stage1_calib_done = false;

            kicked_stage1 = true;
            ctrlEnabled = false;
            motionCnt = 0;
            p_last_p02 = p02;

            fprintf('[KICK] Stage1 p02 -> arc1 idxKick=%d / %d. Wait motion gate.\n', ...
                idxKick, N1);

            continue;
        end

        % ---------- Motion gate after kick ----------
        dp = p02 - p_last_p02;
        motionOK = (norm(v02) > cfg.motion_v_th) || (norm(dp) > cfg.motion_dp_th);

        if ~ctrlEnabled

            if motionOK
                motionCnt = motionCnt + 1;
            else
                motionCnt = 0;
            end

            if motionCnt >= cfg.motion_N

                if ~stage1_calib_done && ~isempty(p0_stage1_kick)

                    cfg.p0_id1 = p0_stage1_kick;
                    clear read_tracker2_pv;

                    [p02, v02, ok2, ts2] = read_tracker2_pv(cfg, cfg.rbID_p02);
                    if ok2
                        p_last_p02 = p02;
                    end

                    stage1_calib_done = true;

                    fprintf('[CAL1] rbID=%d aligned to arc1(k)=[%.2f %.2f %.2f]\n', ...
                        cfg.rbID_p02, cfg.p0_id1(1), cfg.p0_id1(2), cfg.p0_id1(3));
                end

                ctrlEnabled = true;
                motionCnt = 0;

                fprintf('[START] Stage1 close-loop enabled at t=%.3f | ||e||=%.2f\n', ...
                    tNow, norm(p02_ref - p02));

            else
                fprintf('[GATE] Stage1 p02 ||e||=%.2f  ||v||=%.2f  ||dp||=%.3f (need N=%d)\n', ...
                    norm(p02_ref - p02), norm(v02), norm(dp), cfg.motion_N);

                p_last_p02 = p02;
                continue;
            end
        end

        % ---------- Waypoint update ----------
        e2 = p02_ref - p02;

        if norm(e2) < cfg.err_th_stage1

            if k_arc1_p02 < N1

                k_arc1_p02 = k_arc1_p02 + 1;
                p02_ref = arc1(k_arc1_p02,:).';
                e2 = p02_ref - p02;

            else

                % ----- Switch to Stage 2 -----
                L = L_sent;

                % Use model p01 to locate the remaining part of arc1.
                [p01_model, ~] = fwk(L);
                k_arc1_p01 = nearestIdx(arc1, p01_model);

                k_arc2_p02 = 1;

                % Align p01 to its nearest arc1 point.
                % Align p02 to arc2(1), which is P1.
                cfg.p0_id0 = arc1(k_arc1_p01,:).';
                cfg.p0_id1 = arc2(k_arc2_p02,:).';

                clear read_tracker2_pv;

                [p01_tmp, ~, ok1_tmp, ~] = read_tracker2_pv(cfg, cfg.rbID_p01);
                [p02_tmp, ~, ok2_tmp, ~] = read_tracker2_pv(cfg, cfg.rbID_p02);

                if ok1_tmp
                    p_last_p01 = p01_tmp;
                else
                    p_last_p01 = [];
                end

                if ok2_tmp
                    p_last_p02 = p02_tmp;
                else
                    p_last_p02 = [];
                end

                stage = 2;
                ctrlEnabled = true;

                dL_filt_stage2(:) = 0;
                dp_pred_prev = []; %#ok<NASGU>

                fprintf('--- SWITCH TO STAGE 2 ---\n');
                fprintf('[Stage2 init] p01 starts from arc1 index %d / %d\n', ...
                    k_arc1_p01, N1);
                fprintf('[Stage2 init] p02 starts from arc2 index %d / %d\n', ...
                    k_arc2_p02, N2);

                insert_plot_nan(hMeasP01);
                insert_plot_nan(hMeasP02);

                continue;
            end
        end

        % ---------- Stage 1 QP: p02 wrt L1:6 ----------
        u2 = cfg.Kp * e2 - cfg.Kd * v02;
        dp_des = cfg.dt_ctrl * u2;
        dp_des = clampVec(dp_des, cfg.dpClamp_stage1);

        J = numJacobian(@(zz) fwk_p02_with_z(zz), L, 1e-2);

        s = svd(J);
        condJ = s(1) / max(s(end), 1e-9);
        lambda = cfg.lambda0 * min(max(condJ/50, 1), 50);

        [dL, qpInfo] = solve_qp_dL( ...
            J, dp_des, lambda, ...
            L, cfg.Lmin, cfg.Lmax, cfg.dLmax, ...
            cfg.qpOptions, cfg.qpUseFallback);

        dL_filt_stage1 = cfg.alpha_dL_stage1 * dL + ...
            (1 - cfg.alpha_dL_stage1) * dL_filt_stage1;

        dL_filt_stage1 = clampElementwise(dL_filt_stage1, cfg.dLmax);

        L_cmd = L + dL_filt_stage1;
        L_cmd = min(max(L_cmd, cfg.Lmin), cfg.Lmax);

        dL_apply = L_cmd - L;

        send_L_as_steps(L_cmd);
        L_sent = L_cmd;

        dp_meas = p02 - p_last_p02;
        dp_pred = J * dL_apply;

        gamma = dot(dp_meas, dp_pred) / (dot(dp_pred, dp_pred) + 1e-9);
        gamma = min(max(gamma, 0), 1);
        gamma = max(gamma, cfg.gamma_min_stage1);

        L = L + gamma * dL_apply;
        L = min(max(L, cfg.Lmin), cfg.Lmax);

        p_last_p02 = p02;

        p02_meas = p02;
        ts_p02 = ts2;
        err2 = norm(e2);
        errTotal = err2;

        if mod(kCtrl, cfg.printEvery) == 0
            fprintf('[DBG] t=%.3f | STG=1 | QP p02->arc1 | k=%d/%d | ||e2||=%.2f | gamma=%.3f | condJ=%.2e | qpFlag=%d\n', ...
                tNow, k_arc1_p02, N1, err2, gamma, condJ, qpInfo.exitflag);
            fprintf('      L_cmd=[%.2f %.2f %.2f | %.2f %.2f %.2f]\n', L_cmd);
        end

    %% ============================================================
    %  Stage 2:
    %  p01 follows remaining arc1.
    %  p02 follows arc2 from the beginning.
    %  Control variable: L1:6.
    %  QP variable: dL in R^6.
    %% ============================================================
    elseif stage == 2

        [p01, v01, ok1, ts1] = read_tracker2_pv(cfg, cfg.rbID_p01);
        [p02, v02, ok2, ts2] = read_tracker2_pv(cfg, cfg.rbID_p02);

        if ~ok1 || ~ok2
            continue;
        end

        if isempty(p_last_p01)
            p_last_p01 = p01;
        end

        if isempty(p_last_p02)
            p_last_p02 = p02;
        end

        p01_ref = arc1(k_arc1_p01,:).';
        p02_ref = arc2(k_arc2_p02,:).';

        e1 = p01_ref - p01;
        e2 = p02_ref - p02;

        % ---------- Synchronous waypoint update ----------
        if norm(e1) < cfg.err_th_stage2_p01 && norm(e2) < cfg.err_th_stage2_p02

            if k_arc1_p01 < N1

                k_arc1_p01 = k_arc1_p01 + 1;

                if k_arc2_p02 < N2
                    k_arc2_p02 = k_arc2_p02 + 1;
                end

                p01_ref = arc1(k_arc1_p01,:).';
                p02_ref = arc2(k_arc2_p02,:).';

                e1 = p01_ref - p01;
                e2 = p02_ref - p02;

            else

                % p01 has reached P1.
                % Switch to Stage 3 if p02 still has remaining arc2.
                L = L_sent;
                L_frozen_1to3 = L(1:3);

                if k_arc2_p02 < N2
                    k_arc2_p02 = k_arc2_p02 + 1;
                    k_arc2_p02 = min(k_arc2_p02, N2);

                    stage = 3;
                    ctrlEnabled = true;

                    dL_filt_stage3(:) = 0;
                    dp_pred_prev = []; %#ok<NASGU>

                    p_last_p02 = p02;

                    fprintf('--- SWITCH TO STAGE 3 ---\n');
                    fprintf('[Stage3 init] Freeze L1:3 = [%.2f %.2f %.2f]\n', ...
                        L_frozen_1to3(1), L_frozen_1to3(2), L_frozen_1to3(3));
                    fprintf('[Stage3 init] p02 continues from arc2 index %d / %d\n', ...
                        k_arc2_p02, N2);

                    insert_plot_nan(hMeasP01);
                    insert_plot_nan(hMeasP02);

                    continue;

                else
                    fprintf('Reached final P2 during Stage2. Final combined error %.2f mm.\n', ...
                        sqrt(norm(e1)^2 + norm(e2)^2));
                    break;
                end
            end
        end

        % ---------- Stage 2 QP: stacked [p01; p02] wrt L1:6 ----------
        u1 = cfg.Kp * e1 - cfg.Kd * v01;
        u2 = cfg.Kp * e2 - cfg.Kd * v02;

        dp1_des = cfg.dt_ctrl * u1;
        dp2_des = cfg.dt_ctrl * u2;

        dp1_des = clampVec(dp1_des, cfg.dpClamp_stage2_p01);
        dp2_des = clampVec(dp2_des, cfg.dpClamp_stage2_p02);

        dp_des = [dp1_des; dp2_des];

        J = numJacobian(@(zz) fwk_p01p02_with_z(zz), L, 1e-4);

        W = diag([ ...
            sqrt(cfg.stage2_w_p01) * ones(3,1); ...
            sqrt(cfg.stage2_w_p02) * ones(3,1)]);

        Jw = W * J;
        bw = W * dp_des;

        s = svd(Jw);
        condJ = s(1) / max(s(end), 1e-9);
        lambda = cfg.lambda0 * min(max(condJ/50, 1), 50);

        [dL, qpInfo] = solve_qp_dL( ...
            Jw, bw, lambda, ...
            L, cfg.Lmin, cfg.Lmax, cfg.dLmax, ...
            cfg.qpOptions, cfg.qpUseFallback);

        dL_filt_stage2 = cfg.alpha_dL_stage2 * dL + ...
            (1 - cfg.alpha_dL_stage2) * dL_filt_stage2;

        dL_filt_stage2 = clampElementwise(dL_filt_stage2, cfg.dLmax);

        L_cmd = L + dL_filt_stage2;
        L_cmd = min(max(L_cmd, cfg.Lmin), cfg.Lmax);

        dL_apply = L_cmd - L;

        send_L_as_steps(L_cmd);
        L_sent = L_cmd;

        dp_meas = [
            p01 - p_last_p01;
            p02 - p_last_p02
        ];

        dp_pred = J * dL_apply;

        gamma = dot(dp_meas, dp_pred) / (dot(dp_pred, dp_pred) + 1e-9);
        gamma = min(max(gamma, 0), 1);
        gamma = max(gamma, cfg.gamma_min_stage2);

        L = L + gamma * dL_apply;
        L = min(max(L, cfg.Lmin), cfg.Lmax);

        p_last_p01 = p01;
        p_last_p02 = p02;

        p01_meas = p01;
        p02_meas = p02;

        ts_p01 = ts1;
        ts_p02 = ts2;

        err1 = norm(e1);
        err2 = norm(e2);
        errTotal = sqrt(err1^2 + err2^2);

        if mod(kCtrl, cfg.printEvery) == 0
            fprintf('[DBG] t=%.3f | STG=2 | QP p01->arc1 remain, p02->arc2 | k1=%d/%d k2=%d/%d\n', ...
                tNow, k_arc1_p01, N1, k_arc2_p02, N2);
            fprintf('      ||e1||=%.2f | ||e2||=%.2f | total=%.2f | gamma=%.3f | condJ=%.2e | qpFlag=%d\n', ...
                err1, err2, errTotal, gamma, condJ, qpInfo.exitflag);
            fprintf('      L_cmd=[%.2f %.2f %.2f | %.2f %.2f %.2f]\n', L_cmd);
        end

    %% ============================================================
    %  Stage 3:
    %  Freeze L1:3.
    %  p02 follows remaining arc2 to P2.
    %  Control variable: L4:6 only.
    %  QP variable: dL2 in R^3.
    %% ============================================================
    elseif stage == 3

        [p02, v02, ok2, ts2] = read_tracker2_pv(cfg, cfg.rbID_p02);

        if ~ok2
            continue;
        end

        if isempty(p_last_p02)
            p_last_p02 = p02;
        end

        p02_ref = arc2(k_arc2_p02,:).';

        e2 = p02_ref - p02;

        % ---------- Waypoint update ----------
        if norm(e2) < cfg.err_th_stage3

            if k_arc2_p02 < N2

                k_arc2_p02 = k_arc2_p02 + 1;
                p02_ref = arc2(k_arc2_p02,:).';
                e2 = p02_ref - p02;

            else

                fprintf('Reached final P2 with error %.2f mm.\n', norm(e2));

                % Final GIF frame
                if cfg.saveTrajGif && ~isempty(hFigTrajGif) && isgraphics(hFigTrajGif, 'figure')
                    try
                        trajGifInitialized = append_transparent_gif_frame( ...
                            hFigTrajGif, cfg.trajGifFile, cfg.trajGifBgColor, ...
                            cfg.dt_ctrl * cfg.trajGifEvery, trajGifInitialized);
                    catch ME
                        warning('[GIF] Failed to write final trajectory GIF frame: %s', ME.message);
                    end
                end

                break;
            end
        end

        % ---------- Stage 3 QP: p02 wrt L4:6 only ----------
        L(1:3) = L_frozen_1to3;

        y = L(4:6);

        u2 = cfg.Kp * e2 - cfg.Kd * v02;
        dp_des = cfg.dt_ctrl * u2;
        dp_des = clampVec(dp_des, cfg.dpClamp_stage3);

        J = numJacobian(@(yy) fwk_p02_with_y(yy, L), y, 1e-4);

        s = svd(J);
        condJ = s(1) / max(s(end), 1e-9);
        lambda = cfg.lambda0 * min(max(condJ/50, 1), 50);

        [dL2, qpInfo] = solve_qp_dL( ...
            J, dp_des, lambda, ...
            y, cfg.Lmin(4:6), cfg.Lmax(4:6), cfg.dLmax(4:6), ...
            cfg.qpOptions, cfg.qpUseFallback);

        dL_filt_candidate = cfg.alpha_dL_stage3 * dL2 + ...
            (1 - cfg.alpha_dL_stage3) * dL_filt_stage3;
    
        dL_filt_candidate = clampElementwise(dL_filt_candidate, cfg.dLmax(4:6));
        
        % ---------- Stage 3 safety gate ----------
        scale = 1.0;
        accepted = false;
        
        while scale >= 0.125
        
            L_try = L;
            L_try(1:3) = L_frozen_1to3;
        
            y_try = L(4:6) + scale * dL_filt_candidate;
            y_try = min(max(y_try, cfg.Lmin(4:6)), cfg.Lmax(4:6));
        
            L_try(4:6) = y_try;
        
            dL2_apply_try = L_try(4:6) - L(4:6);
            dp_pred_try = J * dL2_apply_try;
        
            % This checks whether predicted motion points toward the current error.
            progress_pred = dot(e2, dp_pred_try);
        
            if progress_pred > 0
                accepted = true;
                break;
        end
    
        scale = scale / 2;
        end
        
        if ~accepted
            warning('[STG3 SAFE] QP direction does not reduce p02 error. Hold this cycle.');
        
            L_cmd = L;
            dL2_apply = zeros(3,1);
            dL_filt_stage3(:) = 0;
        
        else
            L_cmd = L_try;
            dL2_apply = dL2_apply_try;
            dL_filt_stage3 = dL2_apply;
        end
        
        send_L_as_steps(L_cmd);
        L_sent = L_cmd;

        % dp_meas = p02 - p_last_p02;
        % dp_pred = J * dL2_apply;
        % 
        % if norm(dp_pred) < 1e-9
        %     gamma = 0;
        % else
        %     gamma = dot(dp_meas, dp_pred) / (dot(dp_pred, dp_pred) + 1e-9);
        %     gamma = min(max(gamma, 0), 1);
        % end
        % 
        % % Important: do NOT force gamma minimum in Stage 3.
        % % gamma = max(gamma, cfg.gamma_min_stage3);  % 不建议 Stage 3 使用这个
        % 
        % L(1:3) = L_frozen_1to3;
        % L(4:6) = L(4:6) + gamma * dL2_apply;
        % L = min(max(L, cfg.Lmin), cfg.Lmax);
        % 
        % % For Stage 3, keep internal model synchronized with the command.
        % % Do not use gamma here first, because measured dp has one-cycle delay.
        % L = L_cmd;
        % L(1:3) = L_frozen_1to3;
        % L = min(max(L, cfg.Lmin), cfg.Lmax);

        dp_meas = p02 - p_last_p02;

        if ~isempty(dL2_apply_prev_stage3) && ~isempty(dp_pred_prev_stage3)
        
            gamma = dot(dp_meas, dp_pred_prev_stage3) / ...
                    (dot(dp_pred_prev_stage3, dp_pred_prev_stage3) + 1e-9);
        
            gamma = min(max(gamma, 0), 1);
        
            % Stage 3 不建议强制 gamma 保底
            L(1:3) = L_frozen_1to3;
            L(4:6) = L(4:6) + gamma * dL2_apply_prev_stage3;
            L = min(max(L, cfg.Lmin), cfg.Lmax);
        end

        dL2_apply_prev_stage3 = dL2_apply;
        dp_pred_prev_stage3 = J * dL2_apply;
        p_last_p02 = p02;

        p02_meas = p02;
        p01_ref = P1;
        ts_p02 = ts2;

        err2 = norm(e2);
        errTotal = err2;

        if mod(kCtrl, cfg.printEvery) == 0
            fprintf('[DBG] t=%.3f | STG=3 | QP p02->arc2 remain | k2=%d/%d | ||e2||=%.2f | gamma=%.3f | condJ=%.2e | qpFlag=%d\n', ...
                tNow, k_arc2_p02, N2, err2, gamma, condJ, qpInfo.exitflag);
            fprintf('      L_cmd=[%.2f %.2f %.2f | %.2f %.2f %.2f]\n', L_cmd);
        end
    end

    %% ========= common logging =========
    log_t(end+1,1) = tNow;
    log_ts_p01(end+1,1) = ts_p01;
    log_ts_p02(end+1,1) = ts_p02;
    log_stage(end+1,1) = stage;

    log_k_arc1_p01(end+1,1) = k_arc1_p01;
    log_k_arc1_p02(end+1,1) = k_arc1_p02;
    log_k_arc2_p02(end+1,1) = k_arc2_p02;

    log_p01(end+1,:)  = p01_meas(:).';
    log_p02(end+1,:)  = p02_meas(:).';
    log_ref1(end+1,:) = p01_ref(:).';
    log_ref2(end+1,:) = p02_ref(:).';

    log_err1(end+1,1) = err1;
    log_err2(end+1,1) = err2;
    log_err_total(end+1,1) = errTotal;

    %% ========= update main plot =========
    if cfg.usePlot && ~isempty(hFigMain) && isgraphics(hFigMain, 'figure')

        if ~isnan(lastPlotStage) && stage ~= lastPlotStage
            insert_plot_nan(hMeasP01);
            insert_plot_nan(hMeasP02);
        end
        lastPlotStage = stage;

        if all(isfinite(p01_meas)) && ~isempty(hMeasP01) && isgraphics(hMeasP01,'line')
            append_plot_point(hMeasP01, p01_meas);
        end

        if all(isfinite(p02_meas)) && ~isempty(hMeasP02) && isgraphics(hMeasP02,'line')
            append_plot_point(hMeasP02, p02_meas);
        end

        if ~isempty(hRefP01) && isgraphics(hRefP01,'line')
            if all(isfinite(p01_ref))
                set(hRefP01, 'XData',p01_ref(1), 'YData',p01_ref(2), 'ZData',p01_ref(3));
            else
                set(hRefP01, 'XData',NaN, 'YData',NaN, 'ZData',NaN);
            end
        end

        if ~isempty(hRefP02) && isgraphics(hRefP02,'line')
            if all(isfinite(p02_ref))
                set(hRefP02, 'XData',p02_ref(1), 'YData',p02_ref(2), 'ZData',p02_ref(3));
            else
                set(hRefP02, 'XData',NaN, 'YData',NaN, 'ZData',NaN);
            end
        end

        if ~isempty(axTraj) && isgraphics(axTraj,'axes')
            if stage == 1
                title(axTraj, sprintf('Stage 1 QP: p02 -> arc1  |  k=%d/%d', k_arc1_p02, N1));
            elseif stage == 2
                title(axTraj, sprintf('Stage 2 QP: p01 -> arc1, p02 -> arc2  |  k1=%d/%d, k2=%d/%d', ...
                    k_arc1_p01, N1, k_arc2_p02, N2));
            else
                title(axTraj, sprintf('Stage 3 QP: p02 -> arc2  |  k2=%d/%d', k_arc2_p02, N2));
            end
        end

        tHist(end+1) = tNow;
        eHist(end+1) = errTotal;

        if ~isempty(hErr) && isgraphics(hErr,'line')
            set(hErr, 'XData', tHist, 'YData', eHist);
        end

        drawnow limitrate;

        if cfg.saveGif
            if mod(kCtrl, cfg.gifEvery) == 0
                fr = getframe(hFigMain);
                im = frame2im(fr);
                [A,map] = rgb2ind(im,256);

                if ~exist(cfg.gifFile,'file')
                    imwrite(A,map,cfg.gifFile,'gif', ...
                        'LoopCount',inf, ...
                        'DelayTime',cfg.dt_ctrl*cfg.gifEvery);
                else
                    imwrite(A,map,cfg.gifFile,'gif', ...
                        'WriteMode','append', ...
                        'DelayTime',cfg.dt_ctrl*cfg.gifEvery);
                end
            end
        end
    end

    %% ========= update trajectory-only transparent GIF =========
    if cfg.saveTrajGif

        if isempty(hFigTrajGif) || ~isgraphics(hFigTrajGif, 'figure') || ...
           isempty(hGifP01)     || ~isgraphics(hGifP01, 'line') || ...
           isempty(hGifP02)     || ~isgraphics(hGifP02, 'line')

            warning('[GIF] Trajectory GIF figure or line handle was closed/deleted. Stop GIF saving.');
            cfg.saveTrajGif = false;

        else

            if ~isnan(lastGifStage) && stage ~= lastGifStage
                gifX1(end+1,1) = NaN;
                gifY1(end+1,1) = NaN;
                gifZ1(end+1,1) = NaN;

                gifX2(end+1,1) = NaN;
                gifY2(end+1,1) = NaN;
                gifZ2(end+1,1) = NaN;
            end
            lastGifStage = stage;

            if all(isfinite(p01_meas))
                gifX1(end+1,1) = p01_meas(1);
                gifY1(end+1,1) = p01_meas(2);
                gifZ1(end+1,1) = p01_meas(3);
            end

            if all(isfinite(p02_meas))
                gifX2(end+1,1) = p02_meas(1);
                gifY2(end+1,1) = p02_meas(2);
                gifZ2(end+1,1) = p02_meas(3);
            end

            set(hGifP01, 'XData',gifX1, 'YData',gifY1, 'ZData',gifZ1);
            set(hGifP02, 'XData',gifX2, 'YData',gifY2, 'ZData',gifZ2);

            if all(isfinite(p01_ref))
                set(hGifRefP01, 'XData',p01_ref(1), 'YData',p01_ref(2), 'ZData',p01_ref(3));
            else
                set(hGifRefP01, 'XData',NaN, 'YData',NaN, 'ZData',NaN);
            end

            if all(isfinite(p02_ref))
                set(hGifRefP02, 'XData',p02_ref(1), 'YData',p02_ref(2), 'ZData',p02_ref(3));
            else
                set(hGifRefP02, 'XData',NaN, 'YData',NaN, 'ZData',NaN);
            end

            drawnow;

            if ~trajGifInitialized || mod(kCtrl, cfg.trajGifEvery) == 0
                try
                    trajGifInitialized = append_transparent_gif_frame( ...
                        hFigTrajGif, ...
                        cfg.trajGifFile, ...
                        cfg.trajGifBgColor, ...
                        cfg.dt_ctrl * cfg.trajGifEvery, ...
                        trajGifInitialized);
                catch ME
                    warning('[GIF] Failed to write trajectory GIF frame: %s', ME.message);
                    cfg.saveTrajGif = false;
                end
            end
        end
    end

    %% ========= save CSV =========
    if cfg.saveCSV && ~isempty(log_t)

        Tpos = table( ...
            log_t, log_ts_p01, log_ts_p02, log_stage, ...
            log_k_arc1_p01, log_k_arc1_p02, log_k_arc2_p02, ...
            log_p01(:,1), log_p01(:,2), log_p01(:,3), ...
            log_p02(:,1), log_p02(:,2), log_p02(:,3), ...
            log_ref1(:,1), log_ref1(:,2), log_ref1(:,3), ...
            log_ref2(:,1), log_ref2(:,2), log_ref2(:,3), ...
            log_err1, log_err2, log_err_total, ...
            'VariableNames', { ...
                't_s','ts_p01_ms','ts_p02_ms','stage', ...
                'k_arc1_p01','k_arc1_p02','k_arc2_p02', ...
                'p01_x','p01_y','p01_z', ...
                'p02_x','p02_y','p02_z', ...
                'p01_ref_x','p01_ref_y','p01_ref_z', ...
                'p02_ref_x','p02_ref_y','p02_ref_z', ...
                'err_p01_mm','err_p02_mm','err_total_mm'} );

        writetable(Tpos, cfg.csvPosFile);

        Terr = table(log_t, log_stage, log_err1, log_err2, log_err_total, ...
            'VariableNames', {'t_s','stage','err_p01_mm','err_p02_mm','err_total_mm'});

        writetable(Terr, cfg.csvErrFile);
    end
end

%% ========= final message =========
if cfg.saveTrajGif
    fprintf('[SAVE] Transparent trajectory GIF: %s | POS CSV: %s | ERR CSV: %s\n', ...
        cfg.trajGifFile, cfg.csvPosFile, cfg.csvErrFile);
else
    fprintf('[SAVE] POS CSV: %s | ERR CSV: %s\n', ...
        cfg.csvPosFile, cfg.csvErrFile);
end

end

%% ==================== helpers ====================

function send_L_as_steps(L_cmd)
    q_cmd = L_to_q_mm(L_cmd);
    steps = q_to_steps(q_cmd);
    send_serial_data(steps);
end

function idx = find_first_move(Lsub, epsv)
% Lsub: 6xN or 3xN.
% Detect first index where any row deviates from 45 more than epsv.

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
% Automatically pick a 6xN numeric matrix from MAT.

    f = fieldnames(S);

    for i = 1:numel(f)
        A = S.(f{i});
        if isnumeric(A) && ismatrix(A) && size(A,1) == 6 && size(A,2) >= 2
            L = A;
            return;
        end
    end

    error('No 6xN numeric matrix found in MAT. Please save L_plan as 6xN.');
end

function k = nearestIdx(arc, p)
    d = vecnorm(arc.' - p(:), 2, 1);
    [~, k] = min(d);
end

function p = fwk_p02_with_z(z)
    Ltest = z(:);
    [~, p] = fwk(Ltest);
end

function pp = fwk_p01p02_with_z(z)
    Ltest = z(:);
    [p01, p02] = fwk(Ltest);
    pp = [p01; p02];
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

function [dL, info] = solve_qp_dL(J, b, lambda, L_now, L_min, L_max, dL_max, qpOptions, useFallback)
% SOLVE_QP_DL
%
% Solve:
%
%   min_dL  1/2 * ||J*dL - b||^2 + lambda/2 * ||dL||^2
%
% MATLAB quadprog form:
%
%   min_x  1/2*x'*H*x + f'*x
%
% where:
%
%   H = J'*J + lambda*I
%   f = -J'*b
%
% Bounds:
%
%   -dL_max <= dL <= dL_max
%   L_min - L_now <= dL <= L_max - L_now

    J = double(J);
    b = double(b(:));

    L_now  = L_now(:);
    L_min  = L_min(:);
    L_max  = L_max(:);
    dL_max = dL_max(:);

    n = size(J,2);

    H = J.' * J + lambda * eye(n);
    H = (H + H.') / 2;

    % Small regularization to avoid numerical non-positive-definite warning
    H = H + 1e-12 * eye(n);

    f = -J.' * b;

    lb = max(-dL_max, L_min - L_now);
    ub = min( dL_max, L_max - L_now);

    info.exitflag = NaN;
    info.output = [];
    info.usedFallback = false;

    try
        [dL, ~, exitflag, output] = quadprog(H, f, [], [], [], [], lb, ub, [], qpOptions);

        info.exitflag = exitflag;
        info.output = output;

        if isempty(dL) || any(~isfinite(dL)) || exitflag <= 0
            error('quadprog failed or returned invalid dL. exitflag=%d', exitflag);
        end

    catch ME

        if ~useFallback
            rethrow(ME);
        end

        warning('[QP] quadprog failed. Using damped least-square fallback. Reason: %s', ME.message);

        dL = (J.'*J + lambda*eye(n)) \ (J.'*b);
        dL = min(max(dL, lb), ub);

        info.exitflag = -999;
        info.usedFallback = true;
    end

    dL = min(max(dL, lb), ub);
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

function append_plot_point(h, p)
    if isempty(h) || ~isgraphics(h,'line')
        return;
    end

    xd = get(h,'XData');
    yd = get(h,'YData');
    zd = get(h,'ZData');

    set(h, ...
        'XData', [xd p(1)], ...
        'YData', [yd p(2)], ...
        'ZData', [zd p(3)]);
end

function insert_plot_nan(h)
    if isempty(h) || ~isgraphics(h,'line')
        return;
    end

    xd = get(h,'XData');
    yd = get(h,'YData');
    zd = get(h,'ZData');

    set(h, ...
        'XData', [xd NaN], ...
        'YData', [yd NaN], ...
        'ZData', [zd NaN]);
end

%% ====== mocap init/close & read ======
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

p_m = [
    data.RigidBodies(idx).x;
    data.RigidBodies(idx).y;
    data.RigidBodies(idx).z
];

p_rot = Rm2w * p_m;

% Bad frame reject
if any(~isfinite(p_rot)) || norm(p_rot) > 2000
    p_w = state.(key).lastP;
    v_w = [0;0;0];
    ok  = false;

    mXINGYING_FreeFrame(data);

    fprintf('[MOCAP] rbID=%d bad frame p_rot=[%.1f %.1f %.1f], skip\n', ...
        rbID, p_rot);

    return;
end

if ~isfield(state.(key), 't_w')

    state.(key).t_w = [0;0;0];

    if rbID == cfg.rbID_p01 && isfield(cfg,'p0_id0') && ~isempty(cfg.p0_id0)

        state.(key).t_w = cfg.p0_id0(:) - p_rot;

        fprintf('[CAL] rbID=%d / p01 align t_w=[%.2f %.2f %.2f]\n', ...
            rbID, state.(key).t_w);

    elseif rbID == cfg.rbID_p02 && isfield(cfg,'p0_id1') && ~isempty(cfg.p0_id1)

        % Tip marker is assumed to be +4 mm above the actual tip.
        p_rot_eff = p_rot - [0;0;4];

        state.(key).t_w = cfg.p0_id1(:) - p_rot_eff;

        fprintf('[CAL] rbID=%d / p02 align t_w=[%.2f %.2f %.2f]\n', ...
            rbID, state.(key).t_w);
    end
end

p_w = p_rot + state.(key).t_w;

% Marker offset compensation for p02 marker
if rbID == cfg.rbID_p02
    p_w = p_w - [0;0;4];
end

ts = double(data.iTimeStamp);

if isnan(state.(key).lastTs)
    dt = cfg.dt_ctrl;
else
    dt = max((ts - state.(key).lastTs) / 1000.0, 1e-3);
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

R = [
     ca  -sa   0;
     sa   ca   0;
      0    0   1
];
end

function R = rotY(a)
ca = cos(a);
sa = sin(a);

R = [
     ca   0   sa;
      0   1    0;
    -sa   0   ca
];
end

%% ===== your mapping =====
function q = L_to_q_mm(L)
L = L(:);

q_11 = L(1) - 45;
q_12 = L(2) - 45;
q_13 = L(3) - 45;

q_14 = (L(1) + L(2))/2 - 45;
q_15 = (L(2) + L(3))/2 - 45;
q_16 = (L(1) + L(3))/2 - 45;

q_24 = L(5) - 45;
q_25 = L(6) - 45;
q_26 = L(4) - 45;

q = [
    q_11;
    q_12;
    q_13;
    q_14 + q_24;
    q_15 + q_25;
    q_16 + q_26
];
end

function steps = q_to_steps(q_mm)
lead_mm       = 12;
steps_per_rev = 3200;

scale = steps_per_rev / lead_mm;

q_mm = q_mm(:);

steps = -round(q_mm * scale);
end

function isInitialized = append_transparent_gif_frame(figHandle, gifFile, bgColor, delayTime, isInitialized)
% Write current figure into GIF with one transparent background color.

    if isempty(figHandle) || ~isgraphics(figHandle, 'figure')
        warning('[GIF] Figure handle is invalid. Skip this frame.');
        return;
    end

    drawnow;

    fr = getframe(figHandle);
    im = frame2im(fr);

    [A, map] = rgb2ind(im, 256, 'nodither');

    bg255 = double(round(255 * bgColor(:)'));
    map255 = double(round(255 * map));

    [~, idx] = min(sum((map255 - bg255).^2, 2));
    transparentIdx = idx - 1;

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