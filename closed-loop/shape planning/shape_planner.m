function opt_arc_modes()
% OPT_ARC_MODES
% 3D Biarc / Line-Arc interactive designer
%
% Modes:
%   1) J_lineArc  : first segment is vertical straight line, second is tangent circular arc
%   2) C_coplanar : two tangent arcs in the same plane
%   3) C_free3d   : two tangent arcs in different planes
%   4) S_coplanar : two tangent arcs in the same plane
%   5) S_free3d   : two tangent arcs in different planes
%
% Save this file as opt_arc_modes.m, then run:
%   opt_arc_modes

clc; close all; clear;

%% ===== Basic solver settings =====
S.h_fd = 1e-6;
S.tol  = 1e-10;

% Arc length constraint
S.smin  = 45;
S.smax  = 150;
S.w_len = 0.05;

% Iteration settings
S.maxGN         = 500;
S.refineIters   = 80;
S.realtimeIters = 2;
S.doRefine      = true;

% LM / line-search settings
S.lm.lambda0   = 1e-3;
S.lm.lambdaMax = 1e6;
S.ls.alpha     = 1e-4;
S.ls.beta      = 0.5;
S.stepCap      = 8;

% Mode list
S.modeCodes = { ...
    'J_lineArc', ...
    'C_coplanar', ...
    'C_free3d', ...
    'S_coplanar', ...
    'S_free3d'};

S.modeLabels = { ...
    'J: vertical line + tangent arc', ...
    'C: coplanar tangent arcs', ...
    'C: non-coplanar tangent arcs', ...
    'S: coplanar tangent arcs', ...
    'S: non-coplanar tangent arcs'};

S.mode = 'J_lineArc';

%% ===== Initial dummy geometry, will be replaced by preset =====
S.P0 = [0; 0; 0];
S.P1 = [0; 0; 80];
S.P2 = [100; 0; 180];

S.T0 = [0; 0; 1];
S.T0 = S.T0 / norm(S.T0);

S.T2 = [1; 0; 0];
S.T2 = S.T2 / norm(S.T2);

S.plane_n = [0; 1; 0];

%% ===== Figure and axes =====
S.fig = figure( ...
    'Name','Biarc / Line-Arc Designer', ...
    'Color','w', ...
    'NumberTitle','off', ...
    'Renderer','opengl');

S.ax = axes('Parent',S.fig);
hold(S.ax,'on');
grid(S.ax,'on');
box(S.ax,'on');
axis(S.ax,'equal');
xlabel(S.ax,'X');
ylabel(S.ax,'Y');
zlabel(S.ax,'Z');
view(S.ax,-70,18);

%% ===== Coordinate arrows =====
S.g.xAxis = quiver3(S.ax,0,0,0, 40,0,0, 0, ...
    'Color',[0.8 0.5 0], 'LineWidth',1.2);
S.g.yAxis = quiver3(S.ax,0,0,0, 0,40,0, 0, ...
    'Color',[0 0.6 0], 'LineWidth',1.2);
S.g.zAxis = quiver3(S.ax,0,0,0, 0,0,40, 0, ...
    'Color',[0 0.4 1], 'LineWidth',1.2);

S.g.tx = text(S.ax,40,0,0,'  X');
S.g.ty = text(S.ax,0,40,0,'  Y');
S.g.tz = text(S.ax,0,0,40,'  Z');

%% ===== UI controls =====
S.u.popup = uicontrol( ...
    'Style','popupmenu', ...
    'String',S.modeLabels, ...
    'Units','normalized', ...
    'Position',[0.74 0.94 0.25 0.045], ...
    'Value',1, ...
    'Callback',@onModeChanged);

S.u.chk = uicontrol( ...
    'Style','checkbox', ...
    'String','mouse-up refine', ...
    'Units','normalized', ...
    'Position',[0.74 0.89 0.25 0.04], ...
    'Value',S.doRefine, ...
    'Callback',@setRefineFlag);

S.u.txt = uicontrol( ...
    'Style','text', ...
    'String','Refine iters:', ...
    'Units','normalized', ...
    'Position',[0.74 0.85 0.10 0.035], ...
    'BackgroundColor','w');

S.u.edt = uicontrol( ...
    'Style','edit', ...
    'String',num2str(S.refineIters), ...
    'Units','normalized', ...
    'Position',[0.86 0.85 0.13 0.04], ...
    'Callback',@setRefineIters);

S.u.btnRefine = uicontrol( ...
    'Style','pushbutton', ...
    'String','Refine current P1', ...
    'Units','normalized', ...
    'Position',[0.74 0.80 0.25 0.04], ...
    'Callback',@localRefine);

S.u.btnReset = uicontrol( ...
    'Style','pushbutton', ...
    'String','Reset preset', ...
    'Units','normalized', ...
    'Position',[0.74 0.75 0.25 0.04], ...
    'Callback',@resetCurrentPreset);

S.u.btnSave = uicontrol( ...
    'Style','pushbutton', ...
    'String','Save trajectory CSV', ...
    'Units','normalized', ...
    'Position',[0.74 0.70 0.25 0.04], ...
    'Callback',@saveTrajectoryCSV);

S.u.info = uicontrol( ...
    'Style','text', ...
    'String','', ...
    'Units','normalized', ...
    'Position',[0.74 0.58 0.25 0.11], ...
    'BackgroundColor','w', ...
    'HorizontalAlignment','left');

%% ===== Graphics placeholders =====
S.g.arc1 = plot3(S.ax,nan,nan,nan,'r-','LineWidth',2.5);
S.g.arc2 = plot3(S.ax,nan,nan,nan,'b-','LineWidth',2.5);

S.g.P0 = plot3(S.ax,nan,nan,nan,'r*','MarkerSize',10,'LineWidth',1.3);
S.g.P1 = plot3(S.ax,nan,nan,nan,'go','MarkerSize',9,'LineWidth',1.8);
S.g.P2 = plot3(S.ax,nan,nan,nan,'r*','MarkerSize',10,'LineWidth',1.3);

S.g.tP0 = text(S.ax,nan,nan,nan,'  P0','FontWeight','bold');
S.g.tP1 = text(S.ax,nan,nan,nan,'  P1','FontWeight','bold','Color',[0 .5 0]);
S.g.tP2 = text(S.ax,nan,nan,nan,'  P2','FontWeight','bold');

S.g.C1  = plot3(S.ax,nan,nan,nan,'p','MarkerSize',10, ...
    'MarkerFaceColor','y','Color','k','LineWidth',1.2);
S.g.C2  = plot3(S.ax,nan,nan,nan,'p','MarkerSize',10, ...
    'MarkerFaceColor','c','Color','k','LineWidth',1.2);

S.g.tC1 = text(S.ax,nan,nan,nan,'  C1','FontWeight','bold','Color','k');
S.g.tC2 = text(S.ax,nan,nan,nan,'  C2','FontWeight','bold','Color','k');

S.g.rad1a = plot3(S.ax,nan,nan,nan,'k--','LineWidth',0.8);
S.g.rad1b = plot3(S.ax,nan,nan,nan,'k--','LineWidth',0.8);
S.g.rad2a = plot3(S.ax,nan,nan,nan,'k--','LineWidth',0.8);
S.g.rad2b = plot3(S.ax,nan,nan,nan,'k--','LineWidth',0.8);

S.g.tanP0 = quiver3(S.ax,nan,nan,nan,nan,nan,nan,0, ...
    'Color',[0.8 0 0], 'LineWidth',1.8,'MaxHeadSize',0.8);
S.g.tanP1 = quiver3(S.ax,nan,nan,nan,nan,nan,nan,0, ...
    'm','LineWidth',2,'MaxHeadSize',0.8);
S.g.tanP2 = quiver3(S.ax,nan,nan,nan,nan,nan,nan,0, ...
    'c','LineWidth',2,'MaxHeadSize',0.8);

S.g.tS1 = text(S.ax,nan,nan,nan,'', ...
    'FontWeight','bold','HorizontalAlignment','center');
S.g.tS2 = text(S.ax,nan,nan,nan,'', ...
    'FontWeight','bold','HorizontalAlignment','center');

%% ===== Dragging state =====
S.drag.active   = false;
S.drag.P1_start = S.P1;
S.drag.n        = [];
S.drag.p        = [];

set(S.fig,'WindowButtonDownFcn',@onMouseDown);
set(S.fig,'WindowButtonUpFcn',@onMouseUp);
set(S.fig,'WindowButtonMotionFcn',@onMouseMove);

%% ===== Initialize by preset =====
guidata(S.fig,S);
resetCurrentPreset();

%% ========================================================================
%                         Nested callback functions
% ========================================================================

    function onModeChanged(o,~)
        S = guidata(o);
        idx = get(S.u.popup,'Value');
        S.mode = S.modeCodes{idx};
        guidata(S.fig,S);
        resetCurrentPreset();
    end

    function resetCurrentPreset(~,~)
        S = guidata(gcf);
        idx = get(S.u.popup,'Value');
        S.mode = S.modeCodes{idx};

        S = applyPresetToState(S, S.mode);

        % Initial solve/refine under the selected mode
        [S.P1, info0] = solve_P1_by_mode(S, S.P1, S.maxGN);

        guidata(S.fig,S);
        refreshAll(true);

        fprintf('[Preset] mode=%s, iters=%d, |r|=%.3e, status=%s\n', ...
            S.mode, info0.iters, info0.rnorm, info0.status);
    end

    function setRefineFlag(o,~)
        S = guidata(o);
        S.doRefine = logical(o.Value);
        guidata(S.fig,S);
    end

    function setRefineIters(o,~)
        S = guidata(o);
        v = str2double(o.String);
        if ~(isfinite(v) && v >= 0)
            v = S.refineIters;
        end
        S.refineIters = round(v);
        set(S.u.edt,'String',num2str(S.refineIters));
        guidata(S.fig,S);
    end

    function localRefine(~,~)
        S = guidata(gcf);

        [S.P1, info] = solve_P1_by_mode(S, S.P1, S.refineIters);

        guidata(S.fig,S);
        refreshAll(true);

        fprintf('[Refine] mode=%s, iters=%d, |r|=%.3e, status=%s\n', ...
            S.mode, info.iters, info.rnorm, info.status);
    end

    function onMouseDown(~,~)
        S = guidata(gcf);

        cp = get(S.ax,'CurrentPoint');
        ray_p = cp(1,:).';
        ray_q = cp(2,:).';

        camPos = get(S.ax,'CameraPosition').';
        camTar = get(S.ax,'CameraTarget').';
        viewDir = camTar - camPos;
        viewDir = viewDir / norm(viewDir);

        plane_n = viewDir;
        plane_p = S.P1;

        hit = rayPlaneIntersect(ray_p,ray_q,plane_p,plane_n);

        if ~any(isnan(hit)) && norm(hit - S.P1) < 25
            S.drag.active   = true;
            S.drag.P1_start = S.P1;
            S.drag.n        = plane_n;
            S.drag.p        = plane_p;
            set(S.fig,'Pointer','fleur');
        end

        guidata(S.fig,S);
    end

    function onMouseMove(~,~)
        S = guidata(gcf);

        if ~S.drag.active
            return;
        end

        cp = get(S.ax,'CurrentPoint');
        ray_p = cp(1,:).';
        ray_q = cp(2,:).';

        P1_new = rayPlaneIntersect(ray_p,ray_q,S.drag.p,S.drag.n);

        if any(isnan(P1_new))
            return;
        end

        % Apply geometric mode constraint first
        S.P1 = apply_P1_mode_constraint(P1_new, S);

        % Light real-time refinement
        if S.realtimeIters > 0
            [S.P1, ~] = solve_P1_by_mode(S, S.P1, S.realtimeIters);
        end

        guidata(S.fig,S);
        refreshAll(false);
    end

    function onMouseUp(~,~)
        S = guidata(gcf);

        if S.drag.active
            set(S.fig,'Pointer','arrow');
            S.drag.active = false;
            guidata(S.fig,S);

            if S.doRefine
                localRefine();
            else
                refreshAll(true);
            end
        end
    end

    function saveTrajectoryCSV(~,~)
        S = guidata(gcf);

        if ~isfield(S,'trajPts') || isempty(S.trajPts) || any(isnan(S.trajPts(:)))
            warndlg('当前没有可保存的轨迹，请先生成/更新轨迹。','提示');
            return;
        end

        traj  = S.trajPts.';    % N x 3
        P1row = S.P1(:).';
        P2row = S.P2(:).';

        out = [traj; P1row; P2row];

        filename = 'trajectory_arc.csv';

        try
            writematrix(out, filename);
        catch
            csvwrite(filename, out);
        end

        fprintf('Saved to %s\n', filename);
        fprintf('Trajectory points = %d, last two rows are P1 and P2.\n', size(traj,1));
    end

    function refreshAll(printInfo)
        if nargin < 1
            printInfo = true;
        end

        S = guidata(gcf);

        [arc1_pts, arc2_pts] = build_points_by_mode(S, 240);

        set(S.g.arc1,'XData',arc1_pts(1,:), ...
                     'YData',arc1_pts(2,:), ...
                     'ZData',arc1_pts(3,:));

        set(S.g.arc2,'XData',arc2_pts(1,:), ...
                     'YData',arc2_pts(2,:), ...
                     'ZData',arc2_pts(3,:));

        % Main points
        set(S.g.P0,'XData',S.P0(1),'YData',S.P0(2),'ZData',S.P0(3));
        set(S.g.P1,'XData',S.P1(1),'YData',S.P1(2),'ZData',S.P1(3));
        set(S.g.P2,'XData',S.P2(1),'YData',S.P2(2),'ZData',S.P2(3));

        set(S.g.tP0,'Position',S.P0.','String','  P0');
        set(S.g.tP1,'Position',S.P1.','String','  P1');
        set(S.g.tP2,'Position',S.P2.','String','  P2');

        % Tangent arrows
        Ltan = 22;

        set(S.g.tanP0,'XData',S.P0(1),'YData',S.P0(2),'ZData',S.P0(3), ...
            'UData',S.T0(1)*Ltan,'VData',S.T0(2)*Ltan,'WData',S.T0(3)*Ltan);

        set(S.g.tanP2,'XData',S.P2(1),'YData',S.P2(2),'ZData',S.P2(3), ...
            'UData',S.T2(1)*Ltan,'VData',S.T2(2)*Ltan,'WData',S.T2(3)*Ltan);

        % Tangent at P1
        [~, parts] = residual_total_mode(S.P0,S.T0,S.P1,S.P2,S.T2, ...
            S.smin,S.smax,S.w_len,S.mode);

        if isLineArcMode(S.mode)
            T_P1 = S.T0;
        else
            T_P1 = parts.T1_end;
        end

        set(S.g.tanP1,'XData',S.P1(1),'YData',S.P1(2),'ZData',S.P1(3), ...
            'UData',T_P1(1)*Ltan,'VData',T_P1(2)*Ltan,'WData',T_P1(3)*Ltan);

        % Centers and radius lines
        if isLineArcMode(S.mode)
            hideCircle1(S);
        else
            [C1,R1,theta1,~,~] = circle_from_start_tangent_to_point(S.P0,S.T0,S.P1);

            if ~isinf(R1) && theta1 ~= 0 && all(isfinite(C1))
                showCircle1(S,C1);
            else
                hideCircle1(S);
            end
        end

        [C2,R2,theta2,~,~] = circle_from_start_tangent_to_point(S.P2,-S.T2,S.P1);

        if ~isinf(R2) && theta2 ~= 0 && all(isfinite(C2))
            showCircle2(S,C2);
        else
            hideCircle2(S);
        end

        % Arc lengths
        [s1, s2] = arc_lengths_by_mode(S.P0,S.T0,S.P1,S.P2,S.T2,S.mode);

        if ~any(isnan(arc1_pts(:)))
            m1 = arc1_pts(:,round(size(arc1_pts,2)/2));
            [txt1, col1] = len_label(s1, S.smin, S.smax);
            set(S.g.tS1,'Position',m1.', ...
                'String',sprintf('s1=%.2f %s',s1,txt1), ...
                'Color',col1);
        end

        if ~any(isnan(arc2_pts(:)))
            m2 = arc2_pts(:,round(size(arc2_pts,2)/2));
            [txt2, col2] = len_label(s2, S.smin, S.smax);
            set(S.g.tS2,'Position',m2.', ...
                'String',sprintf('s2=%.2f %s',s2,txt2), ...
                'Color',col2);
        end

        % Cache trajectory every time, not only when printInfo=true
        S.trajPts = [arc1_pts, arc2_pts];
        S.P1_now  = S.P1;
        S.P2_now  = S.P2;

        guidata(S.fig,S);

        % Update axes
        updateAxisLimits(S);

        % Print / UI info
        rnorm = norm(parts.r_all);

        modeText = strrep(S.mode,'_','\_');
        title(S.ax, sprintf('%s | |r|=%.3e', modeText, rnorm));

        infoStr = sprintf([ ...
            'Mode: %s\n', ...
            'P1 = [%.2f %.2f %.2f]\n', ...
            's1 = %.2f, s2 = %.2f\n', ...
            '|r| = %.3e'], ...
            S.mode, S.P1(1),S.P1(2),S.P1(3), s1, s2, rnorm);

        set(S.u.info,'String',infoStr);

        if printInfo
            fprintf('Mode=%s | P1=[%.3f %.3f %.3f] | s1=%.3f | s2=%.3f | |r|=%.3e\n', ...
                S.mode, S.P1(1),S.P1(2),S.P1(3), s1, s2, rnorm);
        end
    end
end

%% ========================================================================
%                           Preset definitions
% ========================================================================

function S = applyPresetToState(S, mode)

switch mode

    case 'J_lineArc'
        % J shape:
        % First segment is vertical line.
        % Second segment is circular arc tangent to the vertical line at P1.
        S.P0 = [0; 0; 0];
        S.T0 = [0; 0; 1];

        S.P2 = [0; 100; 160];
        S.T2 = [0; 1; 0.1];

        % P1 must lie on P0 + s*T0
        S.P1 = [0; 0; 90];

        S.plane_n = [0; 1; 0];

    case 'C_coplanar'
        % C shape in XZ plane.
        % Two arcs are tangent and coplanar.
        S.P0 = [0; 0; 0];
        S.T0 = [0; 0; 1];

        S.P2 = [-100; -100; 160];
        S.T2 = [-1.5; 0; 0.1];

        S.P1 = [-20; -20; 90];

        % Plane normal for the vertical plane x = y
        % Plane equation: x - y = 0
        S.plane_n = [1; -1; 0] / sqrt(2);

    case 'C_free3d'
        % 3D C-like shape.
        % Two arcs are tangent but not forced to be coplanar.
        S.P0 = [0; 0; 0];
        S.T0 = [0; 0; 1];

        S.P2 = [-100; 80; 160];
        S.T2 = [-3; 1; 0.3];

        S.P1 = [-20; -1; 95];

        % XZ plane normal
        S.plane_n = [0; 1; 0];

    case 'S_coplanar'
        % S shape in XZ plane.
        % Start tangent and end tangent are both upward.
        S.P0 = [0; 0; 0];
        S.T0 = [0; 0; 1];

        S.P2 = [0; 30; 220];
        S.T2 = [0; -0.8; 0.5];

        S.P1 = [0; 30; 120];

        % XZ plane normal
        S.plane_n = [1; 0; 0];

    case 'S_free3d'
        % 3D S-like shape.
        % Two arcs are tangent but not forced to be coplanar.
        S.P0 = [0; 0; 0];
        S.T0 = [0; 0; 1];

        S.P2 = [80; 10; 210];
        S.T2 = [0.10; -0.50; 0.3];

        S.P1 = [40; 35; 110];

        S.plane_n = [0; 1; 0];

    otherwise
        error('Unknown mode: %s', mode);
end

S.T0 = S.T0 / norm(S.T0);
S.T2 = S.T2 / norm(S.T2);

% For coplanar modes, force T2 and P1 into the design plane.
if isCoplanarMode(mode)
    S.plane_n = S.plane_n / norm(S.plane_n);
    S.T2 = project_vec_to_plane(S.T2, S.plane_n);
    S.P1 = project_point_to_plane(S.P1, S.P0, S.plane_n);
end

% For J mode, force P1 onto the vertical line.
if isLineArcMode(mode)
    S.P1 = apply_P1_mode_constraint(S.P1, S);
end

end

%% ========================================================================
%                           Mode constraints
% ========================================================================

function tf = isLineArcMode(mode)
tf = strcmp(mode,'J_lineArc');
end

function tf = isCoplanarMode(mode)
tf = contains(mode,'coplanar');
end

function tf = isFree3DMode(mode)
tf = contains(mode,'free3d');
end

function P1_out = apply_P1_mode_constraint(P1_in, S)

switch S.mode

    case 'J_lineArc'
        % First segment must be exactly vertical along T0.
        t = S.T0 / norm(S.T0);
        s = dot(P1_in - S.P0, t);

        % Keep first line length inside arc-length range.
        s = max(S.smin, min(S.smax, s));

        P1_out = S.P0 + s * t;

    case {'C_coplanar','S_coplanar'}
        % P1 must stay in the same design plane.
        P1_out = project_point_to_plane(P1_in, S.P0, S.plane_n);

    case {'C_free3d','S_free3d'}
        % No plane constraint.
        P1_out = P1_in;

    otherwise
        error('Unknown mode: %s', S.mode);
end

end

%% ========================================================================
%                           Solver dispatcher
% ========================================================================

function [P1, info] = solve_P1_by_mode(S, P1_init, maxIter)

switch S.mode

    case 'J_lineArc'
        % q is scalar line length.
        t = S.T0 / norm(S.T0);
        B = t;
        origin = S.P0;

        P1_init = apply_P1_mode_constraint(P1_init, S);

        [P1, info] = GN_LM_solve_param( ...
            S.P0,S.T0,P1_init,S.P2,S.T2, ...
            maxIter,S.tol,S.h_fd,S.lm,S.ls,S.stepCap, ...
            S.smin,S.smax,S.w_len,S.mode,B,origin);

        P1 = apply_P1_mode_constraint(P1, S);

    case {'C_coplanar','S_coplanar'}
        % q is 2D coordinate in the selected plane.
        n = S.plane_n / norm(S.plane_n);

        e1 = S.T0 - n * dot(S.T0,n);
        if norm(e1) < 1e-9
            e1 = pick_perp(n);
        else
            e1 = e1 / norm(e1);
        end

        e2 = cross(n,e1);
        e2 = e2 / norm(e2);

        B = [e1, e2];
        origin = S.P0;

        P1_init = project_point_to_plane(P1_init, S.P0, n);

        [P1, info] = GN_LM_solve_param( ...
            S.P0,S.T0,P1_init,S.P2,S.T2, ...
            maxIter,S.tol,S.h_fd,S.lm,S.ls,S.stepCap, ...
            S.smin,S.smax,S.w_len,S.mode,B,origin);

        P1 = project_point_to_plane(P1, S.P0, n);

    case {'C_free3d','S_free3d'}
        % q is full 3D P1 coordinate.
        B = eye(3);
        origin = zeros(3,1);

        [P1, info] = GN_LM_solve_param( ...
            S.P0,S.T0,P1_init,S.P2,S.T2, ...
            maxIter,S.tol,S.h_fd,S.lm,S.ls,S.stepCap, ...
            S.smin,S.smax,S.w_len,S.mode,B,origin);

    otherwise
        error('Unknown mode: %s', S.mode);
end

end

function [P1, info] = GN_LM_solve_param(P0,T0,P1_init,P2,T2_given, ...
    maxIter,tol,h_fd,lm,ls,stepCap,smin,smax,w_len,mode,B,origin)

maxIter = max(0, round(maxIter));

% Because B is orthonormal in all designed modes:
q = B.' * (P1_init - origin);

makeP = @(qval) origin + B*qval;

r0 = residual_total_mode(P0,T0,makeP(q),P2,T2_given,smin,smax,w_len,mode);
rnorm0 = norm(r0);

if maxIter == 0
    P1 = makeP(q);
    info.status = 'no_iter';
    info.iters  = 0;
    info.rnorm  = rnorm0;
    return;
end

lambda = lm.lambda0;
info.status = 'running';

for it = 1:maxIter

    P1_now = makeP(q);

    r = residual_total_mode(P0,T0,P1_now,P2,T2_given,smin,smax,w_len,mode);
    rnorm = norm(r);

    if rnorm < tol
        P1 = P1_now;
        info.status = 'converged';
        info.iters  = it - 1;
        info.rnorm  = rnorm;
        return;
    end

    m = numel(q);
    J = zeros(length(r), m);

    for k = 1:m
        dq = zeros(m,1);
        dq(k) = 1;

        q_plus = q + h_fd*dq;
        P_plus = makeP(q_plus);

        r_plus = residual_total_mode(P0,T0,P_plus,P2,T2_given,smin,smax,w_len,mode);

        J(:,k) = (r_plus - r) / h_fd;
    end

    H = J.'*J + lambda*eye(m);
    g = J.'*r;

    [dq, ok] = safeSolve(H, -g);

    if ~ok || any(~isfinite(dq))
        dq = -pinv(H)*g;
    end

    if norm(dq) > stepCap
        dq = dq * stepCap / norm(dq);
    end

    alpha_step = 1.0;
    f0 = 0.5 * (r.'*r);

    while alpha_step > 1e-6

        q_try = q + alpha_step*dq;

        if strcmp(mode,'J_lineArc')
            q_try = max(smin, min(smax, q_try));
        end

        P_try = makeP(q_try);
        r_try = residual_total_mode(P0,T0,P_try,P2,T2_given,smin,smax,w_len,mode);
        f1 = 0.5 * (r_try.'*r_try);

        if f1 <= f0 + ls.alpha * alpha_step * (g.'*dq)
            break;
        end

        alpha_step = alpha_step * ls.beta;
    end

    if alpha_step <= 1e-6
        lambda = min(lambda*10, lm.lambdaMax);
    else
        q = q + alpha_step*dq;

        if strcmp(mode,'J_lineArc')
            q = max(smin, min(smax, q));
        end

        if f1 < f0
            lambda = max(lambda/3, 1e-12);
        else
            lambda = min(lambda*3, lm.lambdaMax);
        end
    end

    if norm(alpha_step*dq) < 1e-10
        P1 = makeP(q);
        r = residual_total_mode(P0,T0,P1,P2,T2_given,smin,smax,w_len,mode);

        info.status = 'stalled';
        info.iters  = it;
        info.rnorm  = norm(r);
        return;
    end
end

P1 = makeP(q);
r = residual_total_mode(P0,T0,P1,P2,T2_given,smin,smax,w_len,mode);

info.status = 'max_iter';
info.iters  = maxIter;
info.rnorm  = norm(r);

end

%% ========================================================================
%                           Residual definitions
% ========================================================================

function [r_all, parts] = residual_total_mode(P0,T0,P1,P2,T2_given, ...
    smin,smax,w_len,mode)

T0 = T0 / norm(T0);
T2_given = T2_given / norm(T2_given);

if isLineArcMode(mode)
    % First segment is straight line.
    % Tangency condition:
    % second arc forward tangent at P1 should equal T0.
    [~,~,~,~,T2_backward_end] = circle_from_start_tangent_to_point(P2,-T2_given,P1);
    T2_forward_at_P1 = -T2_backward_end;

    r_tan = T0 - T2_forward_at_P1;

    T1_end = T0;

else
    % Biarc condition:
    % first arc end tangent equals second arc forward tangent at P1.
    [r_tan, T1_end, T2_forward_at_P1] = residual_tangent(P0,T0,P1,P2,T2_given);
end

[s1, s2] = arc_lengths_by_mode(P0,T0,P1,P2,T2_given,mode);

v1 = dist_to_interval(s1, smin, smax);
v2 = dist_to_interval(s2, smin, smax);

r_all = [r_tan; w_len*v1; w_len*v2];

if any(~isfinite(r_all))
    r_all = ones(5,1) * 1e6;
end

if nargout > 1
    parts.r_all = r_all;
    parts.r_tan = r_tan;
    parts.T1_end = T1_end;
    parts.T2_forward_at_P1 = T2_forward_at_P1;
    parts.s1 = s1;
    parts.s2 = s2;
    parts.v1 = v1;
    parts.v2 = v2;
end

end

function [r, T1_end, T2_forward_at_P1] = residual_tangent(P0,T0,P1,P2,T2_given)

[~,~,~,~,T1_end] = circle_from_start_tangent_to_point(P0,T0,P1);
[~,~,~,~,T2_backward_end] = circle_from_start_tangent_to_point(P2,-T2_given,P1);

T2_forward_at_P1 = -T2_backward_end;

r = T1_end - T2_forward_at_P1;

if any(isnan(r)) || any(~isfinite(r))
    r = [1e6; 1e6; 1e6];
end

end

function v = dist_to_interval(s, smin, smax)

if s < smin
    v = smin - s;
elseif s > smax
    v = s - smax;
else
    v = 0;
end

end

%% ========================================================================
%                           Geometry builders
% ========================================================================

function [arc1_pts, arc2_pts] = build_points_by_mode(S, N)

if nargin < 2
    N = 240;
end

n1 = round(N/2);
n2 = N - n1;

if isLineArcMode(S.mode)

    % First segment is exactly a straight line.
    a = linspace(0,1,n1);
    arc1_pts = S.P0 + (S.P1 - S.P0) .* a;

    % Second segment is a circular arc from P1 to P2.
    arc2_pts = build_arc_backward_then_flip(S.P2, -S.T2, S.P1, n2);

else

    % First circular arc: P0, T0 -> P1
    arc1_pts = build_arc_forward(S.P0, S.T0, S.P1, n1);

    % Second circular arc: P1 -> P2,
    % generated backward from P2, -T2 -> P1, then flipped.
    arc2_pts = build_arc_backward_then_flip(S.P2, -S.T2, S.P1, n2);
end

end

function arc_pts = build_arc_forward(A, Ta, B, N)

[~,R,theta,basis,~] = circle_from_start_tangent_to_point(A,Ta,B);

if isinf(R) || theta == 0
    a = linspace(0,1,N);
    arc_pts = A + (B-A).*a;
else
    phi = linspace(0,theta,N);
    arc_pts = A + basis.u.*(R*sin(phi)) + basis.w.*(R*(1-cos(phi)));
end

end

function arc_pts = build_arc_backward_then_flip(A, Ta, B, N)

arc_backward = build_arc_forward(A, Ta, B, N);
arc_pts = fliplr(arc_backward);

end

function [s1, s2] = arc_lengths_by_mode(P0,T0,P1,P2,T2_given,mode)

if isLineArcMode(mode)
    s1 = norm(P1 - P0);

    [~,R2,theta2,~,~] = circle_from_start_tangent_to_point(P2,-T2_given,P1);

    if isinf(R2) || theta2 == 0
        s2 = norm(P2 - P1);
    else
        s2 = abs(R2) * abs(theta2);
    end

else
    [~,R1,theta1,~,~] = circle_from_start_tangent_to_point(P0,T0,P1);
    [~,R2,theta2,~,~] = circle_from_start_tangent_to_point(P2,-T2_given,P1);

    if isinf(R1) || theta1 == 0
        s1 = norm(P1 - P0);
    else
        s1 = abs(R1) * abs(theta1);
    end

    if isinf(R2) || theta2 == 0
        s2 = norm(P2 - P1);
    else
        s2 = abs(R2) * abs(theta2);
    end
end

end

%% ========================================================================
%               Circle from start point, tangent, and target point
% ========================================================================

function [C,R,theta,basis,T_end] = circle_from_start_tangent_to_point(A,Ta,B)

u = Ta / norm(Ta);

d = B - A;
d_perp = d - u * dot(u,d);

if norm(d_perp) < 1e-12
    C = [NaN; NaN; NaN];
    R = Inf;
    theta = 0;

    w = pick_perp(u);
    n = cross(u,w);
    n = n / norm(n);

    basis.u = u;
    basis.w = w;
    basis.n = n;

    T_end = u;
    return;
end

w = d_perp / norm(d_perp);
n = cross(u,w);
n = n / norm(n);

x = dot(d,u);
y = dot(d,w);

if abs(y) < 1e-12
    C = [NaN; NaN; NaN];
    R = Inf;
    theta = 0;

    basis.u = u;
    basis.w = w;
    basis.n = n;

    T_end = u;
    return;
end

R = (x^2 + y^2) / (2*y);
theta = 2 * atan2(y,x);

C = A + R*w;

T_end = cos(theta)*u + sin(theta)*w;
T_end = T_end / norm(T_end);

basis.u = u;
basis.w = w;
basis.n = n;

end

%% ========================================================================
%                           Projection helpers
% ========================================================================

function P = project_point_to_plane(P, P0, n)

n = n / norm(n);
P = P - n * dot(P - P0, n);

end

function v = project_vec_to_plane(v, n)

n = n / norm(n);
v = v - n * dot(v,n);

if norm(v) < 1e-9
    error('Vector is almost perpendicular to the target plane. Cannot project safely.');
end

v = v / norm(v);

end

function w = pick_perp(v)

v = v / norm(v);

if abs(v(1)) < 0.9
    t = [1;0;0];
else
    t = [0;1;0];
end

w = t - v * dot(v,t);
w = w / norm(w);

end

%% ========================================================================
%                           Drawing helpers
% ========================================================================

function showCircle1(S,C1)

set(S.g.C1,'XData',C1(1),'YData',C1(2),'ZData',C1(3));
set(S.g.tC1,'Position',C1.','String','  C1');

set(S.g.rad1a,'XData',[C1(1) S.P0(1)], ...
               'YData',[C1(2) S.P0(2)], ...
               'ZData',[C1(3) S.P0(3)]);

set(S.g.rad1b,'XData',[C1(1) S.P1(1)], ...
               'YData',[C1(2) S.P1(2)], ...
               'ZData',[C1(3) S.P1(3)]);

end

function showCircle2(S,C2)

set(S.g.C2,'XData',C2(1),'YData',C2(2),'ZData',C2(3));
set(S.g.tC2,'Position',C2.','String','  C2');

set(S.g.rad2a,'XData',[C2(1) S.P1(1)], ...
               'YData',[C2(2) S.P1(2)], ...
               'ZData',[C2(3) S.P1(3)]);

set(S.g.rad2b,'XData',[C2(1) S.P2(1)], ...
               'YData',[C2(2) S.P2(2)], ...
               'ZData',[C2(3) S.P2(3)]);

end

function hideCircle1(S)

set(S.g.C1,'XData',nan,'YData',nan,'ZData',nan);
set(S.g.tC1,'Position',[nan nan nan],'String','');

set(S.g.rad1a,'XData',nan,'YData',nan,'ZData',nan);
set(S.g.rad1b,'XData',nan,'YData',nan,'ZData',nan);

end

function hideCircle2(S)

set(S.g.C2,'XData',nan,'YData',nan,'ZData',nan);
set(S.g.tC2,'Position',[nan nan nan],'String','');

set(S.g.rad2a,'XData',nan,'YData',nan,'ZData',nan);
set(S.g.rad2b,'XData',nan,'YData',nan,'ZData',nan);

end

function updateAxisLimits(S)

pts = [S.P0, S.P1, S.P2];

if isfield(S,'trajPts') && ~isempty(S.trajPts)
    pts = [pts, S.trajPts];
end

pts = pts(:,all(isfinite(pts),1));

if isempty(pts)
    return;
end

mins = min(pts,[],2);
maxs = max(pts,[],2);

span = max(maxs - mins);
if span < 1
    span = 100;
end

pad = 0.20 * span;

xlim(S.ax,[mins(1)-pad, maxs(1)+pad]);
ylim(S.ax,[mins(2)-pad, maxs(2)+pad]);
zlim(S.ax,[mins(3)-pad, maxs(3)+pad]);

axis(S.ax,'equal');

end

function [txt, col] = len_label(s, smin, smax)

ok = (s >= smin && s <= smax);

if ok
    txt = 'OK';
    col = [0 0.55 0];
else
    txt = 'OUT';
    col = [0.85 0 0];
end

end

%% ========================================================================
%                           Math helpers
% ========================================================================

function X = rayPlaneIntersect(P, Q, P0, n)

v = Q - P;
denom = dot(v,n);

if abs(denom) < 1e-12
    X = [NaN; NaN; NaN];
    return;
end

t = dot(P0 - P,n) / denom;
X = P + t*v;

end

function [x, ok] = safeSolve(A,b)

ok = true;

try
    x = A\b;

    if any(~isfinite(x))
        ok = false;
    end

catch
    ok = false;
    x = nan(size(b));
end

end