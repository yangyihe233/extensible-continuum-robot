function fixedPoint_20_randomIK()
clc;
close all;

%% =========================================================
% Fixed target
% =========================================================
pTarget = [80; 20; 200];      % mm

Nsol     = 20;                % collect 20 different IK solutions
errLimit = 1.0;               % each accepted solution: tip error < 1 mm

%% =========================================================
% eRDCR configuration ranges
% q = [theta1 phi1 ds1 theta2 phi2 ds2]^T
% =========================================================
theta1_deg_rng = [1, 90];
theta2_deg_rng = [1, 180];
phi_rng        = [-pi, pi];
ds_rng         = [45, 150];

% reproducible random initial guesses
rng(1);

%% =========================================================
% Same velocity limits / W_ext
% =========================================================
thdotMax = deg2rad(40);      % rad/s
phdotMax = deg2rad(60);      % rad/s
dsdotMax = 50;               % mm/s

W_ext = diag(1 ./ ...
    ([thdotMax phdotMax dsdotMax ...
      thdotMax phdotMax dsdotMax].^2));

%% =========================================================
% fmincon bounds
% =========================================================
lb = [ ...
    deg2rad(theta1_deg_rng(1));
    phi_rng(1);
    ds_rng(1);
    deg2rad(theta2_deg_rng(1));
    phi_rng(1);
    ds_rng(1)];

ub = [ ...
    deg2rad(theta1_deg_rng(2));
    phi_rng(2);
    ds_rng(2);
    deg2rad(theta2_deg_rng(2));
    phi_rng(2);
    ds_rng(2)];

qScale = ub - lb;

%% =========================================================
% Search settings
% =========================================================

% Maximum random initial guesses attempted for each accepted solution
maxTrialsPerSolution = 150;

% Require different solutions in [ds1, ds2] space.
% If collecting 20 solutions becomes difficult,
% reduce this from 2.0 to 1.0.
minDsDistance = 2.0;      % mm

% Very small regularization toward the random seed.
% This encourages fmincon to settle on different redundant solutions.
wSeed = 1e-5;

opts = optimoptions('fmincon', ...
    'Display','off', ...
    'Algorithm','sqp', ...
    'MaxIterations',500, ...
    'MaxFunctionEvaluations',5000, ...
    'OptimalityTolerance',1e-10, ...
    'StepTolerance',1e-10, ...
    'ConstraintTolerance',1e-9);

%% =========================================================
% Storage
% =========================================================
Q_all      = nan(Nsol,6);
L_all      = nan(Nsol,6);

ds1_all    = nan(Nsol,1);
ds2_all    = nan(Nsol,1);

tip_all    = nan(Nsol,3);
err_all    = nan(Nsol,1);

lambda_all = nan(Nsol,3);

omega_all  = nan(Nsol,1);
V_all      = nan(Nsol,1);

%% =========================================================
% Find 20 different IK solutions
% =========================================================
fprintf('\n');
fprintf('====================================================\n');
fprintf('Fixed target = [%.1f %.1f %.1f] mm\n', ...
    pTarget(1), pTarget(2), pTarget(3));
fprintf('Need %d different IK solutions\n', Nsol);
fprintf('Required tip error < %.2f mm\n', errLimit);
fprintf('Minimum ds-space distance = %.2f mm\n', minDsDistance);
fprintf('====================================================\n\n');

for s = 1:Nsol

    accepted = false;

    for trial = 1:maxTrialsPerSolution

        %% -------------------------------------------------
        % Random initial configuration
        % --------------------------------------------------
        q0 = lb + (ub-lb).*rand(6,1);

        %% -------------------------------------------------
        % Optimization objective
        %
        % Main term:
        %   ||p_tip(q) - pTarget||^2
        %
        % Tiny secondary term:
        %   stay somewhat close to this random seed
        %
        % Different q0 therefore encourages different
        % redundant configurations.
        % --------------------------------------------------
        objective = @(q) ...
            sum((tip_twoSeg_from_q_ext(q) - pTarget).^2) ...
            + wSeed * sum(((q-q0)./qScale).^2);

        %% -------------------------------------------------
        % Refine using fmincon
        % --------------------------------------------------
        [qOpt,~,exitflag] = fmincon( ...
            objective, ...
            q0, ...
            [],[],[],[], ...
            lb,ub, ...
            [], ...
            opts);

        tipOpt = tip_twoSeg_from_q_ext(qOpt);
        err    = norm(tipOpt - pTarget);

        fprintf('Solution %02d | trial %03d | error = %.6f mm', ...
            s, trial, err);

        %% -------------------------------------------------
        % Accuracy check
        % --------------------------------------------------
        if exitflag <= 0 || err >= errLimit
            fprintf('  -> reject accuracy\n');
            continue;
        end

        %% -------------------------------------------------
        % Reject nearly identical [ds1, ds2] solutions
        % --------------------------------------------------
        if s > 1

            oldDS = [ ...
                ds1_all(1:s-1), ...
                ds2_all(1:s-1)];

            newDS = [ ...
                qOpt(3), ...
                qOpt(6)];

            dsDistance = sqrt( ...
                sum((oldDS - newDS).^2,2));

            minDist = min(dsDistance);

            if minDist < minDsDistance
                fprintf('  -> reject similar ds (%.3f mm)\n', minDist);
                continue;
            end
        end

        %% -------------------------------------------------
        % Accepted configuration
        % --------------------------------------------------
        q = qOpt;

        ds1 = q(3);
        ds2 = q(6);

        %% six rod lengths
        L = L_from_theta_phi_ds_twoSeg( ...
            q(1),q(2),q(3), ...
            q(4),q(5),q(6));

        %% -------------------------------------------------
        % Analytic Jacobian
        % --------------------------------------------------
        J = jacobian_tip_ext_analytic(q);

        %% -------------------------------------------------
        % Weighted manipulability ellipsoid
        %
        % A = J W^{-1} J^T
        % --------------------------------------------------
        A = J * (W_ext \ eye(6)) * J.';
        A = (A + A.') / 2;

        %% eigenvalues of A
        lam = eig(A);
        lam = max(real(lam),0);
        lam = sort(lam,'ascend');

        %% -------------------------------------------------
        % Manipulability volume index
        %
        % omega = sqrt(lambda1*lambda2*lambda3)
        %       = sqrt(det(A))
        % --------------------------------------------------
        omega = sqrt(prod(lam));

        %% Actual geometric volume of ellipsoid
        Vellipsoid = (4*pi/3) * omega;

        %% -------------------------------------------------
        % Store solution
        % --------------------------------------------------
        Q_all(s,:)      = q.';
        L_all(s,:)      = L.';

        ds1_all(s)      = ds1;
        ds2_all(s)      = ds2;

        tip_all(s,:)    = tipOpt.';
        err_all(s)      = err;

        lambda_all(s,:) = lam.';

        omega_all(s)    = omega;
        V_all(s)        = Vellipsoid;

        accepted = true;

        fprintf(['  -> ACCEPT\n' ...
                 '   ds1 = %.3f mm\n' ...
                 '   ds2 = %.3f mm\n' ...
                 '   total = %.3f mm\n' ...
                 '   omega = %.6g\n' ...
                 '   error = %.6f mm\n\n'], ...
                 ds1, ...
                 ds2, ...
                 ds1+ds2, ...
                 omega, ...
                 err);

        break;
    end

    %% -------------------------------------------------
    % Failed to find one of the 20 configurations
    % --------------------------------------------------
    if ~accepted
        error([ ...
            'Could not obtain distinct solution %d.\n' ...
            'Try:\n' ...
            '1) reduce minDsDistance from %.1f to 1.0 mm, or\n' ...
            '2) increase maxTrialsPerSolution.'], ...
            s, minDsDistance);
    end
end

%% =========================================================
% Summary
% =========================================================
fprintf('\n');
fprintf('==================== SUMMARY ====================\n');

fprintf('ds1 range      : %.3f -- %.3f mm\n', ...
    min(ds1_all), ...
    max(ds1_all));

fprintf('ds2 range      : %.3f -- %.3f mm\n', ...
    min(ds2_all), ...
    max(ds2_all));

fprintf('total ds range : %.3f -- %.3f mm\n', ...
    min(ds1_all+ds2_all), ...
    max(ds1_all+ds2_all));

fprintf('\n');

fprintf('omega range    : %.6g -- %.6g\n', ...
    min(omega_all), ...
    max(omega_all));

fprintf('omega mean     : %.6g\n', ...
    mean(omega_all));

fprintf('omega std      : %.6g\n', ...
    std(omega_all));

fprintf('omega CV       : %.3f %%\n', ...
    100*std(omega_all)/mean(omega_all));

fprintf('\n');

fprintf('maximum IK error = %.6f mm\n', ...
    max(err_all));

fprintf('=================================================\n');


%% =========================================================
% Colors
% =========================================================
cSalmon = [246 153 141] / 255;   % Segment 2
cMint   = [164 218 204] / 255;   % Segment 1


%% =========================================================
% FIGURE 1
% 20 stacked bars: ds1 + ds2
% =========================================================
fig1 = figure( ...
    'Color','w', ...
    'Position',[150 150 950 500]);

x = 1:Nsol;

b = bar( ...
    x, ...
    [ds1_all ds2_all], ...
    'stacked', ...
    'BarWidth',0.72, ...
    'EdgeColor','none');

% Segment 1 = lower mint
b(1).FaceColor = cMint;

% Segment 2 = upper salmon
b(2).FaceColor = cSalmon;

xlabel('Random IK solution');

ylabel('Segment length [mm]');

xticks(1:Nsol);

xlim([0.3 Nsol+0.7]);

set(gca, ...
    'FontSize',12, ...
    'LineWidth',1.0, ...
    'TickDir','out');

box on;

legend( ...
    {'Segment 1','Segment 2'}, ...
    'Location','northwest', ...
    'Box','off');

title( ...
    '20 redundant IK solutions at p_{tip} = [80, 20, 200]^T mm');

%% Export
exportgraphics( ...
    fig1, ...
    'fixed_point_20IK_lengths.pdf', ...
    'ContentType','vector');

exportgraphics( ...
    fig1, ...
    'fixed_point_20IK_lengths.png', ...
    'Resolution',600);


%% =========================================================
% FIGURE 2
% Manipulability volume index omega
% =========================================================
fig2 = figure( ...
    'Color','w', ...
    'Position',[180 180 950 450]);

plot( ...
    x, ...
    omega_all, ...
    '-o', ...
    'LineWidth',1.5, ...
    'MarkerSize',6);

hold on;

%% mean line
yline( ...
    mean(omega_all), ...
    '--', ...
    sprintf('Mean = %.4g',mean(omega_all)), ...
    'LabelHorizontalAlignment','left', ...
    'LineWidth',1.1);

xlabel('Random IK solution');

ylabel('\omega = \surd(\lambda_1\lambda_2\lambda_3)');

xticks(1:Nsol);

xlim([1 Nsol]);

%% ---------------------------------------------------------
% Zoom y-axis around actual omega variation
% Important here because we want to see whether omega really
% changes among redundant solutions at exactly the same tip.
% ----------------------------------------------------------
dy = max(omega_all) - min(omega_all);

if dy > 0

    ylim([ ...
        min(omega_all) - 0.15*dy, ...
        max(omega_all) + 0.15*dy]);

end

set(gca, ...
    'FontSize',12, ...
    'LineWidth',1.0, ...
    'TickDir','out');

box on;
grid on;

title( ...
    'Manipulability volume at the same tip position');

%% Export
exportgraphics( ...
    fig2, ...
    'fixed_point_20IK_omega.pdf', ...
    'ContentType','vector');

exportgraphics( ...
    fig2, ...
    'fixed_point_20IK_omega.png', ...
    'Resolution',600);


%% =========================================================
% Save all results to CSV
% =========================================================
solution_id = (1:Nsol).';

T = table( ...
    solution_id, ...
    repmat(pTarget(1),Nsol,1), ...
    repmat(pTarget(2),Nsol,1), ...
    repmat(pTarget(3),Nsol,1), ...
    rad2deg(Q_all(:,1)), ...
    rad2deg(Q_all(:,2)), ...
    ds1_all, ...
    rad2deg(Q_all(:,4)), ...
    rad2deg(Q_all(:,5)), ...
    ds2_all, ...
    ds1_all + ds2_all, ...
    L_all(:,1), ...
    L_all(:,2), ...
    L_all(:,3), ...
    L_all(:,4), ...
    L_all(:,5), ...
    L_all(:,6), ...
    tip_all(:,1), ...
    tip_all(:,2), ...
    tip_all(:,3), ...
    err_all, ...
    lambda_all(:,1), ...
    lambda_all(:,2), ...
    lambda_all(:,3), ...
    omega_all, ...
    V_all, ...
    'VariableNames', { ...
        'solution_id', ...
        'target_x_mm', ...
        'target_y_mm', ...
        'target_z_mm', ...
        'theta1_deg', ...
        'phi1_deg', ...
        'ds1_mm', ...
        'theta2_deg', ...
        'phi2_deg', ...
        'ds2_mm', ...
        'total_ds_mm', ...
        'L1_mm', ...
        'L2_mm', ...
        'L3_mm', ...
        'L4_mm', ...
        'L5_mm', ...
        'L6_mm', ...
        'tip_x_mm', ...
        'tip_y_mm', ...
        'tip_z_mm', ...
        'error_mm', ...
        'lambda1', ...
        'lambda2', ...
        'lambda3', ...
        'omega', ...
        'ellipsoid_volume'});

writetable( ...
    T, ...
    'fixed_point_20_random_IK.csv');


%% =========================================================
% Final messages
% =========================================================
fprintf('\nSaved files:\n');
fprintf('  fixed_point_20_random_IK.csv\n');
fprintf('  fixed_point_20IK_lengths.pdf\n');
fprintf('  fixed_point_20IK_lengths.png\n');
fprintf('  fixed_point_20IK_omega.pdf\n');
fprintf('  fixed_point_20IK_omega.png\n');

end


%% ========================================================================
%% Analytic Jacobian
%% q = [theta1 phi1 ds1 theta2 phi2 ds2]^T
%% ========================================================================
function J = jacobian_tip_ext_analytic(q)

th1 = q(1);
ph1 = q(2);
ds1 = q(3);

th2 = q(4);
ph2 = q(5);
ds2 = q(6);

p2 = seg_p(th2,ph2,ds2);

R1 = ...
    Rz(ph1) * ...
    Ry(th1) * ...
    Rz(-ph1);

%% derivatives of R1
dR_dth1 = ...
    Rz(ph1) * ...
    dRy_dth(th1) * ...
    Rz(-ph1);

dR_dph1 = ...
      dRz_dph(ph1) * ...
      Ry(th1) * ...
      Rz(-ph1) ...
    + Rz(ph1) * ...
      Ry(th1) * ...
      dRzminus_dph(ph1);

%% segment 1 derivatives
dp1_dth1 = ...
    seg_dp_dth(th1,ph1,ds1);

dp1_dph1 = ...
    seg_dp_dph(th1,ph1,ds1);

dp1_dds1 = ...
    seg_dp_dds(th1,ph1,ds1);

%% segment 2 derivatives
dp2_dth2 = ...
    seg_dp_dth(th2,ph2,ds2);

dp2_dph2 = ...
    seg_dp_dph(th2,ph2,ds2);

dp2_dds2 = ...
    seg_dp_dds(th2,ph2,ds2);

%% Jacobian
J = zeros(3,6);

J(:,1) = ...
    dp1_dth1 + ...
    dR_dth1*p2;

J(:,2) = ...
    dp1_dph1 + ...
    dR_dph1*p2;

J(:,3) = ...
    dp1_dds1;

J(:,4) = ...
    R1*dp2_dth2;

J(:,5) = ...
    R1*dp2_dph2;

J(:,6) = ...
    R1*dp2_dds2;

end


%% ========================================================================
%% Forward kinematics
%% ========================================================================
function tip = tip_twoSeg_from_q_ext(q)

th1 = q(1);
ph1 = q(2);
ds1 = q(3);

th2 = q(4);
ph2 = q(5);
ds2 = q(6);

%% segment 1
p1 = seg_p( ...
    th1, ...
    ph1, ...
    ds1);

%% segment 2
p2 = seg_p( ...
    th2, ...
    ph2, ...
    ds2);

%% segment 1 rotation
R1 = ...
    Rz(ph1) * ...
    Ry(th1) * ...
    Rz(-ph1);

%% final tip
tip = ...
    p1 + ...
    R1*p2;

end


%% ========================================================================
%% Single-segment position
%% ========================================================================
function p = seg_p(th,ph,ds)

a = 1 - cos(th);
b = sin(th);

f = ...
    ds / max(th,1e-12);

p = ...
    f * [ ...
        a*cos(ph);
        a*sin(ph);
        b];

end


%% ========================================================================
%% derivative wrt ds
%% ========================================================================
function dp = seg_dp_dds(th,ph,ds) %#ok<INUSD>

a = ...
    1 - cos(th);

b = ...
    sin(th);

dp = ...
    (1/max(th,1e-12)) * ...
    [ ...
        a*cos(ph);
        a*sin(ph);
        b];

end


%% ========================================================================
%% derivative wrt phi
%% ========================================================================
function dp = seg_dp_dph(th,ph,ds)

a = ...
    1 - cos(th);

f = ...
    ds/max(th,1e-12);

dp = ...
    f * [ ...
        -a*sin(ph);
         a*cos(ph);
         0];

end


%% ========================================================================
%% derivative wrt theta
%% ========================================================================
function dp = seg_dp_dth(th,ph,ds)

a  = ...
    1 - cos(th);

b  = ...
    sin(th);

ct = ...
    cos(th);

f = ...
    ds/max(th,1e-12);

g = ...
    b - a/max(th,1e-12);

h = ...
    ct - b/max(th,1e-12);

dp = ...
    f * [ ...
        g*cos(ph);
        g*sin(ph);
        h];

end


%% ========================================================================
%% Rotation around z
%% ========================================================================
function R = Rz(ph)

c = cos(ph);
s = sin(ph);

R = [ ...
     c  -s   0;
     s   c   0;
     0   0   1];

end


%% ========================================================================
%% Rotation around y
%% ========================================================================
function R = Ry(th)

c = cos(th);
s = sin(th);

R = [ ...
     c   0   s;
     0   1   0;
    -s   0   c];

end


%% ========================================================================
%% dRz/dphi
%% ========================================================================
function dR = dRz_dph(ph)

c = cos(ph);
s = sin(ph);

dR = [ ...
    -s  -c   0;
     c  -s   0;
     0   0   0];

end


%% ========================================================================
%% derivative of Rz(-phi) wrt phi
%% ========================================================================
function dR = dRzminus_dph(ph)

c = cos(ph);
s = sin(ph);

dR = [ ...
    -s   c   0;
    -c  -s   0;
     0   0   0];

end


%% ========================================================================
%% dRy/dtheta
%% ========================================================================
function dR = dRy_dth(th)

c = cos(th);
s = sin(th);

dR = [ ...
    -s   0   c;
     0   0   0;
    -c   0  -s];

end


%% ========================================================================
%% Convert theta, phi, ds -> six rod lengths
%%
%% Segment 1: L1,L2,L3
%% Segment 2: L4,L5,L6
%% ========================================================================
function L = L_from_theta_phi_ds_twoSeg( ...
    th1,ph1,ds1, ...
    th2,ph2,ds2)

D = 11;

alpha = [ ...
    0;
    2*pi/3;
    4*pi/3];

%% first segment
L1 = ...
    ds1 + ...
    D*th1*cos(ph1-alpha);

%% second segment
L2 = ...
    ds2 + ...
    D*th2*cos(ph2-alpha);

%% protection
L1 = ...
    max(L1,1e-6);

L2 = ...
    max(L2,1e-6);

%% six rods
L = [ ...
    L1;
    L2];

end