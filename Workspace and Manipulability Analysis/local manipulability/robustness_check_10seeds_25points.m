function robustness_check_10seeds_25points()
clc;
close all;

%% =========================================================
%  Robustness check for the existing 25-point Figure
%
%  Idea:
%    - Keep the manuscript Figure unchanged.
%    - Repeat the SAME 25-point random-IK scan with 10 RNG seeds.
%    - At each seed and each z, solve one FIX IK and one EXT IK.
%    - Compare omega_EXT / omega_FIX.
%    - Report how often EXT > FIX, and the median/IQR of the ratio.
%
%  Path:
%    p(z) = [80, 20, z]^T mm, z = 140:5:260
% =========================================================

%% ---------------- user settings ----------------
seeds  = 1:10;
z_list = (140:5:260).';
xy     = [80; 20];

% Keep these the SAME as the current 25-point manuscript code.
theta1_deg_rng = [1, 90];
theta2_deg_rng = [1, 180];
phi_rng        = [-pi, pi];

ds_fix = 150;
ds_rng = [45, 150];

N_IK_fix = 100000;
N_IK_ext = 150000;

% Same quality gate as the original scan.
% A FIX-vs-EXT comparison is counted in the robustness statistics
% only when BOTH IK solutions are within this error.
tolIK = 8.0;  % mm

%% =========================================================
%  SAME weighted manipulability definition as manuscript scan
%
%  IMPORTANT:
%  If the current manuscript Figure was generated with
%  dsdotMax = 50 instead of 60, change ONLY this line to 50.
% =========================================================
thdotMax = deg2rad(40);   % rad/s
phdotMax = deg2rad(60);   % rad/s
dsdotMax = 60;            % mm/s

W_fix = diag(1 ./ ...
    ([thdotMax phdotMax thdotMax phdotMax].^2));

W_ext = diag(1 ./ ...
    ([thdotMax phdotMax dsdotMax ...
      thdotMax phdotMax dsdotMax].^2));

%% =========================================================
%  Preallocate
% =========================================================
nSeed = numel(seeds);
nZ    = numel(z_list);

omegaFix = nan(nSeed,nZ);
omegaExt = nan(nSeed,nZ);

errFix = nan(nSeed,nZ);
errExt = nan(nSeed,nZ);

% Save the chosen segment lengths too, for diagnostics.
ds1Ext = nan(nSeed,nZ);
ds2Ext = nan(nSeed,nZ);

fprintf('\n');
fprintf('==============================================================\n');
fprintf('ROBUSTNESS CHECK\n');
fprintf('10 seeds x 25 workspace points = %d FIX/EXT comparisons\n', ...
    nSeed*nZ);
fprintf('p(z) = [80, 20, z]^T mm, z = 140:5:260\n');
fprintf('Valid-pair gate: BOTH IK errors <= %.2f mm\n', tolIK);
fprintf('==============================================================\n\n');

%% =========================================================
%  Repeat the complete 25-point scan for each random seed
% =========================================================
for is = 1:nSeed

    seedNow = seeds(is);
    rng(seedNow,'twister');

    fprintf('\n================ SEED %d ================\n', seedNow);

    for iz = 1:nZ

        z = z_list(iz);
        pTarget = [xy; z];

        %% ---------------- FIX random IK ----------------
        fix = ik_random_fix( ...
            pTarget, ...
            N_IK_fix, ...
            theta1_deg_rng, ...
            theta2_deg_rng, ...
            phi_rng, ...
            ds_fix);

        errFix(is,iz) = norm(fix.tip - pTarget);

        Jfix = jacobian_tip_fix_analytic(fix.q, ds_fix);

        Afix = Jfix * (W_fix \ eye(4)) * Jfix.';
        Afix = (Afix + Afix.')/2;

        lamFix = max(real(eig(Afix)),0);

        omegaFix(is,iz) = sqrt(prod(lamFix));

        %% ---------------- EXT random IK ----------------
        ext = ik_random_ext( ...
            pTarget, ...
            N_IK_ext, ...
            theta1_deg_rng, ...
            theta2_deg_rng, ...
            phi_rng, ...
            ds_rng);

        errExt(is,iz) = norm(ext.tip - pTarget);

        Jext = jacobian_tip_ext_analytic(ext.q);

        Aext = Jext * (W_ext \ eye(6)) * Jext.';
        Aext = (Aext + Aext.')/2;

        lamExt = max(real(eig(Aext)),0);

        omegaExt(is,iz) = sqrt(prod(lamExt));

        ds1Ext(is,iz) = ext.q(3);
        ds2Ext(is,iz) = ext.q(6);

        %% ---------------- print ----------------
        ratioNow = omegaExt(is,iz) / max(omegaFix(is,iz),eps);
        validNow = errFix(is,iz) <= tolIK && errExt(is,iz) <= tolIK;

        fprintf(['seed=%2d | z=%5.1f | ' ...
                 'eFIX=%6.2f eEXT=%6.2f | ' ...
                 'omegaFIX=%9.3g omegaEXT=%9.3g | ' ...
                 'ratio=%6.3f | valid=%d\n'], ...
                 seedNow, z, ...
                 errFix(is,iz), errExt(is,iz), ...
                 omegaFix(is,iz), omegaExt(is,iz), ...
                 ratioNow, validNow);
    end
end

%% =========================================================
%  Comparison statistics
% =========================================================
ratio = omegaExt ./ omegaFix;

validPair = ...
    isfinite(ratio) & ...
    errFix <= tolIK & ...
    errExt <= tolIK;

extWins = (omegaExt > omegaFix) & validPair;

nTotal = numel(validPair);
nValid = sum(validPair(:));
nWins  = sum(extWins(:));

overallWinRate = 100 * nWins / max(nValid,1);

ratioValid = ratio(validPair);

overallMedianRatio = median_local(ratioValid);
overallQ25Ratio    = percentile_local(ratioValid,25);
overallQ75Ratio    = percentile_local(ratioValid,75);

fprintf('\n\n');
fprintf('==============================================================\n');
fprintf('OVERALL ROBUSTNESS RESULT\n');
fprintf('==============================================================\n');
fprintf('All attempted comparisons : %d\n', nTotal);
fprintf('Valid FIX/EXT pairs       : %d / %d (%.1f%%)\n', ...
    nValid, nTotal, 100*nValid/nTotal);
fprintf('EXT > FIX among valid     : %d / %d (%.1f%%)\n', ...
    nWins, nValid, overallWinRate);
fprintf('Median omegaEXT/omegaFIX  : %.4f\n', overallMedianRatio);
fprintf('Ratio IQR [Q25,Q75]       : [%.4f, %.4f]\n', ...
    overallQ25Ratio, overallQ75Ratio);
fprintf('==============================================================\n');

%% =========================================================
%  Per-z summary
% =========================================================
nValidZ       = zeros(nZ,1);
winRateZ      = nan(nZ,1);
medianRatioZ  = nan(nZ,1);
q25RatioZ     = nan(nZ,1);
q75RatioZ     = nan(nZ,1);
medianOmegaFixZ = nan(nZ,1);
medianOmegaExtZ = nan(nZ,1);

for iz = 1:nZ

    mask = validPair(:,iz);

    nValidZ(iz) = sum(mask);

    if nValidZ(iz) > 0

        rz = ratio(mask,iz);

        winRateZ(iz) = ...
            100 * sum(omegaExt(mask,iz) > omegaFix(mask,iz)) ...
            / nValidZ(iz);

        medianRatioZ(iz) = median_local(rz);
        q25RatioZ(iz)    = percentile_local(rz,25);
        q75RatioZ(iz)    = percentile_local(rz,75);

        medianOmegaFixZ(iz) = median_local(omegaFix(mask,iz));
        medianOmegaExtZ(iz) = median_local(omegaExt(mask,iz));
    end
end

Tz = table( ...
    z_list, ...
    nValidZ, ...
    winRateZ, ...
    medianRatioZ, ...
    q25RatioZ, ...
    q75RatioZ, ...
    medianOmegaFixZ, ...
    medianOmegaExtZ, ...
    'VariableNames', { ...
        'z_mm', ...
        'n_valid_pairs', ...
        'ext_win_rate_pct', ...
        'median_omega_ratio_ext_over_fix', ...
        'q25_omega_ratio', ...
        'q75_omega_ratio', ...
        'median_omega_fix', ...
        'median_omega_ext'});

writetable(Tz,'robustness_by_z.csv');

%% =========================================================
%  Per-seed summary
% =========================================================
nValidSeed      = zeros(nSeed,1);
winRateSeed     = nan(nSeed,1);
medianRatioSeed = nan(nSeed,1);

for is = 1:nSeed

    mask = validPair(is,:);

    nValidSeed(is) = sum(mask);

    if nValidSeed(is) > 0

        rSeed = ratio(is,mask);

        winRateSeed(is) = ...
            100 * sum(omegaExt(is,mask) > omegaFix(is,mask)) ...
            / nValidSeed(is);

        medianRatioSeed(is) = median_local(rSeed);
    end
end

Tseed = table( ...
    seeds(:), ...
    nValidSeed, ...
    winRateSeed, ...
    medianRatioSeed, ...
    'VariableNames', { ...
        'seed', ...
        'n_valid_pairs', ...
        'ext_win_rate_pct', ...
        'median_omega_ratio_ext_over_fix'});

writetable(Tseed,'robustness_by_seed.csv');

%% =========================================================
%  Full 250-comparison CSV
% =========================================================
nRows = nSeed*nZ;

seedCol   = nan(nRows,1);
zCol      = nan(nRows,1);
errFixCol = nan(nRows,1);
errExtCol = nan(nRows,1);
omegaFixCol = nan(nRows,1);
omegaExtCol = nan(nRows,1);
ratioCol    = nan(nRows,1);
winCol      = false(nRows,1);
validCol    = false(nRows,1);
ds1Col      = nan(nRows,1);
ds2Col      = nan(nRows,1);

r = 0;

for is = 1:nSeed
    for iz = 1:nZ

        r = r + 1;

        seedCol(r) = seeds(is);
        zCol(r)    = z_list(iz);

        errFixCol(r) = errFix(is,iz);
        errExtCol(r) = errExt(is,iz);

        omegaFixCol(r) = omegaFix(is,iz);
        omegaExtCol(r) = omegaExt(is,iz);

        ratioCol(r) = ratio(is,iz);

        validCol(r) = validPair(is,iz);
        winCol(r)   = extWins(is,iz);

        ds1Col(r) = ds1Ext(is,iz);
        ds2Col(r) = ds2Ext(is,iz);
    end
end

Tall = table( ...
    seedCol, ...
    zCol, ...
    errFixCol, ...
    errExtCol, ...
    omegaFixCol, ...
    omegaExtCol, ...
    ratioCol, ...
    winCol, ...
    validCol, ...
    ds1Col, ...
    ds2Col, ...
    'VariableNames', { ...
        'seed', ...
        'z_mm', ...
        'fix_error_mm', ...
        'ext_error_mm', ...
        'omega_fix', ...
        'omega_ext', ...
        'omega_ratio_ext_over_fix', ...
        'ext_gt_fix', ...
        'valid_pair', ...
        'ext_ds1_mm', ...
        'ext_ds2_mm'});

writetable(Tall,'robustness_all_250_comparisons.csv');

%% =========================================================
%  Save raw MAT as well
% =========================================================
save('robustness_10seeds_25points.mat', ...
    'seeds','z_list', ...
    'omegaFix','omegaExt', ...
    'errFix','errExt', ...
    'ratio','validPair','extWins', ...
    'ds1Ext','ds2Ext', ...
    'Tz','Tseed','Tall');

%% =========================================================
%  Figure A:
%  Median omega ratio across 10 seeds + IQR
% =========================================================
fig1 = figure( ...
    'Color','w', ...
    'Position',[150 150 900 470]);

hold on;

% IQR band
xBand = [z_list; flipud(z_list)];
yBand = [q25RatioZ; flipud(q75RatioZ)];

hBand = fill( ...
    xBand, yBand, [0.82 0.82 0.82], ...
    'EdgeColor','none', ...
    'FaceAlpha',0.45);

hMed = plot( ...
    z_list, medianRatioZ, ...
    '-o', ...
    'LineWidth',1.7, ...
    'MarkerSize',5);

hOne = yline( ...
    1, ...
    'k--', ...
    'LineWidth',1.2);

xlabel('z [mm]');
ylabel('\omega_{EXT} / \omega_{FIX}');

title('Robustness across 10 random seeds');

xlim([min(z_list) max(z_list)]);

set(gca, ...
    'FontSize',12, ...
    'LineWidth',1.0, ...
    'TickDir','out');

grid on;
box on;

legend( ...
    [hMed hBand hOne], ...
    {'Median ratio','IQR','Equal performance'}, ...
    'Location','best', ...
    'Box','off');

exportgraphics( ...
    fig1, ...
    'robustness_ratio_vs_z.pdf', ...
    'ContentType','vector');

exportgraphics( ...
    fig1, ...
    'robustness_ratio_vs_z.png', ...
    'Resolution',600);

%% =========================================================
%  Figure B:
%  Percentage of seeds where EXT > FIX at each z
% =========================================================
fig2 = figure( ...
    'Color','w', ...
    'Position',[180 180 900 430]);

bar( ...
    z_list, ...
    winRateZ, ...
    'BarWidth',0.72, ...
    'EdgeColor','none');

hold on;

yline(50,'k--','LineWidth',1.0);

xlabel('z [mm]');
ylabel('EXT > FIX [% of valid seeds]');

title('Consistency of EXT manipulability advantage');

ylim([0 105]);
xlim([min(z_list)-3 max(z_list)+3]);

set(gca, ...
    'FontSize',12, ...
    'LineWidth',1.0, ...
    'TickDir','out');

grid on;
box on;

exportgraphics( ...
    fig2, ...
    'robustness_winrate_vs_z.pdf', ...
    'ContentType','vector');

exportgraphics( ...
    fig2, ...
    'robustness_winrate_vs_z.png', ...
    'Resolution',600);

%% =========================================================
%  Figure C:
%  Per-seed overall win rate
% =========================================================
fig3 = figure( ...
    'Color','w', ...
    'Position',[210 210 760 400]);

bar( ...
    seeds, ...
    winRateSeed, ...
    'BarWidth',0.7, ...
    'EdgeColor','none');

xlabel('Random seed');
ylabel('EXT > FIX [% of valid z points]');

title('Robustness across complete 25-point scans');

ylim([0 105]);
xticks(seeds);

set(gca, ...
    'FontSize',12, ...
    'LineWidth',1.0, ...
    'TickDir','out');

grid on;
box on;

exportgraphics( ...
    fig3, ...
    'robustness_winrate_by_seed.pdf', ...
    'ContentType','vector');

exportgraphics( ...
    fig3, ...
    'robustness_winrate_by_seed.png', ...
    'Resolution',600);

%% =========================================================
%  Final output
% =========================================================
fprintf('\nSaved:\n');
fprintf('  robustness_all_250_comparisons.csv\n');
fprintf('  robustness_by_z.csv\n');
fprintf('  robustness_by_seed.csv\n');
fprintf('  robustness_10seeds_25points.mat\n');
fprintf('  robustness_ratio_vs_z.pdf/png\n');
fprintf('  robustness_winrate_vs_z.pdf/png\n');
fprintf('  robustness_winrate_by_seed.pdf/png\n');

end


%% ========================================================================
%% IK: FIX random search
%% q = [theta1; phi1; theta2; phi2]
%% ========================================================================
function out = ik_random_fix( ...
    pTarget, N, ...
    th1rng_deg, th2rng_deg, ...
    phirng, ds_fix)

bestErr = inf;

out.q   = nan(4,1);
out.tip = nan(3,1);
out.L   = nan(6,1);

for i = 1:N

    th1 = deg2rad(randu(th1rng_deg));
    th2 = deg2rad(randu(th2rng_deg));

    ph1 = randu(phirng);
    ph2 = randu(phirng);

    q = [th1; ph1; th2; ph2];

    tip = tip_twoSeg_from_q_fix(q,ds_fix);

    err = norm(tip-pTarget);

    if err < bestErr

        bestErr = err;

        out.q   = q;
        out.tip = tip;

        out.L = L_from_theta_phi_ds_twoSeg( ...
            th1,ph1,ds_fix, ...
            th2,ph2,ds_fix);
    end
end

end


%% ========================================================================
%% IK: EXT random search
%% q = [theta1; phi1; ds1; theta2; phi2; ds2]
%% ========================================================================
function out = ik_random_ext( ...
    pTarget, N, ...
    th1rng_deg, th2rng_deg, ...
    phirng, ds_rng)

bestErr = inf;

out.q   = nan(6,1);
out.tip = nan(3,1);
out.L   = nan(6,1);

for i = 1:N

    th1 = deg2rad(randu(th1rng_deg));
    th2 = deg2rad(randu(th2rng_deg));

    ph1 = randu(phirng);
    ph2 = randu(phirng);

    ds1 = randu(ds_rng);
    ds2 = randu(ds_rng);

    q = [ ...
        th1;
        ph1;
        ds1;
        th2;
        ph2;
        ds2];

    tip = tip_twoSeg_from_q_ext(q);

    err = norm(tip-pTarget);

    if err < bestErr

        bestErr = err;

        out.q   = q;
        out.tip = tip;

        out.L = L_from_theta_phi_ds_twoSeg( ...
            th1,ph1,ds1, ...
            th2,ph2,ds2);
    end
end

end


%% ========================================================================
%% Analytic Jacobian: FIX
%% ========================================================================
function J = jacobian_tip_fix_analytic(q,ds_fix)

th1 = q(1);
ph1 = q(2);

th2 = q(3);
ph2 = q(4);

ds1 = ds_fix;
ds2 = ds_fix;

p2 = seg_p(th2,ph2,ds2);

R1 = Rz(ph1)*Ry(th1)*Rz(-ph1);

dR_dth1 = ...
    Rz(ph1)*dRy_dth(th1)*Rz(-ph1);

dR_dph1 = ...
      dRz_dph(ph1)*Ry(th1)*Rz(-ph1) ...
    + Rz(ph1)*Ry(th1)*dRzminus_dph(ph1);

dp1_dth1 = seg_dp_dth(th1,ph1,ds1);
dp1_dph1 = seg_dp_dph(th1,ph1,ds1);

dp2_dth2 = seg_dp_dth(th2,ph2,ds2);
dp2_dph2 = seg_dp_dph(th2,ph2,ds2);

J = zeros(3,4);

J(:,1) = dp1_dth1 + dR_dth1*p2;
J(:,2) = dp1_dph1 + dR_dph1*p2;
J(:,3) = R1*dp2_dth2;
J(:,4) = R1*dp2_dph2;

end


%% ========================================================================
%% Analytic Jacobian: EXT
%% ========================================================================
function J = jacobian_tip_ext_analytic(q)

th1 = q(1);
ph1 = q(2);
ds1 = q(3);

th2 = q(4);
ph2 = q(5);
ds2 = q(6);

p2 = seg_p(th2,ph2,ds2);

R1 = Rz(ph1)*Ry(th1)*Rz(-ph1);

dR_dth1 = ...
    Rz(ph1)*dRy_dth(th1)*Rz(-ph1);

dR_dph1 = ...
      dRz_dph(ph1)*Ry(th1)*Rz(-ph1) ...
    + Rz(ph1)*Ry(th1)*dRzminus_dph(ph1);

dp1_dth1 = seg_dp_dth(th1,ph1,ds1);
dp1_dph1 = seg_dp_dph(th1,ph1,ds1);
dp1_dds1 = seg_dp_dds(th1,ph1,ds1);

dp2_dth2 = seg_dp_dth(th2,ph2,ds2);
dp2_dph2 = seg_dp_dph(th2,ph2,ds2);
dp2_dds2 = seg_dp_dds(th2,ph2,ds2);

J = zeros(3,6);

J(:,1) = dp1_dth1 + dR_dth1*p2;
J(:,2) = dp1_dph1 + dR_dph1*p2;
J(:,3) = dp1_dds1;

J(:,4) = R1*dp2_dth2;
J(:,5) = R1*dp2_dph2;
J(:,6) = R1*dp2_dds2;

end


%% ========================================================================
%% FK: FIX
%% ========================================================================
function tip = tip_twoSeg_from_q_fix(q,ds_fix)

th1 = q(1);
ph1 = q(2);

th2 = q(3);
ph2 = q(4);

p1 = seg_p(th1,ph1,ds_fix);
p2 = seg_p(th2,ph2,ds_fix);

R1 = Rz(ph1)*Ry(th1)*Rz(-ph1);

tip = p1 + R1*p2;

end


%% ========================================================================
%% FK: EXT
%% ========================================================================
function tip = tip_twoSeg_from_q_ext(q)

th1 = q(1);
ph1 = q(2);
ds1 = q(3);

th2 = q(4);
ph2 = q(5);
ds2 = q(6);

p1 = seg_p(th1,ph1,ds1);
p2 = seg_p(th2,ph2,ds2);

R1 = Rz(ph1)*Ry(th1)*Rz(-ph1);

tip = p1 + R1*p2;

end


%% ========================================================================
%% Single segment position and derivatives
%% ========================================================================
function p = seg_p(th,ph,ds)

a = 1-cos(th);
b = sin(th);

f = ds/max(th,1e-12);

p = f * [ ...
    a*cos(ph);
    a*sin(ph);
    b];

end


function dp = seg_dp_dds(th,ph,ds) %#ok<INUSD>

a = 1-cos(th);
b = sin(th);

dp = ...
    (1/max(th,1e-12)) * [ ...
        a*cos(ph);
        a*sin(ph);
        b];

end


function dp = seg_dp_dph(th,ph,ds)

a = 1-cos(th);

f = ds/max(th,1e-12);

dp = f * [ ...
    -a*sin(ph);
     a*cos(ph);
     0];

end


function dp = seg_dp_dth(th,ph,ds)

a  = 1-cos(th);
b  = sin(th);
ct = cos(th);

f = ds/max(th,1e-12);

g = b  - a/max(th,1e-12);
h = ct - b/max(th,1e-12);

dp = f * [ ...
    g*cos(ph);
    g*sin(ph);
    h];

end


%% ========================================================================
%% Rotations
%% ========================================================================
function R = Rz(ph)

c = cos(ph);
s = sin(ph);

R = [ ...
     c -s 0;
     s  c 0;
     0  0 1];

end


function R = Ry(th)

c = cos(th);
s = sin(th);

R = [ ...
     c 0  s;
     0 1  0;
    -s 0  c];

end


function dR = dRz_dph(ph)

c = cos(ph);
s = sin(ph);

dR = [ ...
    -s -c 0;
     c -s 0;
     0  0 0];

end


function dR = dRzminus_dph(ph)

c = cos(ph);
s = sin(ph);

dR = [ ...
    -s  c 0;
    -c -s 0;
     0  0 0];

end


function dR = dRy_dth(th)

c = cos(th);
s = sin(th);

dR = [ ...
    -s 0  c;
     0 0  0;
    -c 0 -s];

end


%% ========================================================================
%% q -> rod lengths
%% ========================================================================
function L = L_from_theta_phi_ds_twoSeg( ...
    th1,ph1,ds1, ...
    th2,ph2,ds2)

D = 11;

alpha = [ ...
    0;
    2*pi/3;
    4*pi/3];

L1 = ds1 + D*th1*cos(ph1-alpha);
L2 = ds2 + D*th2*cos(ph2-alpha);

L1 = max(L1,1e-6);
L2 = max(L2,1e-6);

L = [L1; L2];

end


%% ========================================================================
%% Random uniform helper
%% ========================================================================
function x = randu(rngv)

x = rngv(1) + ...
    (rngv(2)-rngv(1))*rand;

end


%% ========================================================================
%% Median without toolbox dependency
%% ========================================================================
function m = median_local(x)

x = x(isfinite(x));
x = sort(x(:));

n = numel(x);

if n == 0
    m = NaN;
elseif mod(n,2) == 1
    m = x((n+1)/2);
else
    m = 0.5*(x(n/2)+x(n/2+1));
end

end


%% ========================================================================
%% Percentile without Statistics Toolbox dependency
%% Linear interpolation between sorted samples
%% ========================================================================
function y = percentile_local(x,p)

x = x(isfinite(x));
x = sort(x(:));

n = numel(x);

if n == 0
    y = NaN;
    return;
end

if n == 1
    y = x(1);
    return;
end

p = min(max(p,0),100);

idx = 1 + (n-1)*(p/100);

ilo = floor(idx);
ihi = ceil(idx);

if ilo == ihi
    y = x(ilo);
else
    w = idx-ilo;
    y = (1-w)*x(ilo) + w*x(ihi);
end

end
