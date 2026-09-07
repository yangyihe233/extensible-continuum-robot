function solve_ext_25points_to_csv()
clc; close all;
rng(1);   % reproducible random search

%% ===================== USER SETTINGS =====================
x = 80;
y = 20;
z_list = linspace(140, 260, 25).';   % 25 points: 140,145,...,260

% Same EXT bounds as the original code
theta1_deg_rng = [1, 90];
theta2_deg_rng = [1, 180];
phi_rng        = [-pi, pi];
ds_rng         = [45, 150];

% Random IK samples per target point
% Increase this if you want lower IK error, at the cost of runtime.
N_IK_ext = 150000;

outCsv = 'ext_25point_segment_lengths.csv';

%% ===================== PREALLOCATE =====================
n = numel(z_list);

q_all   = nan(n,6);   % [theta1 phi1 ds1 theta2 phi2 ds2]
L_all   = nan(n,6);   % [L1 L2 L3 L4 L5 L6]
tip_all = nan(n,3);
err_all = nan(n,1);

%% ===================== SOLVE 25 EXT IK POINTS =====================
for i = 1:n
    pTarget = [x; y; z_list(i)];

    ext = ik_random_ext( ...
        pTarget, N_IK_ext, ...
        theta1_deg_rng, theta2_deg_rng, phi_rng, ds_rng);

    q_all(i,:)   = ext.q(:).';
    L_all(i,:)   = ext.L(:).';
    tip_all(i,:) = ext.tip(:).';
    err_all(i)   = norm(ext.tip - pTarget);

    fprintf(['Point %2d/%2d | target=[%.1f %.1f %.1f] | ' ...
             'ds1=%.3f mm ds2=%.3f mm | err=%.3f mm\n'], ...
        i, n, x, y, z_list(i), ext.q(3), ext.q(6), err_all(i));
end

%% ===================== EXPORT CSV =====================
T = table( ...
    (1:n).', ...
    repmat(x,n,1), repmat(y,n,1), z_list, ...
    rad2deg(q_all(:,1)), rad2deg(q_all(:,2)), q_all(:,3), ...
    rad2deg(q_all(:,4)), rad2deg(q_all(:,5)), q_all(:,6), ...
    L_all(:,1), L_all(:,2), L_all(:,3), ...
    L_all(:,4), L_all(:,5), L_all(:,6), ...
    tip_all(:,1), tip_all(:,2), tip_all(:,3), ...
    err_all, ...
    'VariableNames', { ...
        'point_id', ...
        'target_x_mm','target_y_mm','target_z_mm', ...
        'theta1_deg','phi1_deg','ds1_mm', ...
        'theta2_deg','phi2_deg','ds2_mm', ...
        'L1_mm','L2_mm','L3_mm','L4_mm','L5_mm','L6_mm', ...
        'ik_x_mm','ik_y_mm','ik_z_mm','ik_error_mm'} );

writetable(T, outCsv);

fprintf('\nSaved: %s\n', outCsv);
fprintf('Max IK error  = %.4f mm\n', max(err_all));
fprintf('Mean IK error = %.4f mm\n', mean(err_all));

end

%% ========================================================================
%% EXT IK: random search
%% q = [theta1; phi1; ds1; theta2; phi2; ds2]
%% ========================================================================
function out = ik_random_ext(pTarget, N, th1rng_deg, th2rng_deg, phirng, ds_rng)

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

    q   = [th1; ph1; ds1; th2; ph2; ds2];
    tip = tip_twoSeg_from_q_ext(q);

    err = norm(tip - pTarget);

    if err < bestErr
        bestErr = err;
        out.q   = q;
        out.tip = tip;
        out.L   = L_from_theta_phi_ds_twoSeg( ...
            th1, ph1, ds1, th2, ph2, ds2);
    end
end

end

function x = randu(rngv)
x = rngv(1) + (rngv(2)-rngv(1))*rand;
end

%% ========================================================================
%% EXT forward kinematics
%% ========================================================================
function tip = tip_twoSeg_from_q_ext(q)
th1 = q(1); ph1 = q(2); ds1 = q(3);
th2 = q(4); ph2 = q(5); ds2 = q(6);

p1 = seg_p(th1, ph1, ds1);
p2 = seg_p(th2, ph2, ds2);
R1 = Rz(ph1) * Ry(th1) * Rz(-ph1);

tip = p1 + R1*p2;
end

function p = seg_p(th, ph, ds)
a = 1 - cos(th);
b = sin(th);
f = ds / max(th,1e-12);
p = f * [a*cos(ph); a*sin(ph); b];
end

function R = Rz(ph)
c = cos(ph); s = sin(ph);
R = [c -s 0; s c 0; 0 0 1];
end

function R = Ry(th)
c = cos(th); s = sin(th);
R = [c 0 s; 0 1 0; -s 0 c];
end

%% ========================================================================
%% Convert [theta, phi, ds] for two segments -> 6 rod lengths
%% ========================================================================
function L = L_from_theta_phi_ds_twoSeg(th1,ph1,ds1, th2,ph2,ds2)
D = 11;
alpha = [0; 2*pi/3; 4*pi/3];

Lseg1 = ds1 + D*th1*cos(ph1 - alpha);
Lseg2 = ds2 + D*th2*cos(ph2 - alpha);

Lseg1 = max(Lseg1, 1e-6);
Lseg2 = max(Lseg2, 1e-6);

L = [Lseg1; Lseg2];
end
