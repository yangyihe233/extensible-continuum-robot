function main_pointcloud_drawfwk1()
% FINAL:
% 1) workspace_base.pdf   : vector (axes+labels+colorbar + y=0 rectangle frame)
% 2) workspace_points.png : TRUE transparent PNG (points only, correct alpha, no color tint)
% 3) workspace_preview.png: optional preview

    rng(1);

    %% ===================== SETTINGS =====================
    num_samples = 1000;
    n_ext       = 500;

    y0   = 0;       % mm
    epsY = 5;       % mm

    AX.xlim = [-250 250];
    AX.ylim = [-250 250];
    AX.zlim = [0 300];

    viewAZ = -45;
    viewEL = 25;

    ptSizeAll = 16;
    ptSizeSel = 26;

    figPos = [100 100 980 720];
    resPNG = 1200;

    %% ===================== RANDOM SAMPLES =====================
    L1_vals = randi([45, 150], 1, num_samples);
    L2_vals = randi([45, 150], 1, num_samples);
    L1_vals(1:n_ext) = 150;
    L2_vals(1:n_ext) = 150;

    theta1_vals = deg2rad(randi([1, 90],  1, num_samples));
    theta2_vals = deg2rad(randi([1, 180], 1, num_samples));
    phi_1_vals  = deg2rad(randi([0, 360], 1, num_samples));
    phi_2_vals  = deg2rad(randi([0, 360], 1, num_samples));

    %% ===================== COMPUTE TIPS =====================
    tips = nan(3, num_samples);

    figTmp = figure('Visible','off', 'Color','w');
    axTmp  = axes('Parent', figTmp); hold(axTmp,'on');
    traj_color = [0 0 1];

    for i = 1:num_samples
        cla(axTmp); axes(axTmp); %#ok<LAXES>
        [tip, ~] = drawfwk(L1_vals(i), L2_vals(i), ...
                           theta1_vals(i), theta2_vals(i), ...
                           phi_1_vals(i),  phi_2_vals(i), traj_color);
        tips(:, i) = tip(:);
    end
    close(figTmp);

    good = all(isfinite(tips), 1);
    tips = tips(:, good);

    p_values = sqrt(sum(tips.^2, 1));
    clim_all = [min(p_values), max(p_values)];

    mask_xz = abs(tips(2,:) - y0) <= epsY;
    tips_xz = tips(:, mask_xz);
    fprintf('xz-slice points = %d / %d (epsY=%g mm)\n', nnz(mask_xz), size(tips,2), epsY);

    cmap256 = build_palette_cmap256();

    %% ==========================================================
    % (1) VECTOR BASE: axes + labels + title + colorbar + rectangle frame
    % ==========================================================
    figBase = figure('Color','none', 'Renderer','painters', 'Position', figPos);
    axB = axes('Parent', figBase); hold(axB,'on'); box(axB,'on'); 

    axis(axB,'equal');
    xlim(axB, AX.xlim); ylim(axB, AX.ylim); zlim(axB, AX.zlim);
    view(axB, [viewAZ viewEL]);
    camproj(axB,'perspective');

    colormap(axB, cmap256);
    clim(axB, clim_all);

    xlabel(axB,'x [mm]'); ylabel(axB,'y [mm]'); zlabel(axB,'z [mm]');
    title(axB, sprintf('3D tip pointcloud + y=0 frame (highlight |y|<=%g mm)', epsY));
    colorbar(axB);

    % --- y=0 rectangle frame (vector) ---
    x1 = AX.xlim(1); x2 = AX.xlim(2);
    z1 = AX.zlim(1); z2 = AX.zlim(2);
    xr = [x1 x2 x2 x1 x1];
    yr = y0 * ones(size(xr));
    zr = [z1 z1 z2 z2 z1];
    plot3(axB, xr, yr, zr, '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 1.2);

    axB.Layer = 'top';
    axPos = axB.Position;

    set(figBase,'InvertHardcopy','off');
    exportgraphics(figBase, 'workspace_base.pdf', ...
        'ContentType','vector', 'BackgroundColor','none');

    %% ==========================================================
    % (2) OVERLAY PNG: points only (true alpha, no tint)
    % ==========================================================
    figPts = figure('Color','none', 'Renderer','opengl', 'Position', figPos);
    axP = axes('Parent', figPts); hold(axP,'on');

    axP.Position = axPos;

    axis(axP,'equal');
    xlim(axP, AX.xlim); ylim(axP, AX.ylim); zlim(axP, AX.zlim);
    view(axP, [viewAZ viewEL]);
    camproj(axP,'perspective');

    colormap(axP, cmap256);
    clim(axP, clim_all);

    % hide axes for overlay
    axP.Visible = 'off';
    axP.Color   = 'none';
    axP.Clipping = 'on';
    axP.SortMethod = 'depth';

    % points (keep alpha here; we will compute TRUE alpha via 2-bg matting)
    scatter3(axP, tips(1,:), tips(2,:), tips(3,:), ...
        ptSizeAll, p_values, 'filled', ...
        'MarkerFaceAlpha', 0.85, 'MarkerEdgeAlpha', 0);

    % highlight slice points
    scatter3(axP, tips_xz(1,:), tips_xz(2,:), tips_xz(3,:), ...
        ptSizeSel, 'k', 'filled', 'MarkerFaceAlpha', 0.95);

    % Export TRUE-alpha PNG (no magenta/white halo, no color tint)
    % export_png_truealpha_matting(figPts, 'workspace_points.png', resPNG);

    %% ==========================================================
    % (3) OPTIONAL PREVIEW
    % ==========================================================
    figPrev = figure('Color','w', 'Renderer','opengl', 'Position', figPos);
    axV = axes('Parent', figPrev); hold(axV,'on'); box(axV,'on'); 

    axis(axV,'equal');
    xlim(axV, AX.xlim); ylim(axV, AX.ylim); zlim(axV, AX.zlim);
    view(axV, [viewAZ viewEL]); camproj(axV,'perspective');
    colormap(axV, cmap256); clim(axV, clim_all);

    xlabel(axV,'x [mm]'); ylabel(axV,'y [mm]'); zlabel(axV,'z [mm]');
    title(axV, sprintf('Preview (raster): base + points (|y|<=%g mm)', epsY));
    colorbar(axV);

    % frame
    plot3(axV, xr, yr, zr, '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 1.2);
    % points
    scatter3(axV, tips(1,:), tips(2,:), tips(3,:), ptSizeAll, p_values, 'filled', ...
        'MarkerFaceAlpha', 0.85, 'MarkerEdgeAlpha', 0);
    scatter3(axV, tips_xz(1,:), tips_xz(2,:), tips_xz(3,:), ptSizeSel, 'k', 'filled', ...
        'MarkerFaceAlpha', 0.95);

    % exportgraphics(figPrev, 'workspace_preview.png', 'Resolution', 300);
    % 
    % disp('Done: workspace_base.pdf (vector) + workspace_points.png (true alpha) + workspace_preview.png');
end

%% ===================== colormap helper =====================
function cmap256 = build_palette_cmap256()
    c_top2bot = [246 153 141;
                 107 165 189;
                 222 238 237;
                 254 236 231;
                 255 227 191] / 255;
    c_low2high = flipud(c_top2bot);
    cmap256 = interp1(linspace(0,1,5), c_low2high, linspace(0,1,256), 'linear');
end

%% ===================== TRUE alpha PNG via 2-background matting =====================
function export_png_truealpha_matting(h, outPng, res)
% Export same scene twice on BLACK and WHITE backgrounds, then solve for alpha+foreground.
% This avoids any color tint from chroma-key when you have semi-transparent points.

    if nargin < 3, res = 1200; end

    tmpB = [tempname '_black.png'];
    tmpW = [tempname '_white.png'];

    set(h,'InvertHardcopy','off');

    % export with black background
    exportgraphics(h, tmpB, 'BackgroundColor', [0 0 0], 'Resolution', res);
    % export with white background
    exportgraphics(h, tmpW, 'BackgroundColor', [1 1 1], 'Resolution', res);

    Ib = im2double(imread(tmpB)); % HxWx3
    Iw = im2double(imread(tmpW)); % HxWx3

    % With B_black=0, B_white=1:
    % Cb = a*F + (1-a)*0  = a*F
    % Cw = a*F + (1-a)*1  = a*F + 1 - a
    % => a = 1 + (Cb - Cw)
    a = 1 + mean(Ib - Iw, 3);
    a = min(max(a, 0), 1);

    % recover foreground color F = Cb / a   (where a>0)
    epsv = 1e-6;
    denom = max(a, epsv);
    F = Ib ./ denom;

    F = min(max(F, 0), 1);

    A8 = uint8(round(255 * a));
    I8 = uint8(round(255 * F));

    imwrite(I8, outPng, 'Alpha', A8);

    delete(tmpB);
    delete(tmpW);
end