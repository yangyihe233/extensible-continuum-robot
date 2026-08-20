function main_pointcloud_drawfwk()
% 轻量版 3D 点云导出：
% - 3D 点用 '.'（不 filled、不透明度）
% - 去掉 surf 半透明平面（改成 y=0 的"边框/网格线"参考）
% - 关掉光照（避免导出复杂化）
% - 3D 建议导出 PDF（混合矢量更稳更小）；如需 EPS 也提供

    rng(1);

    %% ===================== 参数区 =====================
    num_samples = 60000;

    % 前 n_ext 个强制伸长（例：EXT点）
    n_ext = 1000;

    % xz 截面：y = y0 的薄层
    y0   = 0;    % mm
    epsY = 5;    % mm

    % 坐标轴范围（你要求）
    AX.xlim = [-250 250];
    AX.ylim = [-250 250];
    AX.zlim = [0 300];

    % drawfwk 需要的颜色（不重要，只是占位）
    traj_color = [0 0 1];

    % 点的显示大小（越小越轻量）
    dotSize_all = 150;   % 全量点
    dotSize_xz  = 150;   % 截面高亮点

    %% ===================== 采样（随机） =====================
    L1_vals = randi([45, 150], 1, num_samples);
    L2_vals = randi([45, 150], 1, num_samples);
    L1_vals(1:n_ext) = 150;
    L2_vals(1:n_ext) = 150;
    % 
    % L1_vals = 150;
    % L2_vals = 150;

    theta1_vals = deg2rad(randi([1, 90],  1, num_samples));
    theta2_vals = deg2rad(randi([1, 180], 1, num_samples));
    % phi_1_vals  = deg2rad(randi([0, 360], 1, num_samples));
    % phi_2_vals  = deg2rad(randi([0, 360], 1, num_samples));
    phi_choices = deg2rad([0, 180]);
    phi_1_vals = phi_choices(randi(2, 1, num_samples));
    phi_2_vals = phi_choices(randi(2, 1, num_samples));

    %% ===================== 计算 tip 点云 =====================
    tips = nan(3, num_samples);

    % 隐藏图：避免 drawfwk 绘制曲线导致卡顿
    figTmp = figure('Visible','off', 'Color','w');
    axTmp  = axes('Parent', figTmp);
    hold(axTmp,'on');

    for i = 1:num_samples
        cla(axTmp);
        axes(axTmp); %#ok<LAXES>

        % ✅ L1/L2 传标量（非常关键）
        % [tip, ~] = drawfwk(L1_vals(i), L2_vals(i), ...
        %                    theta1_vals(i), theta2_vals(i), ...
        %                    phi_1_vals(i),  phi_2_vals(i), traj_color);
        % tips(:, i) = tip(:);

            [tip, ~] = drawfwk(L1_vals(i), L2_vals(i), ...
                           theta1_vals(i), theta2_vals(i), ...
                           phi_1_vals(i),  phi_2_vals(i), traj_color);
        tips(:, i) = tip(:);

    end
    close(figTmp);

    % 清理无效点
    good = all(isfinite(tips), 1);
    tips = tips(:, good);

    % 颜色值：p = ||tip||
    p_values = sqrt(sum(tips.^2, 1));
    clim_all = [min(p_values), max(p_values)];

    %% ===================== 截面点 =====================
    mask_xz = abs(tips(2,:) - y0) <= epsY;
    tips_xz = tips(:, mask_xz);
    p_xz    = p_values(mask_xz);

    fprintf('xz-slice points = %d / %d (epsY=%g mm)\n', nnz(mask_xz), size(tips,2), epsY);
    writetable(array2table([tips_xz.' p_xz(:)], 'VariableNames', {'x','y','z','p'}), 'pointcloud_xz_slice_points_45-150.csv');

    %% ===================== colormap（平滑渐变，按你给的5色） =====================
    cmap256 = build_palette_cmap256();

    % %% ==========================================================
    % % (A) 3D 可视化：轻量点云 + y=0 参考框/网格线 + 高亮截面点
    % % ==========================================================
    % fig3d = figure(20); clf(fig3d);
    % set(fig3d, 'Color','w', 'Renderer','opengl');   % 屏幕显示用 opengl
    % 
    % ax3 = axes('Parent', fig3d);
    % hold(ax3,'on'); box(ax3,'on');
    % axis(ax3,'equal');
    % 
    % % 固定坐标范围
    % xlim(ax3, AX.xlim);
    % ylim(ax3, AX.ylim);
    % zlim(ax3, AX.zlim);
    % 
    % % ---- y=0 平面替代：画一个"边框矩形" + 少量网格线（非常轻量）----
    % x1=AX.xlim(1); x2=AX.xlim(2);
    % z1=AX.zlim(1); z2=AX.zlim(2);
    % 
    % % 边框
    % plot3(ax3, [x1 x2 x2 x1 x1], y0*[1 1 1 1 1], [z1 z1 z2 z2 z1], ...
    %     'Color',[0.85 0.85 0.85], 'LineWidth', 1);
    % 
    % % 少量网格线（可注释掉进一步变轻）
    % nGrid = 1;  % 网格线数量（越小越轻）
    % xs = linspace(x1, x2, nGrid);
    % zs = linspace(z1, z2, nGrid);
    % for k = 1:nGrid
    %     plot3(ax3, [xs(k) xs(k)], [y0 y0], [z1 z2], 'Color',[0.92 0.92 0.92], 'LineWidth', 0.5);
    %     plot3(ax3, [x1 x2], [y0 y0], [zs(k) zs(k)], 'Color',[0.92 0.92 0.92], 'LineWidth', 0.5);
    % end
    % 
    % % ---- 全量点云：用 '.'（不 filled、不透明度）----
    % scatter3(ax3, tips(1,:), tips(2,:), tips(3,:), ...
    %     dotSize_all, p_values, '.', ...
    %     'MarkerEdgeAlpha', 1);
    % 
    % % ---- 高亮截面点：也用 '.' ----
    % scatter3(ax3, tips_xz(1,:), tips_xz(2,:), tips_xz(3,:), ...
    %     dotSize_xz, 'k', '.', 'MarkerEdgeAlpha', 1);
    % 
    % % colormap + colorbar
    % colormap(ax3, cmap256);
    % clim(ax3, clim_all);
    % colorbar(ax3);
    % 
    % xlabel(ax3,'x [mm]'); ylabel(ax3,'y [mm]'); zlabel(ax3,'z [mm]');
    % title(ax3, sprintf('Light 3D tip pointcloud (dot) + y=0 frame (|y|<=%g mm highlighted)', epsY));
    % 
    % view(ax3, [-148 37]);
    % camproj(ax3, 'perspective');   % 保持透视效果
    % 
    % % 关掉光照（避免导出复杂化/变大）
    % delete(findobj(ax3,'Type','light'));
    % lighting(ax3,'none');
    % 
    % % ---- 3D 导出：优先 PDF（更小更稳）；EPS 也可试 ----
    % exportgraphics(fig3d, 'pointcloud_3D_light.pdf', ...
    %     'ContentType','vector', ...
    %     'Resolution', 300);
    % 
    % % 如果你一定要 EPS（可能仍会比 PDF 大一些，但已明显轻量）
    % exportgraphics(fig3d, 'pointcloud_3D_light.eps', ...
    %     'ContentType','vector');

    %% ==========================================================
    % (B) 2D xz 截面图（矢量 eps/pdf）—— 保持不变
    % ==========================================================
    fig2 = figure(10); clf(fig2);
    set(fig2, 'Color','w', 'Renderer','painters');

    ax2 = axes('Parent', fig2);
    hold(ax2,'on'); box(ax2,'on');
    axis(ax2,'equal');

    scatter(ax2, tips_xz(1,:), tips_xz(3,:), 40, p_xz, 'filled');  % x vs z

    xlim(ax2, AX.xlim);
    ylim(ax2, AX.zlim);

    colormap(ax2, cmap256);
    clim(ax2, clim_all);
    colorbar(ax2);

    xlabel(ax2,'x [mm]'); ylabel(ax2,'z [mm]');
    title(ax2, sprintf('xz-slice at y=0 (|y|<=%g mm)', epsY));

    % exportgraphics(fig2, 'pointcloud_xz_slice.eps', 'ContentType','vector');
    % exportgraphics(fig2, 'pointcloud_xz_slice.pdf', 'ContentType','vector');

end

%% ===================== helper: build smooth colormap (256) =====================
function cmap256 = build_palette_cmap256()
% 你给的5色：上 -> 下
    c_top2bot = [246 153 141;
                 107 165 189;
                 222 238 237;
                 254 236 231;
                 255 227 191] / 255;

% MATLAB colormap: 低->高，所以 flipud 才能让 "高值=顶部颜色"
    c_low2high = flipud(c_top2bot);

% 插值到 256 阶（平滑）
    cmap256 = interp1(linspace(0,1,5), c_low2high, linspace(0,1,256), 'linear');
end