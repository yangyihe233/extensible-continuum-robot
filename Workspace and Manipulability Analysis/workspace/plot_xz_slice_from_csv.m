function plot_xz_slice_from_csv(csvFile)

    if nargin < 1
        csvFile = 'pointcloud_xz_slice_points_45-150.csv';
        % csvFile = 'pointcloud_xz_slice_points_GR.csv';
    end

    T = readtable(csvFile);          % 期望列名：x,y,z,p
    x = T.x;
    z = T.z;

    % 颜色值：优先用 CSV 里的 p；没有的话就自己算
    if ismember('p', T.Properties.VariableNames)
        p = T.p;
    else
        y = T.y;
        p = sqrt(x.^2 + y.^2 + z.^2);
    end

    % 与原代码一致的坐标范围
    AX.xlim = [-250 250];
    AX.zlim = [0 300];

    % 同一套 colormap
    cmap256 = build_palette_cmap256();

    fig = figure(101); clf(fig);
    set(fig, 'Color','w', 'Renderer','painters');

    ax = axes('Parent', fig);
    hold(ax,'on'); box(ax,'on'); grid(ax,'on');
    axis(ax,'equal');

    % scatter(ax, x, z, 40, p, 'filled');   % x vs z（与原 (B) 一致）
    [~, A_mm2] = fillboundary(ax, x, z, 0.85, 0.08);
    fprintf('Boundary area: %.3f mm^2 (%.3f cm^2)\n', A_mm2, A_mm2/100);

    xlim(ax, AX.xlim);
    ylim(ax, AX.zlim);

    colormap(ax, cmap256);
    clim(ax, [min(p), max(p)]);
    colorbar(ax);

    xlabel(ax,'x [mm]');
    ylabel(ax,'z [mm]');
    title(ax, sprintf('xz-slice points from CSV (%s)', csvFile));

end

%% ===== helper: same colormap as your main code =====
function cmap256 = build_palette_cmap256()
    c_top2bot = [246 153 141;
                 107 165 189;
                 222 238 237;
                 254 236 231;
                 255 227 191] / 255;
    c_low2high = flipud(c_top2bot);
    cmap256 = interp1(linspace(0,1,5), c_low2high, linspace(0,1,256), 'linear');
end

function [k, A_mm2] = fillboundary(ax, x, z, shrink, faceAlpha)

    if nargin < 4 || isempty(shrink),    shrink = 0.85; end
    if nargin < 5 || isempty(faceAlpha), faceAlpha = 0.08; end

    k  = boundary(x, z, shrink);
    xb = x(k); 
    zb = z(k);
    
    % 平滑：输出一条更光滑的闭合边界（xs,zs）
    [xs, zs] = smoothClosedBoundary(xb, zb, 600, 25);  % 600个点，平滑窗口25（可调）
    
    fill(ax, xs, zs, 'k', 'FaceAlpha', 0.08, 'EdgeColor', 'none');
    plot(ax, xs, zs, 'k-', 'LineWidth', 2);
    
    A_mm2 = polyarea(xs, zs);  % 用平滑边界算面积
    fprintf('Smoothed boundary area: %.3f mm^2 (%.3f cm^2)\n', A_mm2, A_mm2/100);
end

function [xs, zs] = smoothClosedBoundary(xb, zb, nPts, win)
% 将 boundary 得到的闭合折线边界平滑化
% xb, zb : boundary 多边形点（通常已闭合或接近闭合）
% nPts   : 重新采样后的点数（越大越圆滑但更重）
% win    : 平滑窗口（越大越平滑，但可能"缩边/变形"更明显）

    if nargin < 3 || isempty(nPts), nPts = 600; end
    if nargin < 4 || isempty(win),  win  = 25;  end

    xb = xb(:); zb = zb(:);

    % 1) 确保闭合：首尾点相同
    if xb(1) ~= xb(end) || zb(1) ~= zb(end)
        xb(end+1) = xb(1);
        zb(end+1) = zb(1);
    end

    % 2) 按弧长参数化
    ds = hypot(diff(xb), diff(zb));
    s  = [0; cumsum(ds)];
    L  = s(end);

    % 3) 弧长均匀重采样（让点均匀分布，减少局部锯齿）
    t  = linspace(0, L, nPts);
    xi = interp1(s, xb, t, 'pchip');
    zi = interp1(s, zb, t, 'pchip');

    % 4) "环形/闭合"平滑：两端 wrap，避免端点变形
    win = max(3, min(win, floor(nPts/3))); % 防止窗口太大
    pad = win;  % pad 长度
    xi_pad = [xi(end-pad+1:end), xi, xi(1:pad)];
    zi_pad = [zi(end-pad+1:end), zi, zi(1:pad)];

    xi_s = smoothdata(xi_pad, 'movmean', win);
    zi_s = smoothdata(zi_pad, 'movmean', win);

    xs = xi_s(pad+1:pad+nPts);
    zs = zi_s(pad+1:pad+nPts);

    % 5) 再闭合一次
    xs(end+1) = xs(1);
    zs(end+1) = zs(1);
end