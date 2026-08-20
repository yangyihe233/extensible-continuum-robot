function [tip, sim_angle] = drawfwk(L1, L2, theta1, theta2, phi_1, phi_2, color)
    % 颜色参数
    if nargin < 2
        traj_color = rand(1,3); % 如果未指定颜色，随机生成
    end

    k = 10;
    p_00 = zeros(1,3);
    R_00 = eye(3);
    ax = 640;

    R_0b = cell(1,50);
    R_01 = cell(1,50);
    R_12 = cell(1,50);
    R_02 = cell(1,50);
    p_02 = zeros(3,1);

    % 计算弯曲角
    k_1 = theta1 / L1;
    k_2 = theta2 / L2;

    % 将 theta 分成 50 个点
    theta_1 = real(linspace(0, theta1, 50));
    theta_2 = real(linspace(0, theta2, 50));

    % 计算段 1 位置
    x_01 = (1/k_1) * (1-cos(theta_1)) * cos(phi_1);
    y_01 = (1/k_1) * (1-cos(theta_1)) * sin(phi_1);
    z_01 = (1/k_1) * sin(theta_1);
    p_01 = [x_01; y_01; z_01];

    plot3(x_01, y_01, z_01, '-', 'LineWidth', 5, 'Color', color);
    hold on
    xlabel('x [mm]'); ylabel('y [mm]'); zlabel('z [mm]');

    % 计算旋转矩阵
    for i = 1:50
        % 确保所有角度都是实数
        phi_1_deg = real(rad2deg(phi_1));
        theta_1_deg = real(rad2deg(theta_1(i)));
        
        R_0b{i} = rotz(phi_1_deg-phi_1_deg);  % 应该是零矩阵
        R_01{i} = rotz(phi_1_deg)*roty(theta_1_deg)*rotz(-phi_1_deg);
    end

    % 计算段 2 位置
    x_12 = (1/k_2) * (1-cos(theta_2)) * cos(phi_2);
    y_12 = (1/k_2) * (1-cos(theta_2)) * sin(phi_2);
    z_12 = (1/k_2) * sin(theta_2);
    p_12 = [x_12; y_12; z_12];

    for i = 1:50
        % 确保所有角度都是实数
        phi_2_deg = real(rad2deg(phi_2));
        theta_2_deg = real(rad2deg(theta_2(i)));
        
        R_12{i} = rotz(phi_2_deg)*roty(theta_2_deg)*rotz(-phi_2_deg);
        R_02{i} = R_01{end}*R_12{i};
    end

    for i = 1:50
        p_02(:,i) = (p_01(:,end) + R_01{end}*p_12(:,i));
    end

    x_02 = p_02(1,:);
    y_02 = p_02(2,:);
    z_02 = p_02(3,:);

    % **用 `traj_color` 画末端轨迹**
    plot3(x_02, y_02, z_02, '-', 'LineWidth', 5, 'Color', color);

    % % **侧视图**
    % plot3(-ax*ones(1,length(x_02)), y_02, z_02, '-', 'LineWidth', 2, 'Color', [0.8 0.8 0.8]);
    % plot3(x_02, ax*ones(1,length(x_02)), z_02, '-', 'LineWidth', 2, 'Color', [0.8 0.8 0.8]);

    % **Tip 末端颜色**
    % plot3(x_02(end), y_02(end), z_02(end), 'o', 'MarkerSize', 8, 'MarkerFaceColor', traj_color, 'MarkerEdgeColor', 'k');

    % Base frame
    tri_x1_base = [p_00, p_00+k*R_00(1,1)];
    tri_y1_base = [p_00, p_00+k*R_00(2,1)];
    tri_z1_base = [p_00, p_00+k*R_00(3,1)];
    tri_x2_base = [p_00, p_00+k*R_00(1,2)];
    tri_y2_base = [p_00, p_00+k*R_00(2,2)];
    tri_z2_base = [p_00, p_00+k*R_00(3,2)];
    tri_x3_base = [p_00, p_00+k*R_00(1,3)];
    tri_y3_base = [p_00, p_00+k*R_00(2,3)];
    tri_z3_base = [p_00, p_00+k*R_00(3,3)];
    
    plot3(tri_x1_base,tri_y1_base,tri_z1_base,'r-','LineWidth',2);
    plot3(tri_x2_base,tri_y2_base,tri_z2_base,'g-','LineWidth',2);
    plot3(tri_x3_base,tri_y3_base,tri_z3_base,'b-','LineWidth',2);

    % Middle frame
    tri_x1_mid = [p_01(1,end), p_01(1,end)+k*R_01{end}(1,1)];
    tri_y1_mid = [p_01(2,end), p_01(2,end)+k*R_01{end}(2,1)];
    tri_z1_mid = [p_01(3,end), p_01(3,end)+k*R_01{end}(3,1)];
    tri_x2_mid = [p_01(1,end), p_01(1,end)+k*R_01{end}(1,2)];
    tri_y2_mid = [p_01(2,end), p_01(2,end)+k*R_01{end}(2,2)];
    tri_z2_mid = [p_01(3,end), p_01(3,end)+k*R_01{end}(3,2)];
    tri_x3_mid = [p_01(1,end), p_01(1,end)+k*R_01{end}(1,3)];
    tri_y3_mid = [p_01(2,end), p_01(2,end)+k*R_01{end}(2,3)];
    tri_z3_mid = [p_01(3,end), p_01(3,end)+k*R_01{end}(3,3)];

    plot3(tri_x1_mid,tri_y1_mid,tri_z1_mid,'r-','LineWidth',2);
    plot3(tri_x2_mid,tri_y2_mid,tri_z2_mid,'g-','LineWidth',2);
    plot3(tri_x3_mid,tri_y3_mid,tri_z3_mid,'b-','LineWidth',2);

    % Tip frame
    tri_x1_tip = [p_02(1,end), p_02(1,end)+k*R_02{end}(1,1)];
    tri_y1_tip = [p_02(2,end), p_02(2,end)+k*R_02{end}(2,1)];
    tri_z1_tip = [p_02(3,end), p_02(3,end)+k*R_02{end}(3,1)];
    tri_x2_tip = [p_02(1,end), p_02(1,end)+k*R_02{end}(1,2)];
    tri_y2_tip = [p_02(2,end), p_02(2,end)+k*R_02{end}(2,2)];
    tri_z2_tip = [p_02(3,end), p_02(3,end)+k*R_02{end}(3,2)];
    tri_x3_tip = [p_02(1,end), p_02(1,end)+k*R_02{end}(1,3)];
    tri_y3_tip = [p_02(2,end), p_02(2,end)+k*R_02{end}(2,3)];
    tri_z3_tip = [p_02(3,end), p_02(3,end)+k*R_02{end}(3,3)];

    plot3(tri_x1_tip,tri_y1_tip,tri_z1_tip,'r-','LineWidth',2);
    plot3(tri_x2_tip,tri_y2_tip,tri_z2_tip,'g-','LineWidth',2);
    plot3(tri_x3_tip,tri_y3_tip,tri_z3_tip,'b-','LineWidth',2);

    sim_angle = real(rotm2eul(R_02{end}));
    tip = p_02(:,end);

    % axis equal
    % box on
    % xlim([-ax ax]);
    % ylim([-ax ax]);
    % zlim([0 800]);
    % set(gca, 'zdir', 'reverse')
    % set(gca, 'ydir', 'reverse')
    % camproj('perspective')
    % view([153 33]);
    % drawnow;
    % set(gcf, 'color', 'w');
end
