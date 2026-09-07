csvFile = 'trajectory_arc_wenhao1.csv'; axRange = 150;
[q, L_hist] = followtrajectory_threeStage_new(csvFile, axRange); %_threeStage_new   _Twostage

%% 传输数据
[p1_abs, p2_abs, p3_abs, p4_abs, p5_abs, p6_abs] = generate_servo_motor_angles(q);
num_frames = length(p1_abs);

v_joint = 1500;  % 6维关节空间速度

for i = 1:num_frames-1
    cur = [p1_abs(i);   p2_abs(i);   p3_abs(i); ...
           p4_abs(i);   p5_abs(i);   p6_abs(i)];
    nxt = [p1_abs(i+1); p2_abs(i+1); p3_abs(i+1); ...
           p4_abs(i+1); p5_abs(i+1); p6_abs(i+1)];

    delta = nxt - cur;
    dist  = norm(delta);

    send_serial_data(p1_abs(i+1), p2_abs(i+1), p3_abs(i+1), ...
                     p4_abs(i+1), p5_abs(i+1), p6_abs(i+1));

    if dist > 0
        dt_i = dist / v_joint;
        pause(dt_i);
    else
        pause(0.001);
    end
    % pause(1);
end

close_robot_serial();