function [p1_abs, p2_abs, p3_abs, p4_abs, p5_abs, p6_abs] = generate_servo_motor_angles(q)

    p1_abs = -round(1.0*q(1,:)/12*3200);
    p2_abs = -round(1.0*q(2,:)/12*3200);
    p3_abs = -round(1.0*q(3,:)/12*3200);
    p4_abs = -round(1.0*q(4,:)/12*3200);
    p5_abs = -round(1.0*q(5,:)/12*3200);
    p6_abs = -round(1.0*q(6,:)/12*3200);
end
