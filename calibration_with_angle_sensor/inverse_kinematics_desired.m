function [q1, q2, q3] = inverse_kinematics_desired(z, theta_x, theta_y, R, r, L)
    % 计算旋转矩阵
    % theta_z=-asin(sin(theta_x)*sin(theta_y)/(1+cos(theta_x)*cos(theta_y)));
    theta_z=-asin(sin(theta_x)*sin(theta_y)/(1+cos(theta_x)*cos(theta_y)));%y轴指向定平台坐标系
    Rx = [1 0 0; 0 cos(theta_x) -sin(theta_x); 0 sin(theta_x) cos(theta_x)];
    Ry = [cos(theta_y) 0 sin(theta_y); 0 1 0; -sin(theta_y) 0 cos(theta_y)];
    Rz = [cos(theta_z) -sin(theta_z) 0; sin(theta_z) cos(theta_z) 0; 0 0 1];
    x=-r*cos(theta_y)*sin(theta_z);%y轴指向定平台坐标系
    y=0.5*r*(cos(theta_y)*cos(theta_z)+sin(theta_x)*sin(theta_y)*sin(theta_z)-cos(theta_x)*cos(theta_z));%y轴指向定平台坐标系
    R_total = Rx * Ry * Rz;
    R_total*[0,0,0.05]'+[x,y,z]'
    angles = [pi/6, pi/6+2*pi/3, pi/6+4*pi/3];
    a = zeros(3,3);
    b = zeros(3,3);
    for i = 1:3
        b(:,i) = [R*cos(angles(i)); R*sin(angles(i)); 0]; % 静平台铰点局部坐标
        a(:,i) = [r*cos(angles(i)); r*sin(angles(i)); 0]; % 动平台铰点局部坐标
    end
    
    % 计算全局坐标
    B = zeros(3,3);
    for i = 1:3
        B(:,i) = -b(:,i) + R_total * a(:,i) + [x; y; z];
    end
    
    % 计算移动副位移
    q = zeros(1,3);
    for i = 1:3
        e3=[0;0;1];
        q(i) =B(:,i)'*e3+sqrt((B(:,i)'*e3)^2+L^2-B(:,i)'*B(:,i)) ;
    end
    q1 = q(1); q2 = q(2); q3 = q(3);
    
    % 验证约束
    for i = 1:3
        Ai = q(i)*[0 0 1]';
        error = norm(B(:,i) - Ai) - L;
        if abs(error) > 1e-6
            warning('支链%d约束误差: %.6f', i, error);
        end
    end
end
