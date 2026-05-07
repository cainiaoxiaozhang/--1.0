function [deta_p, ang_err, z_err] = inverse_kinematics_with_error( ...
    z, theta_x, theta_y, R, r, l, ...
    deta_q, deta_l, deta_a, deta_b, deta_theta_b, deta_theta_c)

    theta_z = -asin(sin(theta_x)*sin(theta_y)/(1+cos(theta_x)*cos(theta_y)));

    Rx = [1 0 0; 0 cos(theta_x) -sin(theta_x); 0 sin(theta_x) cos(theta_x)];
    Ry = [cos(theta_y) 0 sin(theta_y); 0 1 0; -sin(theta_y) 0 cos(theta_y)];
    Rz = [cos(theta_z) -sin(theta_z) 0; sin(theta_z) cos(theta_z) 0; 0 0 1];
    R_total = Rx * Ry * Rz;

    x = -r*cos(theta_y)*sin(theta_z);
    y = 0.5*r*(cos(theta_y)*cos(theta_z)+sin(theta_x)*sin(theta_y)*sin(theta_z)-cos(theta_x)*cos(theta_z));

    angles = [pi/6, pi/6+2*pi/3, pi/6+4*pi/3];
    a = zeros(3,3);
    b = zeros(3,3);
    for i = 1:3
        b(:,i) = [R*cos(angles(i)); R*sin(angles(i)); 0];
        a(:,i) = [r*cos(angles(i)); r*sin(angles(i)); 0];
    end

    B = zeros(3,3);
    for i = 1:3
        B(:,i) = -b(:,i) + R_total * a(:,i) + [x; y; z];
    end

    q = zeros(1,3);
    e3 = [0;0;1];
    for i = 1:3
        q(i) = B(:,i)'*e3 + sqrt((B(:,i)'*e3)^2 + l^2 - B(:,i)'*B(:,i));
    end

    initial_guess = [x, y, z, theta_x, theta_y, theta_z];
    [xx,yy,zz,txx,tyy,tzz] = forward_kinematics_with_err( ...
        q, R, r, l, initial_guess, ...
        deta_q, deta_l, deta_a, deta_b, deta_theta_b, deta_theta_c);

    deta_p = [xx;yy;zz;txx;tyy;tzz] - [x;y;z;theta_x;theta_y;theta_z];

    ang_err = [deta_p(4); deta_p(5)];
    z_err   = deta_p(3);
end


% 逆运动学方程组
function F = nonlinear_eqs(q_x, z,theta_x,theta_y, R, r, L,deta_q, deta_l, deta_a, deta_b, deta_theta_b, deta_theta_c)
    
    theta_z=q_x(6);
    Rx = [1 0 0; 0 cos(theta_x) -sin(theta_x); 0 sin(theta_x) cos(theta_x)];
    Ry = [cos(theta_y) 0 sin(theta_y); 0 1 0; -sin(theta_y) 0 cos(theta_y)];
    Rz = [cos(theta_z) -sin(theta_z) 0; sin(theta_z) cos(theta_z) 0; 0 0 1];
    R_total = Rx * Ry* Rz;
    x=q_x(4);%r*(cos(theta_z)*cos(theta_x)-cos(theta_z)*cos(theta_y)-sin(theta_x)*sin(theta_y)*sin(theta_z))/2;
    y=q_x(5);%r*(sin(theta_x)*sin(theta_y)*cos(theta_z)+cos(theta_x)*sin(theta_z));
    Rb1x = [1 0 0; 0 cos(deta_theta_b(1)) -sin(deta_theta_b(1)); 0 sin(deta_theta_b(1)) cos(deta_theta_b(1))];
    Rb1y = [cos(deta_theta_b(2)) 0 sin(deta_theta_b(2)); 0 1 0; -sin(deta_theta_b(2)) 0 cos(deta_theta_b(2))];
    Rb1z = [cos(deta_theta_b(3)) -sin(deta_theta_b(3)) 0; sin(deta_theta_b(3)) cos(deta_theta_b(3)) 0; 0 0 1];
    Rb1=Rb1x*Rb1y*Rb1z;
    Rb2x = [1 0 0; 0 cos( deta_theta_b(4)) -sin(deta_theta_b(4)); 0 sin(deta_theta_b(4)) cos(deta_theta_b(4))];
    Rb2y = [cos(deta_theta_b(5)) 0 sin(deta_theta_b(5)); 0 1 0; -sin(deta_theta_b(5)) 0 cos(deta_theta_b(5))];
    Rb2z = [cos(deta_theta_b(6)) -sin(deta_theta_b(6)) 0; sin(deta_theta_b(6)) cos(deta_theta_b(6)) 0; 0 0 1];
    Rb2=Rb2x*Rb2y*Rb2z;
    Rb3x = [1 0 0; 0 cos( deta_theta_b(7)) -sin(deta_theta_b(7)); 0 sin(deta_theta_b(7)) cos(deta_theta_b(7))];
    Rb3y = [cos(deta_theta_b(8)) 0 sin(deta_theta_b(8)); 0 1 0; -sin(deta_theta_b(8)) 0 cos(deta_theta_b(8))];
    Rb3z = [cos(deta_theta_b(9)) -sin(deta_theta_b(9)) 0; sin(deta_theta_b(9)) cos(deta_theta_b(9)) 0; 0 0 1];
    Rb3=Rb3x*Rb3y*Rb3z;
    Rc1x = [1 0 0; 0 cos( deta_theta_c(1)) -sin(deta_theta_c(1)); 0 sin(deta_theta_c(1)) cos(deta_theta_c(1))];
    Rc1y = [cos(deta_theta_c(2)) 0 sin(deta_theta_c(2)); 0 1 0; -sin(deta_theta_c(2)) 0 cos(deta_theta_c(2))];
    Rc1z = [cos(deta_theta_c(3)) -sin(deta_theta_c(3)) 0; sin(deta_theta_c(3)) cos(deta_theta_c(3)) 0; 0 0 1];
    Rc1=Rc1x*Rc1y*Rc1z;
    Rc2x = [1 0 0; 0 cos( deta_theta_c(4)) -sin(deta_theta_c(4)); 0 sin(deta_theta_c(4)) cos(deta_theta_c(4))];
    Rc2y = [cos(deta_theta_c(5)) 0 sin(deta_theta_c(5)); 0 1 0; -sin(deta_theta_c(5)) 0 cos(deta_theta_c(5))];
    Rc2z = [cos(deta_theta_c(6)) -sin(deta_theta_c(6)) 0; sin(deta_theta_c(6)) cos(deta_theta_c(6)) 0; 0 0 1];
    Rc2=Rc2x*Rc2y*Rc2z;
    Rc3x = [1 0 0; 0 cos( deta_theta_c(7)) -sin(deta_theta_c(7)); 0 sin(deta_theta_c(7)) cos(deta_theta_c(7))];
    Rc3y = [cos(deta_theta_c(8)) 0 sin(deta_theta_c(8)); 0 1 0; -sin(deta_theta_c(8)) 0 cos(deta_theta_c(8))];
    Rc3z = [cos(deta_theta_c(9)) -sin(deta_theta_c(9)) 0; sin(deta_theta_c(9)) cos(deta_theta_c(9)) 0; 0 0 1];
    Rc3=Rc3x*Rc3y*Rc3z;
    angles = [pi/6, pi/6+2*pi/3, pi/6+4*pi/3];
    R1=[cos(angles(1)) -sin(angles(1)) 0; sin((angles(1))) cos(angles(1)) 0; 0 0 1];
    R2=[cos(angles(2)) -sin(angles(2)) 0; sin((angles(2))) cos(angles(2)) 0; 0 0 1];
    R3=[cos(angles(3)) -sin(angles(3)) 0; sin((angles(3))) cos(angles(3)) 0; 0 0 1];
    a = zeros(3,3);
    b = zeros(3,3);
    for i = 1:3
        b(:,i) = [(R+deta_b(1,i))*cos(angles(i))-deta_b(2,i)*sin(angles(i)); (R+deta_b(1,i))*sin(angles(i))+deta_b(2,i)*cos(angles(i)); +deta_b(3,i)]; % 静平台铰点局部坐标
        a(:,i) = [(r+deta_a(1,i))*cos(angles(i))-deta_a(2,i)*sin(angles(i)); (r+deta_a(1,i))*sin(angles(i))+deta_a(2,i)*cos(angles(i)); +deta_a(3,i)]; % 动平台铰点局部坐标
    end
        % 计算全局坐标
    B = zeros(3,3);
    for i = 1:3
        B(:,i) = -b(:,i) + R_total * a(:,i) + [x;y;z];
    end  
    e2=[0 1 0]';
    F(1)=sum((B(:,1)-R1*Rb1*[0 0 q_x(1)]').^2)-(L+deta_l(1))^2;
    F(2)=sum((B(:,2)-R2*Rb2*[0 0 q_x(2)]').^2)-(L+deta_l(2))^2;
    F(3)=sum((B(:,3)-R3*Rb3*[0 0 q_x(3)]').^2)-(L+deta_l(3))^2;
    F(4)=(B(:,1)-R1*Rb1*[0 0 q_x(1)]')'*R1*Rb1*Rc1*e2;
    F(5)=(B(:,2)-R2*Rb2*[0 0 q_x(2)]')'*R2*Rb2*Rc2*e2;
    F(6)=(B(:,3)-R3*Rb3*[0 0 q_x(3)]')'*R3*Rb3*Rc3*e2;      
end