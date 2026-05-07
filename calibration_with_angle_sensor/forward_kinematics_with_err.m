% 正运动学求解函数
function [x,y,z, theta_x, theta_y, theta_z] = forward_kinematics_with_err(q, R, r, L, initial_guess,deta_q, deta_l, deta_a, deta_b, deta_theta_b, deta_theta_c)
    options = optimoptions('fsolve', 'Display', 'off', 'Algorithm', 'levenberg-marquardt');
    solution = fsolve(@(xyz)equations(xyz, q, R, r, L,deta_q, deta_l, deta_a, deta_b, deta_theta_b, deta_theta_c), initial_guess, options);
    x = solution(1);
    y = solution(2);
    z = solution(3);
    theta_x = solution(4);
    theta_y = solution(5);
    theta_z = solution(6);
end

% 正运动学方程组
function F = equations(xyz, q, R, r, L,deta_q, deta_l, deta_a, deta_b, deta_theta_b, deta_theta_c)
    theta_x=xyz(4);
    theta_y=xyz(5);
    theta_z=xyz(6);
    Rx = [1 0 0; 0 cos(theta_x) -sin(theta_x); 0 sin(theta_x) cos(theta_x)];
    Ry = [cos(theta_y) 0 sin(theta_y); 0 1 0; -sin(theta_y) 0 cos(theta_y)];
    Rz = [cos(theta_z) -sin(theta_z) 0; sin(theta_z) cos(theta_z) 0; 0 0 1];
    R_total = Rx * Ry* Rz;
    x=xyz(1);%r*(cos(theta_z)*cos(theta_x)-cos(theta_z)*cos(theta_y)-sin(theta_x)*sin(theta_y)*sin(theta_z))/2;
    y=xyz(2);
    z=xyz(3);%r*(sin(theta_x)*sin(theta_y)*cos(theta_z)+cos(theta_x)*sin(theta_z));
    Rb1x = [1 0 0; 0 cos( deta_theta_b(1)) -sin(deta_theta_b(1)); 0 sin(deta_theta_b(1)) cos(deta_theta_b(1))];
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
        A(:,i)=B(:,i)-[0 0 q(i)]';
    end       
    e2=[0 1 0]';
    F(1)=sum((B(:,1)-R1*Rb1*[0 0 q(1)]').^2)-(L+deta_l(1))^2;
    F(2)=sum((B(:,2)-R2*Rb2*[0 0 q(2)]').^2)-(L+deta_l(2))^2;
    F(3)=sum((B(:,3)-R3*Rb3*[0 0 q(3)]').^2)-(L+deta_l(3))^2;
    % F(1)=norm(B(:,1)-R1*Rb1*[0 0 q(1)]')-L-deta_l(1);
    % F(2)=norm(B(:,2)-R2*Rb2*[0 0 q(2)]')-L-deta_l(2);
    % F(3)=norm(B(:,3)-R3*Rb3*[0 0 q(3)]')-L-deta_l(3);
    F(4)=(B(:,1)-R1*Rb1*[0 0 q(1)]')'*R1*Rb1*Rc1*e2;
    F(5)=(B(:,2)-R2*Rb2*[0 0 q(2)]')'*R2*Rb2*Rc2*e2;
    F(6)=(B(:,3)-R3*Rb3*[0 0 q(3)]')'*R3*Rb3*Rc3*e2;
end