function Identification_matrix =err_mapping(z, theta_x, theta_y, R, r, l,TL)
% function [deta_x, deta_y, deta_z, deta_theta_x, deta_theta_y, deta_theta_z] =err_mapping(z, theta_x, theta_y, R, r, L, deta_q, deta_l, deta_a, deta_b, deta_theta_b, deta_theta_c)
    % 计算旋转矩阵
    % theta_z=atan(-sin(theta_x)*sin(theta_y)/(cos(theta_x)+cos(theta_y)));%x轴指向定平台坐标系
    theta_z=-asin(sin(theta_x)*sin(theta_y)/(1+cos(theta_x)*cos(theta_y)));%y轴指向定平台坐标系
    Rx = [1 0 0; 0 cos(theta_x) -sin(theta_x); 0 sin(theta_x) cos(theta_x)];
    Ry = [cos(theta_y) 0 sin(theta_y); 0 1 0; -sin(theta_y) 0 cos(theta_y)];
    Rz = [cos(theta_z) -sin(theta_z) 0; sin(theta_z) cos(theta_z) 0; 0 0 1];
    R_total = Rx * Ry* Rz;
    % x=-r*(cos(theta_z)*cos(theta_x)-cos(theta_z)*cos(theta_y)-sin(theta_x)*sin(theta_y)*sin(theta_z))/2;%x轴指向定平台坐标系
    % y=-r*(sin(theta_x)*sin(theta_y)*cos(theta_z)+cos(theta_x)*sin(theta_z));%x轴指向定平台坐标系
    x=-r*cos(theta_y)*sin(theta_z);%y轴指向定平台坐标系
    y=0.5*r*(cos(theta_y)*cos(theta_z)+sin(theta_x)*sin(theta_y)*sin(theta_z)-cos(theta_x)*cos(theta_z));%y轴指向定平台坐标系
    % Rb1x = [1 0 0; 0 cos( deta_theta_b(1)) -sin(deta_theta_b(1)); 0 sin(deta_theta_b(1)) cos(deta_theta_b(1))];
    % Rb1y = [cos(deta_theta_b(2)) 0 sin(deta_theta_b(2)); 0 1 0; -sin(deta_theta_b(2)) 0 cos(deta_theta_b(2))];
    % Rb1z = [cos(deta_theta_b(3)) -sin(deta_theta_b(3)) 0; sin(deta_theta_b(3)) cos(deta_theta_b(3)) 0; 0 0 1];
    % Rb1=Rb1x*Rb1y*Rb1z;
    % Rb2x = [1 0 0; 0 cos( deta_theta_b(4)) -sin(deta_theta_b(4)); 0 sin(deta_theta_b(4)) cos(deta_theta_b(4))];
    % Rb2y = [cos(deta_theta_b(5)) 0 sin(deta_theta_b(5)); 0 1 0; -sin(deta_theta_b(5)) 0 cos(deta_theta_b(5))];
    % Rb2z = [cos(deta_theta_b(6)) -sin(deta_theta_b(6)) 0; sin(deta_theta_b(6)) cos(deta_theta_b(6)) 0; 0 0 1];
    % Rb2=Rb2x*Rb2y*Rb2z;
    % Rb3x = [1 0 0; 0 cos( deta_theta_b(7)) -sin(deta_theta_b(7)); 0 sin(deta_theta_b(7)) cos(deta_theta_b(7))];
    % Rb3y = [cos(deta_theta_b(8)) 0 sin(deta_theta_b(8)); 0 1 0; -sin(deta_theta_b(8)) 0 cos(deta_theta_b(8))];
    % Rb3z = [cos(deta_theta_b(9)) -sin(deta_theta_b(9)) 0; sin(deta_theta_b(9)) cos(deta_theta_b(9)) 0; 0 0 1];
    % Rb3=Rb3x*Rb3y*Rb3z;
    % Rc1x = [1 0 0; 0 cos( deta_theta_c(1)) -sin(deta_theta_c(1)); 0 sin(deta_theta_c(1)) cos(deta_theta_c(1))];
    % Rc1y = [cos(deta_theta_c(2)) 0 sin(deta_theta_c(2)); 0 1 0; -sin(deta_theta_c(2)) 0 cos(deta_theta_c(2))];
    % Rc1z = [cos(deta_theta_c(3)) -sin(deta_theta_c(3)) 0; sin(deta_theta_c(3)) cos(deta_theta_c(3)) 0; 0 0 1];
    % Rc1=Rc1x*Rc1y*Rc1z;
    % Rc2x = [1 0 0; 0 cos( deta_theta_c(4)) -sin(deta_theta_c(4)); 0 sin(deta_theta_c(4)) cos(deta_theta_c(4))];
    % Rc2y = [cos(deta_theta_c(5)) 0 sin(deta_theta_c(5)); 0 1 0; -sin(deta_theta_c(5)) 0 cos(deta_theta_c(5))];
    % Rc2z = [cos(deta_theta_c(6)) -sin(deta_theta_c(6)) 0; sin(deta_theta_c(6)) cos(deta_theta_c(6)) 0; 0 0 1];
    % Rc2=Rc2x*Rc2y*Rc2z;
    % Rc3x = [1 0 0; 0 cos( deta_theta_c(7)) -sin(deta_theta_c(7)); 0 sin(deta_theta_c(7)) cos(deta_theta_c(7))];
    % Rc3y = [cos(deta_theta_c(8)) 0 sin(deta_theta_c(8)); 0 1 0; -sin(deta_theta_c(8)) 0 cos(deta_theta_c(8))];
    % Rc3z = [cos(deta_theta_c(9)) -sin(deta_theta_c(9)) 0; sin(deta_theta_c(9)) cos(deta_theta_c(9)) 0; 0 0 1];
    % Rc3=Rc3x*Rc3y*Rc3z;
    Rb1=eye(3);
    Rb2=eye(3);
    Rb3=eye(3);
    Rc1=eye(3);
    Rc2=eye(3);
    Rc3=eye(3);
    angles = [pi/6, pi/6+2*pi/3, pi/6+4*pi/3];
    R1=[cos(angles(1)) -sin(angles(1)) 0; sin((angles(1))) cos(angles(1)) 0; 0 0 1];
    R2=[cos(angles(2)) -sin(angles(2)) 0; sin((angles(2))) cos(angles(2)) 0; 0 0 1];
    R3=[cos(angles(3)) -sin(angles(3)) 0; sin((angles(3))) cos(angles(3)) 0; 0 0 1];
    a = zeros(3,3);
    b = zeros(3,3);
    for i = 1:3
        b(:,i) = [R*cos(angles(i)); R*sin(angles(i)); 0]; % 静平台铰点局部坐标
        a(:,i) = [r*cos(angles(i)); r*sin(angles(i)); 0]; % 动平台铰点局部坐标
    end
        % 计算全局坐标
    B = zeros(3,3);
    for i = 1:3
        B(:,i) = -b(:,i) + R_total * a(:,i) + [x;y;z];
    end
    
    % 计算移动副位移
    q = zeros(1,3);
    for i = 1:3
        e3=[0;0;1];
        q(i) =B(:,i)'*e3+sqrt((B(:,i)'*e3)^2+l^2-B(:,i)'*B(:,i)) ;
    end
    q1 = q(1); q2 = q(2); q3 = q(3);
        % 验证约束
    for i = 1:3
        Ai = q(i)*[0 0 1]';
        error = norm(B(:,i) - Ai) - l;
        if abs(error) > 1e-6
            warning('支链%d约束误差: %.6f', i, error);
        end
    end

    L = zeros(3,3);
    for i = 1:3
        L(:,i) = -b(:,i) + R_total * a(:,i) + [x; y; z]-q(i)*[0 0 1]';
    end
    w = zeros(3,3);
    v = zeros(3,3);
    w(:,1)=L(:,1);
    w(:,2)=L(:,2);
    w(:,3)=L(:,3);
    v(:,1)=R1*Rb1*Rc1*[0 1 0]';
    v(:,2)=R2*Rb2*Rc2*[0 1 0]';
    v(:,3)=R3*Rb3*Rc3*[0 1 0]';
    AA=[w(:,1)' cross((R_total*a(:,1)),w(:,1))'
        w(:,2)' cross((R_total*a(:,2)),w(:,2))'
        w(:,3)' cross((R_total*a(:,3)),w(:,3))'
        v(:,1)' cross((R_total*a(:,1)),v(:,1))'
        v(:,2)' cross((R_total*a(:,2)),v(:,2))'
        v(:,3)' cross((R_total*a(:,3)),v(:,3))'];
    BB=[w(:,1)'*R1*Rb1*[0 0 1]' l -w(:,1)'*R_total*R1 w(:,1)'*R1 (cross(R1*Rb1*q1*[0 0 1]',w(:,1)))'*R1*Rb1 zeros(1,3) zeros(1,14) zeros(1,14)
        zeros(1,14) w(:,2)'*R2*Rb2*[0 0 1]' l -w(:,2)'*R_total*R2 w(:,2)'*R2 (cross(R2*Rb2*q2*[0 0 1]',w(:,2)))'*R2*Rb2 zeros(1,3) zeros(1,14)
        zeros(1,14) zeros(1,14) w(:,3)'*R3*Rb3*[0 0 1]' l -w(:,3)'*R_total*R3 w(:,3)'*R3 (cross(R3*Rb3*q3*[0 0 1]',w(:,3)))'*R3*Rb3 zeros(1,3)
        0 0 -v(:,1)'*R_total*R1 v(:,1)'*R1 cross(R1*Rb1*q1*[0 0 1]',v(:,1))'*R1*Rb1+cross(w(:,1),v(:,1))'*R1*Rb1 cross(w(:,1),v(:,1))'*R1*Rb1*Rc1 zeros(1,14) zeros(1,14)
        zeros(1,14) 0 0 -v(:,2)'*R_total*R2 v(:,2)'*R2 cross(R2*Rb2*q2*[0 0 1]',v(:,2))'*R2*Rb2+cross(w(:,2),v(:,2))'*R2*Rb2 cross(w(:,2),v(:,2))'*R2*Rb2*Rc2 zeros(1,14)
        zeros(1,14) zeros(1,14) 0 0 -v(:,3)'*R_total*R3 v(:,3)'*R3 cross(R3*Rb3*q3*[0 0 1]',v(:,3))'*R3*Rb3+cross(w(:,3),v(:,3))'*R3*Rb3 cross(w(:,3),v(:,3))'*R3*Rb3*Rc3];
    % deta_r1=[deta_q(1) deta_l(1) deta_a(:,1)' deta_b(:,1)' deta_theta_b(:,1)' deta_theta_c(:,1)'];
    % deta_r2=[deta_q(2) deta_l(2) deta_a(:,2)' deta_b(:,2)' deta_theta_b(:,2)' deta_theta_c(:,2)'];
    % deta_r3=[deta_q(3) deta_l(3) deta_a(:,3)' deta_b(:,3)' deta_theta_b(:,3)' deta_theta_c(:,3)'];
    % deta_r=[deta_r1 deta_r2 deta_r3]';
    
    
    % 检查矩阵 AA 是否接近奇异
    if rcond(AA) < 1e-5
        warning('矩阵 AA 接近奇异，RCOND = %.2e。使用伪逆代替。', rcond(AA));
        AA_inv = pinv(AA); % 使用伪逆
        p=AA_inv *BB;
        % deta_p = p* deta_r;
        % deta_p = zeros(6,1);
    else
        AA_inv = inv(AA); % 正常求逆
        p=AA_inv *BB;
        % deta_p = p* deta_r;
    end
    R=[1 sin(theta_x)*tan(theta_y) -tan(theta_y)/cos(theta_x)+sin(theta_x)*tan(theta_y)*tan(theta_x)
       0 cos(theta_x) sin(theta_x)
       0 -sin(theta_x)/cos(theta_y) cos(theta_x)/cos(theta_y)];
    C=[eye(3) zeros(3,3)
       zeros(3,3) R];
    % t=R*[deta_p(4),deta_p(5),deta_p(6)]';
    % deta_p(4)=t(1);
    % deta_p(5)=t(2);
    % deta_p(6)=t(3);
    % TL=0.435;
    G=[1 0 0 0 TL*cos(theta_y) 0
       0 1 0 -TL*cos(theta_x)*cos(theta_y) TL*sin(theta_x)*sin(theta_y) 0
       0 0 1 -TL*sin(theta_x)*cos(theta_y) -TL*cos(theta_x)*sin(theta_y) 0];
    % G1=[1 0 0 0 0.6*cos(theta_y) 
    %    0 1 0 -0.6*cos(theta_x)*cos(theta_y) 0.6*sin(theta_x)*sin(theta_y) 
    %    0 0 1 -0.6*sin(theta_x)*cos(theta_y) -0.6*cos(theta_x)*sin(theta_y) ];
    % G2=[1 0 0 0 TL*cos(theta_y) 
    %    0 1 0 -TL*cos(theta_x)*cos(theta_y) TL*sin(theta_x)*sin(theta_y) 
    %    0 0 1 -TL*sin(theta_x)*cos(theta_y) -TL*cos(theta_x)*sin(theta_y) ];
    % GG=[G1;G2];
    % rank(GG)
    % deta_q=G*deta_p;
    Identification_matrix=G*C*pinv(AA)*BB;
    % error=norm(deta_q)
    
end