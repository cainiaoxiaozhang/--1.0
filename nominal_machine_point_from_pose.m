function P = nominal_machine_point_from_pose(R,r,l,z, theta_x, theta_y, TL)
% 把你的姿态变量映射成机床坐标系下的理论点
% 这里只是桥接定义，不改变你的误差模型本体
theta_z=-asin(sin(theta_x)*sin(theta_y)/(1+cos(theta_x)*cos(theta_y)));%y轴指向定平台坐标系
Rx = [1 0 0; 0 cos(theta_x) -sin(theta_x); 0 sin(theta_x) cos(theta_x)];
Ry = [cos(theta_y) 0 sin(theta_y); 0 1 0; -sin(theta_y) 0 cos(theta_y)];
Rz = [cos(theta_z) -sin(theta_z) 0; sin(theta_z) cos(theta_z) 0; 0 0 1];
x=-r*cos(theta_y)*sin(theta_z);%y轴指向定平台坐标系
y=0.5*r*(cos(theta_y)*cos(theta_z)+sin(theta_x)*sin(theta_y)*sin(theta_z)-cos(theta_x)*cos(theta_z));%y轴指向定平台坐标系
P=[x,y,z]'+Rx*Ry*Rz*[0 0 -TL]';

P = P';
end