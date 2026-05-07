function R = rotation_matrix_from_vectors(a, b)
%ROTATION_MATRIX_FROM_VECTORS
% 求一个旋转矩阵 R，使得 R*a 与 b 方向重合
%
% 输入:
%   a, b : 3x1 或 1x3 三维向量
%
% 输出:
%   R    : 3x3 旋转矩阵，满足 R*a_hat = b_hat
%
% 说明:
%   这里是让单位化后的 a 和 b 重合。
%   若 a,b 模长不同，旋转只能对齐方向，不能改变长度。

    a = a(:);
    b = b(:);

    if norm(a) < 1e-12 || norm(b) < 1e-12
        error('输入向量不能为零向量。');
    end

    % 单位化
    a = a / norm(a);
    b = b / norm(b);

    % 叉积和点积
    v = cross(a, b);
    c = dot(a, b);
    s = norm(v);

    % 情况1：已经同向
    if s < 1e-12 && c > 0
        R = eye(3);
        return;
    end

    % 情况2：反向
    if s < 1e-12 && c < 0
        % 找一个与 a 不平行的轴
        if abs(a(1)) < 0.9
            tmp = [1;0;0];
        else
            tmp = [0;1;0];
        end

        u = cross(a, tmp);
        u = u / norm(u);

        % 绕 u 旋转 pi: R = -I + 2uu^T
        R = -eye(3) + 2*(u*u.');
        return;
    end

    % 一般情况：Rodrigues公式
    vx = [   0   -v(3)  v(2);
           v(3)   0    -v(1);
          -v(2)  v(1)   0   ];

    R = eye(3) + vx + vx*vx * ((1 - c)/(s^2));
end