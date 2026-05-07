function [R, t] = best_fit_transform(A, B)
% 求刚体变换，使得：
% B ≈ R * A + t
%
% 输入：
%   A: n x 3，源点集
%   B: n x 3，目标点集
%
% 输出：
%   R: 3 x 3 旋转矩阵
%   t: 3 x 1 平移向量

    assert(size(A,2)==3 && size(B,2)==3, 'A 和 B 必须是 n x 3');
    assert(size(A,1)==size(B,1), 'A 和 B 点数必须一致');

    centroid_A = mean(A, 1);
    centroid_B = mean(B, 1);

    AA = A - centroid_A;
    BB = B - centroid_B;

    H = AA' * BB;
    [U, ~, V] = svd(H);

    R = V * U';

    % 防止反射
    if det(R) < 0
        V(:,3) = -V(:,3);
        R = V * U';
    end

    t = centroid_B' - R * centroid_A';
end