function [X_aligned, R, t] = rigid_align_3d(X_est, X_true)
% X_est, X_true: N x 3

cent_est  = mean(X_est, 1);
cent_true = mean(X_true, 1);

A = X_est  - cent_est;
B = X_true - cent_true;

H = A' * B;
[U,~,V] = svd(H);

R = V * U';

% 防止反射
if det(R) < 0
    V(:,3) = -V(:,3);
    R = V * U';
end

t = cent_true' - R * cent_est';

% X_aligned = (R * X_est')' + t';
X_aligned = (R * X_est')' + t';
end