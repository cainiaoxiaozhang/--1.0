function S_est = calibrate_base_from_points(P_ref, l_j, S_init)

x0 = S_init(:);
obj = @(x) base_obj(x, P_ref, l_j);

opts = optimoptions('lsqnonlin', ...
    'Display', 'off', ...
    'MaxIterations', 2000, ...
    'FunctionTolerance', 1e-14);

x = lsqnonlin(obj, x0, [], [], opts);
S_est = x(:).';

end

function r = base_obj(x, P_ref, l_j)
S = x(:).';
N = size(P_ref,1);
r = zeros(N,1);

for i = 1:N
    r(i) = norm(P_ref(i,:) - S) - l_j(i);
end
end