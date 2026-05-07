function P = build_points_from_theta(P_theory, J_cell, theta)

    Np = size(P_theory, 1);
    P = zeros(Np, 3);

    for i = 1:Np
        P(i,:) = (P_theory(i,:).' + J_cell{i} * theta).';
    end
end