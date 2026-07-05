function D = q2D(q)
    % Componente vetorial
    epsilon = q(1:3);
    % Componente escalar
    eta = q(4);
    % Conversão para DCM
    %D = eta^2*eye(3) + 2*skew(epsilon)^2 - 2*eta*skew(epsilon);
    D = (eta^2-epsilon'*epsilon)*eye(3) ...
        + 2*(epsilon*epsilon') ...
        - 2*eta*skew(epsilon);
end