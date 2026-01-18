% Robust MPC controller under periodic bounded attack
% Every a-step, an additive attack vector may occur, bounded by d_list.
% Requires CVX toolbox.

function [Ao, F_opt, Q1, Q2] = robust_mpc_controller_basic(x_hat, x_bar, x, Me, alpha_list, d_list, params)

    % Extract parameters
    A = params.A;
    B = params.B;
    Ao = params.Ao;
    Bo = params.Bo;
    C = params.C;
    L = params.L;
    Lo = params.Lo;
    rho = params.rho;
    u_bar = params.u_bar;
    psi_bar = params.psi_bar;
    N = params.N;
    dim_x = params.dim_x;
    dim_u = params.dim_u;

    % CVX optimization
    cvx_begin sdp quiet
        variables Q1(dim_x, dim_x) Q2(dim_x, dim_x) G(dim_u, dim_x) tau
        expressions constraints_positive(N,1)

        % LMI condition (Lemma 2.2 style)
        M1 = Q1 - Me;
        M2 = Q2 - Q1;

        % LMI: robustness to attack bounded in d_list
        for i = 1:N
            d = d_list(i);
            alpha = alpha_list(i);
            constraints_positive(i) = trace(Q2) - alpha^2 * d^2;
        end

        % Compact LMI for control and output constraints
        blk = [Q2, G'; G, eye(dim_u) * u_bar^2];
        blk_output = [Q1, (C * (x_hat - x_bar))'; (C * (x_hat - x_bar)), eye(dim_x) * psi_bar^2];

        minimize( trace(Q2) + rho * tau )
        subject to
            Q1 >= 1e-6 * eye(dim_x);
            Q2 >= Q1 + 1e-6 * eye(dim_x);
            blk >= 0;
            blk_output >= 0;
            constraints_positive >= 0;
    cvx_end

    % Control law F = G * Q2^{-1}
    F_opt = G / Q2;
end
