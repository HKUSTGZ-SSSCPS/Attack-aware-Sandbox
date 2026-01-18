% Robust MPC controller with auto-tuning and corrected constraints
% Reference: draft_2025 (19).pdf

function [Ao, F_opt, Q1_opt, Q2_opt, params] = robust_mpc_controller_auto(x_hat_MPC, x_bar, x, params)
    % Dimensions
    nx = params.dim_x;
    nu = params.dim_u;
    N  = params.N;

    % Error terms
    z = x_hat_MPC - x_bar;
    e = x - x_hat_MPC;

    % Build initial Me (error envelope)
    Me = diag((abs(e)+1e-2).^2);

    % Alpha and d lists (attack assumption)
    alpha_list = ones(1, N);  % assume all steps attacked
    d_list = 0.1 * ones(1, N);

    % Try solving with relaxed parameters
    [F_opt, Ao, Q1_opt, Q2_opt, params] = try_solve_with_tuning(x_hat_MPC, x_bar, x, Me, alpha_list, d_list, params);
end


function [F_opt, Ao, Q1_opt, Q2_opt, params] = try_solve_with_tuning(x_hat, x_bar, x, Me, alpha_list, d_list, params)
    psi_trials = [20, 10, 5];
    rho_trials = [0.01, 0.001];
    ubar_trials = [5, 3, 2];
    N_trials = [3, 5];

    for psi = psi_trials
        for rho = rho_trials
            for ubar = ubar_trials
                for N = N_trials
                    try
                        params.psi_bar = psi;
                        params.rho = rho;
                        params.u_bar = ubar;
                        params.N = N;

                        [Ao, F_opt, Q1_opt, Q2_opt] = robust_mpc_controller(x_hat, x_bar, x, Me, alpha_list, d_list, params);
                        return;  % Success
                    catch
                        continue;  % Try next combination
                    end
                end
            end
        end
    end

    error('MPC infeasible after all parameter tunings.');
end


function [Ao, F_opt, Q1_opt, Q2_opt] = robust_mpc_controller(x_hat_MPC, x_bar, x, Me, alpha_list, d_list, params)
% 实现文献中动态鲁棒MPC优化器（文档式34）
% 输出控制律为 u_k = F*(x_hat - x_bar)

% 基本参数
n_x = params.dim_x;
n_u = params.dim_u;
N = params.N;

% 状态误差
e = x - x_hat_MPC;
z = x_hat_MPC - x_bar;

cvx_begin sdp quiet
cvx_precision('low')   % 放宽CVX收敛容差

    variable gama
    variable Q1(n_x,n_x) semidefinite
    variable Q2(n_x,n_x) semidefinite
    variables G1(n_x,n_x) G12(n_x,n_x) G2(n_x,n_x)
    variable Y(n_u,n_x)
    variable M(n_x,n_x)
    variable X(n_u,n_u) symmetric
    variable z(n_x)  % 定义对角线元素向量
    Z = diag(z);  
    

    % 目标函数
    minimize(gama)

    % G̃_i
    Gi = [G1+G1'-Q1, G12'; G12, G2+G2'-Q2];

    % 1初始约束（文中式13，14）
    [1 - params.rho, z'; z, Q1] >= 0;
    [params.rho * Me, eye(n_x); eye(n_x), Q2] >= 0;

    % 3输入约束（文中式30）
    [G1+G1'+Q1, G12', Y';
     G12, G2+G2'+Q2, zeros(n_x,n_u);
     Y, zeros(n_u,n_x), X] >= 0;
     diag(X) <= params.u_bar^2;
    
     alpha_list = max(min(alpha_list, 0.99), 0.01);
    % 遍历预测时域
    for i = 1:N
        %alpha = alpha_list(i);
        alpha = 0.4;
        d = max(d_list(i), 1e-6);  % 防止除以0
        disp(compose('MSQB:i = %d', i));
        

        % % 4输出约束（文中式33）
        blk31 = sqrt(2) * eye(n_x) * [params.A*G1 + params.B*Y + params.A*G12, params.A*G2];
        blk32 = sqrt(2) * [eye(n_x), zeros(n_x)];

        LMI1 = [Gi, zeros(2*n_x), blk31';
                zeros(2*n_x), (1/d)*eye(2*n_x), blk32';
                blk31, blk32, Z];

        LMI1 == semidefinite(size(LMI1,1));

        diag(Z) <= params.psi_bar^2;

        % % 3MSQB 条件约束（文中式27） Lo
        % Delta31 = [M + params.Bo * Y + params.Lo*(G1 + G12), params.Lo*G2;
        %           (params.A - params.Lo)*(G1 + G12) - M + (params.B - params.Bo)*Y, (params.A - params.Lo)*G2];
        % % Delta31 = [params.Ao *G1 + params.Bo * Y + params.Lo*(G1 + G12), params.Lo*G2;
        % %           (params.A - params.Lo)*(G1 + G12) - params.Ao *G1 +
        % %           (params.B - params.Bo)*Y, (params.A -
        % %           params.Lo)*G2];Ao固定
        % Delta32 = [zeros(n_x), params.Lo*alpha;
        %            eye(n_x), -params.Lo*alpha];
        % Delta41 = [params.Lo*(G1 + G12), params.Lo*G2;
        %           -params.Lo*(G1 + G12), -params.Lo*G2];
        % W_o = [params.Lo, -params.Lo; zeros(n_x), params.Lo];
        % 
        % blk41 = sqrt(alpha*(1-alpha)) * Delta41;
        % blk42 = sqrt(alpha*(1-alpha)) * W_o;
        % 
        % R_sqrt = sqrtm(params.R);  % 更鲁棒
        % L_sqrt = sqrtm(params.L);
        % blk51 = R_sqrt * [Y, zeros(n_u, n_x)];
        % blk61 = blkdiag(L_sqrt, L_sqrt) * [G1, G12; zeros(n_x), G2];
        % 
        % LMI2 = [...
        %     (1 - params.rho)*Gi, zeros(2*n_x), Delta31', blk41', blk51', blk61';
        %     zeros(2*n_x), (params.rho/d)*eye(2*n_x), Delta32', blk42', zeros(2*n_x, n_u), zeros(2*n_x, 2*n_x);
        %     Delta31, Delta32, blkdiag(Q1, Q2), zeros(2*n_x), zeros(2*n_x, n_u), zeros(2*n_x, 2*n_x);
        %     blk41, blk42, zeros(2*n_x), blkdiag(Q1, Q2), zeros(2*n_x, n_u), zeros(2*n_x, 2*n_x);
        %     blk51, zeros(n_u, 2*n_x), zeros(n_u, 2*n_x), zeros(n_u, 2*n_x), gama*eye(n_u), zeros(n_u, 2*n_x);
        %     blk61, zeros(2*n_x, 2*n_x), zeros(2*n_x, 2*n_x), zeros(2*n_x, 2*n_x), zeros(2*n_x, n_u), gama*eye(2*n_x)
        % ];
        % LMI2 == semidefinite(size(LMI2,1));
    end

cvx_end

if strcmp(cvx_status, 'Infeasible')
    error('CVX问题不可行，检查约束是否过于严格或初始状态是否合理。');
elseif strcmp(cvx_status, 'Failed')
    error('CVX求解失败，可能是数值精度或矩阵维度错误。');
end

% 提取控制增益
F_opt = Y /G1;
Ao = M /G1;
Q1_opt = Q1;
Q2_opt = Q2;
end
