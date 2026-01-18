%第一版推理，固定Ao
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

% 原初值
Q1_init = eye(6);  % nz为跟踪误差z的维度
Q2_init = eye(6);  % ne为估计误差e的维度

% 放大系数（根据需要调整，如1.2~5倍）
scale = 50;
% scale = scale_base * (1 + 0.1*max(current_z_norm, current_e_norm));  % 动态放大
% % 限制scale最大值，避免过度放宽
% scale = min(scale, 500);  % 最大放大到500

cvx_begin sdp
cvx_solver sedumi;  % 更换求解器
cvx_precision('low')   % 放宽CVX收敛容差

    variable gama
    variable Q1(n_x,n_x) semidefinite
    variable Q2(n_x,n_x) semidefinite
    variables G1(n_x,n_x) G12(n_x,n_x) G2(n_x,n_x)
    variable Y(n_u,n_x)
    variable M(n_x,n_x)
    variable X(n_u,n_u) symmetric
    variable z_m(n_x)  % 定义对角线元素向量
    Z = diag(z_m);
    
    
    % 约束1：Q1, Q2正定且大于等于“放大后的初始矩阵”（放宽约束）
    Q1 >= scale * Q1_init;  % 下界为放大后的初值
    Q2 >= scale * Q2_init;



    % 目标函数
    minimize(gama)

    % G̃_i
    Gi = [G1+G1'-Q1, G12'; G12, G2+G2'-Q2];

    % --------------------------
    % 1. 初始约束（当前增广状态椭球约束）
    % --------------------------
    % 跟踪误差约束：z^T Q1^{-1} z <= 1 - \rho
    [1 - params.rho, z; z', Q1] >= 0;

    % 估计误差约束：e^T Q2^{-1} e <= \rho
    [params.rho * Me, eye(n_x); eye(n_x), Q2] >= 0;


    % --------------------------
    % 2. 输入约束（含Schur补引理转化）
    % --------------------------
    % 输入u = [F_k 0]\tilde{x}，约束E{||u||^2} <= \bar{u}^2
    [G1+G1'-Q1, G12', Y';
     G12, G2+G2'-Q2, zeros(n_x,n_u);
     Y, zeros(n_u,n_x), X] >= 0;
     diag(X) <= params.u_bar^2;

     %alpha_list = max(min(alpha_list, 0.99), 0.01);
    % 遍历预测时域
    for i = 1:N
        alpha = alpha_list(i);
        %alpha = 0;
        d = max(d_list(i), 1e-6);  % 防止除以0
        disp(compose('MSQB:i = %d，更新约束', i));
        

        % --------------------------
        % 3. 输出约束（含常数项E_ref，4×4块LMI）
        % --------------------------
        % 定义式(5)中的核心子块
        % 1. 块31：第三行第一块（含系统矩阵与优化变量）
        % blk31：[I I] * T_o,k+i * G（系统动态项）
        term1 = params.A*G1 + params.B*Y + (params.A - params.Ao - params.Lo)*G12;  % (A+BF_k)G1 + (B-Bo)Y + (A-Ao-Lo)G12
        term2 = (params.A - params.Lo)*G2;  % (A-Lo)G2
        blk31 = [term1, term2];

        % blk32：[I I] * H_o,k+i（扰动项）
        blk32 = sqrt(2) * [zeros(n_x, n_x), params.Lo, params.Lo];  % 维度：n_x × 3n_x
        
        % blk33：[I I] * E_ref,k+i（常数项）
        blk33 = [eye(n_x), eye(n_x)] * E_ref{i};  % 常数项对输出误差的影响
        

        % 4. 构造完整LMI矩阵（4*4）
        LMI_output = [
            Gi,                              zeros(2*n_x, 3*n_x),  sqrt(3)*blk31',  zeros(2*n_x, n_y);
            zeros(3*n_x, 2*n_x),             (3/d)*eye(3*n_x),     sqrt(3)*blk32',  zeros(3*n_x, n_y);
            sqrt(3)*blk31,                   sqrt(3)*blk32,        Z,               sqrt(3)*blk33';
            zeros(n_y, 2*n_x),               zeros(n_y, 3*n_x),    sqrt(3)*blk33,   eye(n_y)
        ];
        LMI_output == semidefinite(size(LMI_output, 1));  % 输出约束LMI
        diag(Z) <= params.psi_bar;  % 输出分量上界 z_j <= \bar{\psi}


        % --------------------------
        % 4. MSQB条件约束（含常数项影响，扩展扰动界）
        % --------------------------


        %  扩展扰动界：包含常数项E_ref的有界性（\bar{d} + \bar{E}^2）
        % E_norm = norm(E_ref{i});  % 常数项的模（预设上界）
        % d_extended = d + E_norm^2;  % 扩展扰动界（含常数项）
        
        Delta31 = [M + params.Bo * Y , params.Lo*G2;
                  (params.A - params.Lo)*(G1 + G12) - M + (params.B - params.Bo)*Y, (params.A - params.Lo)*G2];
        Delta32 = [zeros(n_x), params.Lo;
                   eye(n_x), -params.Lo];
        Delta41 = [params.Lo*G1, params.Lo*G2;
                  -params.Lo*G1, -params.Lo*G2];
        W_o = [params.Lo, -params.Lo; 
                zeros(n_x, n_x), params.Lo];

        blk41 = sqrt(alpha*(1-alpha)) * Delta41;
        blk42 = sqrt(alpha*(1-alpha)) * W_o;

        R_sqrt = sqrtm(params.R);  % 更鲁棒
        L_sqrt = sqrtm(params.L);
        blk51 = R_sqrt * [Y, zeros(n_u, n_x)];
        blk61 = blkdiag(L_sqrt, L_sqrt) * [G1, G12; zeros(n_x), G2];

        LMI2 = [...
            (1 - params.rho)*Gi, zeros(2*n_x), Delta31', blk41', blk51', blk61';
            zeros(2*n_x), (params.rho/d)*eye(2*n_x), Delta32', blk42', zeros(2*n_x, n_u), zeros(2*n_x, 2*n_x);
            Delta31, Delta32, blkdiag(Q1, Q2), zeros(2*n_x), zeros(2*n_x, n_u), zeros(2*n_x, 2*n_x);
            blk41, blk42, zeros(2*n_x), blkdiag(Q1, Q2), zeros(2*n_x, n_u), zeros(2*n_x, 2*n_x);
            blk51, zeros(n_u, 2*n_x), zeros(n_u, 2*n_x), zeros(n_u, 2*n_x), gama*eye(n_u), zeros(n_u, 2*n_x);
            blk61, zeros(2*n_x, 2*n_x), zeros(2*n_x, 2*n_x), zeros(2*n_x, 2*n_x), zeros(2*n_x, n_u), gama*eye(2*n_x)
        ];
        LMI2 == semidefinite(size(LMI2,1));

    end

cvx_end

if strcmp(cvx_status, 'Infeasible')
    error('Infeasible');
elseif strcmp(cvx_status, 'Failed')
    error('Failed');
end

% 提取控制增益
F_opt = Y /G1;
Ao = M /G1;
Q1_opt = Q1;
Q2_opt = Q2;
end

