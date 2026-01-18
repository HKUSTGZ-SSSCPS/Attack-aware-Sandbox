%第二版推理，L_o(y-\hat x) 确定A_o

function [F_opt, Q1_opt, Q2_opt] = robust_mpc_controller_2(x_hat_MPC, x_bar, x, Me, alpha_list, d_list, params,v_target, dt)

% 实现文档一适配的MSQB条件约束（含7×7块LMI）

bar_x_k_i = x_bar;
bar_x_k_i1 = x_bar;

% 基本参数
n_x = params.dim_x;  % 状态维度
n_u = params.dim_u;  % 输入维度
N = params.N;        % 预测时域

% 状态误差
e = x - x_hat_MPC;               % 估计误差 e = x - \hat{x}
z = x_hat_MPC - x_bar;           % 跟踪误差 z = \hat{x} - \bar{x}

% 计算预测时域内的常数项 E_ref,k+i 及上界
E_ref = cell(N, 1);  % 存储E_ref,k+i = [A_o*bar_x - bar_x_next; (A-A_o)*bar_x]
E_norm_list = zeros(1, N);  % 存储每个E_ref的模（用于扩展扰动界）

for i = 1:N
    bar_x_k_i(2) = x_bar(2) +  v_target * dt * (i-1);
    bar_x_k_i1(2) = x_bar(2) +  v_target * dt * i;

    E_ref{i} = [params.Ao*bar_x_k_i' - bar_x_k_i1'; ...
        (params.A - params.Ao)*bar_x_k_i'];
    E_norm_list(i) = norm(E_ref{i});  % 正确计算常数项模值

end

% % Q1/Q2初始值与放大系数
% Q1_init = eye(n_x);
% Q2_init = eye(n_x);
% % 动态调整scale，根据误差大小自适应放宽约束
% current_error = max(norm(z), norm(e));
% scale = min(5 + 0.05*current_error, 20);  % 从原10降低初始值，上限也降低

cvx_begin sdp
cvx_solver sedumi;
%cvx_precision('low')
cvx_precision('medium');  % 比'low'更严格，但比'high'易收敛

variable gama  % 性能指标参数
variable Q1(n_x,n_x) semidefinite  % Q = diag{Q1, Q2}
variable Q2(n_x,n_x) semidefinite
variables G1(n_x,n_x) G12(n_x,n_x) G2(n_x,n_x)  % 非奇异矩阵G = [G1 G12; 0 G2]
variable Y(n_u,n_x)  % Y = F_k*G1（线性化控制增益）
%variable M(n_x,n_x)  % M = A_o*G1（线性化观测器矩阵）
variable X(n_u,n_u) symmetric  % 输入约束辅助矩阵
variable z_m(n_x)  % 输出约束辅助矩阵Z的对角线
Z = diag(z_m);

% 约束1：Q1/Q2下界（放宽椭球约束）
% Q1 >= scale * Q1_init;
% Q2 >= scale * Q2_init;

% 目标函数：最小化gamma
minimize(gama)

% 定义\tilde{G}_i（增广状态辅助矩阵）
Gi = [G1 + G1' - Q1, G12'; ...
    G12, G2 + G2' - Q2];
G = [G1, G12; zeros(n_x), G2];  % 完整G矩阵


% --------------------------
% 1. 初始约束（增广状态椭球约束）
% --------------------------
[1 - params.rho, z; z', Q1] >= 0;  % 跟踪误差约束
[params.rho * Me, eye(n_x); eye(n_x), Q2] >= 0;  % 估计误差约束


% --------------------------
% 2. 输入约束
% --------------------------
[G1 + G1' - Q1, G12', Y'; ...
    G12, G2 + G2' - Q2, zeros(n_x, n_u); ...
    Y, zeros(n_u, n_x), X] >= 0;
diag(X) <= params.u_bar^2;


% 遍历预测时域更新约束
%alpha_list = max(min(alpha_list, 0.99), 0.01);
for i = 1:N
    alpha = alpha_list(i);
    d = max(d_list(i), 1e-6);  % 原始扰动界
    E_norm = E_norm_list(i);   % 常数项E_ref的模
    d_extended = d + E_norm^2;  % 扩展扰动界（含常数项）

    % --------------------------
    % 3. MSQB条件约束（7×7块LMI）
    % --------------------------
    % 定义各子块
    % 块1: (1-ρ)Ṽᵢ
    blk11 = (1 - params.rho) * Gi;   %12*12

    % 块2: ρ/(d̄ₖ₊ᵢ + Ē²)I（扩展扰动界）
    blk22 = (params.rho / d_extended) * eye(3*n_x);  % 18*18

    % 块3: Δ₃₁,ᵢ（T_o相关项） 12* 12
    Delta31 = [params.Ao*G1 + params.Bo*Y, params.Lo*G2; ...
        (params.A - params.Lo)*(G1 + G12) - params.Ao* G1 + (params.B - params.Bo)*Y, ...
        (params.A - params.Lo)*G2];

    % 块4: √(α(1-α))Δ₄₁,ᵢ（攻击周期性项） 12*12
    Delta41 = [params.Lo*G1, params.Lo*G2; ...
        -params.Lo*G1, -params.Lo*G2];
    blk41 = sqrt(alpha*(1 - alpha)) * Delta41;


    %3. 修正blk42（攻击辅助矩阵块）
    % 维度需与Delta32匹配，为2n_x×3n_x（行数2n_x）
    % 块(4,2)：√(α(1-α))Wₒ，维度2n_x×3n_x
    W_o = [params.Lo, -params.Lo, zeros(n_x, n_x); ...         % 上块n_x×3n_x
        zeros(n_x, 2*n_x), params.Lo];                      % 下块n_x×3n_x → 总2n_x×3n_x
    blk42 = sqrt(alpha*(1 - alpha)) * W_o;  % 2n_x×3n_x

    % 块6: ℛ^(1/2)[Y 0]（输入性能项）
    R_sqrt = sqrtm(params.R);
    blk51 = R_sqrt * [Y, zeros(n_u, n_x)];  % 3*12

    % 块7: ℒ^(1/2)G（状态性能项）
    L_sqrt = sqrtm(params.L);
    blk61 = blkdiag(L_sqrt, L_sqrt) * G; %12*12

    % 1. 修正Delta32（扰动分配矩阵块）%12*18
    % Delta32需与H_o,k+i的3n_x列匹配，维度为2n_x×3n_x（行数2n_x，列数3n_x）
    Delta32 = [zeros(n_x, n_x), params.Lo, params.Lo; ...
        [eye(n_x), -params.Lo, -params.Lo]];

    % 2. 修正Delta_E（常数项相关块） 12*1
    Delta_E = [G1' * (params.Ao * bar_x_k_i'-bar_x_k_i1'); G2' * (params.A-params.Ao)* bar_x_k_i'];

    % 块(3,3)、(4,4)：Q = diag{Q1, Q2}，维度2n_x×2n_x
    Q = blkdiag(Q1, Q2);  % 2n_x×2n_x

    % 块(5,5)：γI，维度n_u×n_u
    gamma_I_u = gama * eye(n_u);  % n_u×n_u

    % 块(6,6)：γI，维度2n_x×2n_x
    gamma_I_x = gama * eye(2*n_x);  % 2n_x×2n_x


    LMI_msqb = [
        % 第1行：各块维度依次为2n_x×2n_x、2n_x×3n_x、2n_x×2n_x、2n_x×2n_x、2n_x×n_u、2n_x×2n_x、2n_x×1
        blk11,                          zeros(2*n_x, 3*n_x),  Delta31',                     blk41',                     blk51',                     blk61',                     Delta_E               ; ...
        % 第2行：各块维度依次为3n_x×2n_x、3n_x×3n_x、3n_x×2n_x、3n_x×2n_x、3n_x×n_u、3n_x×2n_x、3n_x×1
        zeros(3*n_x, 2*n_x),             blk22,                Delta32',                     blk42',                      zeros(3*n_x, n_u),          zeros(3*n_x, 2*n_x),         zeros(3*n_x, 1)         ; ...
        % 第3行：各块维度依次为2n_x×2n_x、2n_x×3n_x、2n_x×2n_x、2n_x×2n_x、2n_x×n_u、2n_x×2n_x、2n_x×1
        Delta31,                        Delta32,              Q,                           zeros(2*n_x, 2*n_x),         zeros(2*n_x, n_u),          zeros(2*n_x, 2*n_x),         zeros(2*n_x, 1)         ; ...
        % 第4行：各块维度依次为2n_x×2n_x、2n_x×3n_x、2n_x×2n_x、2n_x×2n_x、2n_x×n_u、2n_x×2n_x、2n_x×1
        blk41,                          blk42,                 zeros(2*n_x, 2*n_x),          Q,                           zeros(2*n_x, n_u),          zeros(2*n_x, 2*n_x),         zeros(2*n_x, 1)         ; ...
        % 第5行：各块维度依次为n_u×2n_x、n_u×3n_x、n_u×2n_x、n_u×2n_x、n_u×n_u、n_u×2n_x、n_u×1
        blk51,                          zeros(n_u, 3*n_x),    zeros(n_u, 2*n_x),            zeros(n_u, 2*n_x),           gamma_I_u,                  zeros(n_u, 2*n_x),         zeros(n_u, 1)           ; ...
        % 第6行：各块维度依次为2n_x×2n_x、2n_x×3n_x、2n_x×2n_x、2n_x×2n_x、2n_x×n_u、2n_x×2n_x、2n_x×1
        blk61,                          zeros(2*n_x, 3*n_x),  zeros(2*n_x, 2*n_x),          zeros(2*n_x, 2*n_x),         zeros(2*n_x, n_u),          gamma_I_x,                  zeros(2*n_x, 1)         ; ...
        % 第7行：各块维度依次为2n_x×2n_x、2n_x×3n_x、2n_x×2n_x、2n_x×2n_x、2n_x×n_u、2n_x×2n_x、2n_x×2n_x
        Delta_E',                        zeros(1, 3*n_x),  zeros(1, 2*n_x),          zeros(1, 2*n_x),         zeros(1, n_u),          zeros(1, 2*n_x),         params.rho                 ];


    LMI_msqb == semidefinite(size(LMI_msqb, 1));  % 总维度：(2n_x+3n_x+2n_x+2n_x+n_u+2n_x+2n_x)×(...)

    % --------------------------
    % 4. 输出约束
    % --------------------------
    term1 = params.A*G1 + params.B*Y + (params.A - params.Ao - params.Lo)*G12;  % n_x×n_x
    term2 = (params.A - params.Lo)*G2;  % n_x×n_x
    blk31 = [term1, term2];  % n_x×2n_x（6×12）

    blk32 = [zeros(n_x, n_x), params.Lo, params.Lo];  % n_x×3n_x（6×18）

    % 修正blk33：从向量改为矩阵（外积确保n_x×n_x维度）
    % [I I]E_ref的维度是n_x×1，外积后为n_x×n_x，确保行数匹配
    E_part = [eye(n_x), eye(n_x)] * E_ref{i};  % n_x×1（6×1）
    blk33 = E_part * E_part';  % n_x×n_x（6×6，外积构造矩阵）

    % 构造LMI_output（所有块行数匹配）
    LMI_output = [
        Gi,                              zeros(2*n_x, 3*n_x),  sqrt(3)*blk31',        zeros(2*n_x, n_x);  % 行1：2n_x行（12行）
        zeros(3*n_x, 2*n_x),             (3/d_extended)*eye(3*n_x),     sqrt(3)*blk32',        zeros(3*n_x, n_x);  % 行2：3n_x行（18行）
        sqrt(3)*blk31,                   sqrt(3)*blk32,        Z,               sqrt(3)*blk33';      % 行3：n_x行（6行），blk33'是n_x×n_x
        zeros(n_x, 2*n_x),               zeros(n_x, 3*n_x),    sqrt(3)*blk33,   eye(n_x)              % 行4：n_x行（6行），blk33是n_x×n_x
        ];
    LMI_output == semidefinite(size(LMI_output, 1));
    diag(Z) <= params.psi_bar;
end

cvx_end

% 求解状态判断
if strcmp(cvx_status, 'Infeasible')
    error('MSQB约束不可行：尝试增大scale或放宽扰动界');
elseif strcmp(cvx_status, 'Failed')
    error('求解失败：检查矩阵维度或初始状态');
end

% 提取结果
F_opt = Y / G1;
%Ao = M / G1;
Q1_opt = Q1;
Q2_opt = Q2;
end