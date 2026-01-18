%第三版推理，L_oy，\tilde v加入\bar x

function [Ao, F_opt, Q1_opt, Q2_opt] = robust_mpc_controller_3(x_hat_MPC, x_bar, x, Me, alpha_list, d_list, params,v_target, dt)

% 实现文档一适配的MSQB条件约束（含7×7块LMI）

bar_x_k_i = x_bar;
bar_x_k_i1 = x_bar;

% 基本参数
n_x = 6;  % 状态维度
n_u = 3;  % 输入维度
N = params.N;        % 预测时域

% 状态误差
e = x - x_hat_MPC;               % 估计误差 e = x - \hat{x}
z = x_hat_MPC - x_bar;           % 跟踪误差 z = \hat{x} - \bar{x}

cvx_begin sdp
    cvx_solver sedumi;
    %cvx_solver mosek;
    
    variables gama rho_inside  % 性能指标参数
    variable Q1(n_x,n_x) semidefinite  % Q = diag{Q1, Q2}
    variable Q2(n_x,n_x) semidefinite
    variables G1(n_x,n_x) G12(n_x,n_x) G2(n_x,n_x)  % 非奇异矩阵G = [G1 G12; 0 G2]
    variable Y(n_u,n_x)  % Y = F_k*G1（线性化控制增益）
    variable M(n_x,n_x)  % M = A_o*G1（线性化观测器矩阵）
    variable X(n_u,n_u) symmetric  % 输入约束辅助矩阵
    variable z_m(n_x)  % 输出约束辅助矩阵Z的对角线
    variable 
    Z = diag(z_m);
    
    % 约束1：Q1/Q2下界（放宽椭球约束）
    % Q1 >= scale * Q1_init;
    % Q2 >= scale * Q2_init;
    
    % 目标函数：最小化gamma
    minimize(gama)
    
    subject to
    
    % 定义\tilde{G}_i（增广状态辅助矩阵）
    Gi = [G1 + G1' - Q1, G12'; ...
        G12, G2 + G2' - Q2];
    
    G = [G1, zeros(n_x); G12, G2];  % 完整G矩阵
    
    
    % --------------------------
    % 1. 初始约束（增广状态椭球约束）
    % --------------------------
    [1 - params.rho, z; z', Q1] >= 0;  % 跟踪误差约束
    [params.rho * Me, eye(n_x); eye(n_x), Q2] >= 0;  % 估计误差约束
    
    % 遍历预测时域更新约束
    %alpha_list = max(min(alpha_list, 0.99), 0.01);
    for i = 1:N
        alpha = alpha_list(i);
        d = d_list(i);  % 原始扰动界
    
        bar_x_k_i(2) = x_bar(2) +  v_target * dt * (i-1);
        bar_x_k_i1(2) = x_bar(2) +  v_target * dt * i;
    
        % --------------------------
        % 2. MSQB条件约束（7×7块LMI）
        % --------------------------
        % 定义各子块
    
        Delta41 = [M + params.Bo*Y+params.Lo*(1-alpha)*(G1+G12),params.Lo*(1-alpha)*G2; ...
            params.A*(G1+G12)-M+(params.B-params.Bo)*Y-params.Lo*(1-alpha)*(G1+G12), (params.A - params.Lo*(1-alpha))*G2];
    
        Delta42 = [zeros(n_x, n_x), alpha*params.Lo; ...
            eye(n_x),        -alpha*params.Lo];
    
    
    
        % 块6: ℛ^(1/2)[Y 0]（输入性能项
        R_sqrt = sqrtm(params.R);
        blk51 = R_sqrt * [Y, zeros(n_u, n_x)];  % 3*12
    
        % 块7: ℒ^(1/2)G（状态性能项）
        blk61 = sqrtm(params.L) * G; %12*12
    
    
        LMI_msqb = [
            % 第1行：12*（12+12+12+12+3+12）
            (1 - rho_inside) * Gi, zeros(12,12),              zeros(12,12),                  Delta41',         blk51',          blk61'; ...
            % 第2行：12*(12+12+12+12+3+12)
            zeros(12,12),          (rho_inside/(1+d))*eye(12),zeros(12,12),                  Delta42',         zeros(12,3),     zeros(12,12); ...
            % 第3行：12*(12+12+12+12+3+12)
            zeros(12,12),          zeros(12,12),              params.rho/(params.K)*eye(12), eye(12),         zeros(12,3),     zeros(12,12); ...
            % 第4行：12*(12+12+12+12+3+12),
            Delta41,              Delta42,                    eye(12),                       blkdiag(Q1, Q2),   zeros(12,3),     zeros(12,12); ...
            % 第5行：3*(12+12+12+12+3+12)
            blk51,                 zeros(3,12),               zeros(3,12),                   zeros(3,12),       gama*eye(3),     zeros(3,12); ...
            % 第6行：12*(12+12+12+12+3+12)
            blk61,                 zeros(12,12),              zeros(12,12),                  zeros(12,12),      zeros(12,3),     gama*eye(12)];
    
    
        LMI_msqb == semidefinite(size(LMI_msqb, 1));  % 总维度：(2n_x+3n_x+2n_x+2n_x+n_u+2n_x+2n_x)×(...)
    
    
        % --------------------------
        % 3. 输入约束
        % --------------------------
        [G1 + G1' - Q1, G12',            Y'; ...
            G12,        G2 + G2' - Q2,   zeros(n_x, n_u); ...
            Y,          zeros(n_u, n_x), X] >= 0;
        diag(X) <= params.u_bar^2;
    
        % --------------------------
        % 4. 输出约束
        % --------------------------
        term1 = params.A*G1 + params.B*Y +params.A*G12;
        term2 = params.A*G2;
        blk41 = sqrt(2) * [term1, term2];
        blk42 = sqrt(2)*[eye(6), zeros(6,6)]; %6*12
        blk43 = sqrt(2)*[eye(6), eye(6) ];  %6*12

        % 构造LMI_output（所有块行数匹配）
        LMI_output = [
            %12*(12+12+12+6)
            Gi,            zeros(12, 12),    zeros(12,12), blk41';
            %12*(12+12+12+6)
            zeros(12, 12), (1/(1+d))*eye(12),zeros(12,12), blk42';
            %12*(12+12+12+6)
            zeros(12, 12), zeros(12, 12),    eye(12),      blk43';
            %6*(12+12+12+6)
            blk41,         blk42,            blk43,        Z];

        LMI_output == semidefinite(size(LMI_output, 1));

        diag(Z) <= params.psi_bar;
    
    end

cvx_end

% 7. 结果输出
if strcmp(cvx_status, 'Solved')
    disp('优化成功！');
    fprintf('最优gamma值: %.4f\n', gama);
else
    disp('优化失败: '); disp(cvx_status);
end

% 提取结果
F_opt = Y / G1;
Ao = M / G1;
t1 = (Ao+params.Lo)*bar_x_k_i'-bar_x_k_i1';
t2 = (params.A-Ao-params.Lo)*bar_x_k_i';
E = [t1; t2];
% disp("Ao");
% disp(Ao);
% disp("(Ao+params.Lo)*bar_x_k_i'");disp((Ao+params.Lo)*bar_x_k_i');
% disp("bar_x_k_i1");disp(bar_x_k_i1);
% disp("params.A-Ao-params.Lo");disp(params.A-Ao-params.Lo);
% disp("t1");disp(t1);
% disp("t2");disp(t2);
disp("E^2:");disp(E'*E);
% disp("bar_x_k_i");disp(bar_x_k_i);
% disp("bar_x_k_i1");disp(bar_x_k_i1);
Q1_opt = Q1;
Q2_opt = Q2;
end