%第一次被攻击后，计算一个delta_S
function [delta_x_opt, lamda, x_est_new, est_C_b_e_new,est_v_eb_e_new,est_r_eb_e_new,est_IMU_bias_new,...
    est_clock_new,P_matrix_new] = TC_KF_Epoch_under_spoofing_first_attack(diviation_M_M,true_measurements, GNSS_measurements,...
    no_meas,tor_s,est_C_b_e_old,est_v_eb_e_old,est_r_eb_e_old,...
    est_IMU_bias_old,est_clock_old,P_matrix_old,meas_f_ib_b,...
    est_L_b_old,TC_KF_config,attack_margin)
%TC_KF_Epoch - Implements one cycle of the tightly coupled INS/GNSS
% extended Kalman filter plus closed-loop correction of all inertial states
%
% Software for use with "Principles of GNSS, Inertial, and Multisensor
% Integrated Navigation Systems," Second Edition.
%
% This function created 12/4/2012 by Paul Groves
%
% Inputs:
%   GNSS_measurements     GNSS measurement data:
%     Column 1              Pseudo-range measurements (m)
%     Column 2              Pseudo-range rate measurements (m/s)
%     Columns 3-5           Satellite ECEF position (m)
%     Columns 6-8           Satellite ECEF velocity (m/s)
%   no_meas               Number of satellites for which measurements are
%                         supplied
%   tor_s                 propagation interval (s)
%   est_C_b_e_old         prior estimated body to ECEF coordinate
%                         transformation matrix
%   est_v_eb_e_old        prior estimated ECEF user velocity (m/s)
%   est_r_eb_e_old        prior estimated ECEF user position (m)
%   est_IMU_bias_old      prior estimated IMU biases (body axes)
%   est_clock_old         prior Kalman filter state estimates
%   P_matrix_old          previous Kalman filter error covariance matrix
%   meas_f_ib_b           measured specific force
%   est_L_b_old           previous latitude solution
%   TC_KF_config
%     .gyro_noise_PSD     Gyro noise PSD (rad^2/s)
%     .accel_noise_PSD    Accelerometer noise PSD (m^2 s^-3)
%     .accel_bias_PSD     Accelerometer bias random walk PSD (m^2 s^-5)
%     .gyro_bias_PSD      Gyro bias random walk PSD (rad^2 s^-3)
%     .clock_freq_PSD     Receiver clock frequency-drift PSD (m^2/s^3)
%     .clock_phase_PSD    Receiver clock phase-drift PSD (m^2/s)
%     .pseudo_range_SD    Pseudo-range measurement noise SD (m)
%     .range_rate_SD      Pseudo-range rate measurement noise SD (m/s)
%
% Outputs:
%   delta_x_opt       shake-delta_x
%   est_C_b_e_new     updated estimated body to ECEF coordinate
%                      transformation matrix
%   est_v_eb_e_new    updated estimated ECEF user velocity (m/s)
%   est_r_eb_e_new    updated estimated ECEF user position (m)
%   est_IMU_bias_new  updated estimated IMU biases
%     Rows 1-3          estimated accelerometer biases (m/s^2)
%     Rows 4-6          estimated gyro biases (rad/s)
%   est_clock_new     updated Kalman filter state estimates
%     Row 1             estimated receiver clock offset (m)
%     Row 2             estimated receiver clock drift (m/s)
%   P_matrix_new      updated Kalman filter error covariance matrix


% Copyright 2012, Paul Groves
% License: BSD; see license.txt for details

% Constants (sone of these could be changed to inputs at a later date)
c = 299792458; % Speed of light in m/s
omega_ie = 7.292115E-5;  % Earth rotation rate in rad/s
R_0 = 6378137; %WGS84 Equatorial radius in meters
e = 0.0818191908425; %WGS84 eccentricity

% Begins

% Skew symmetric matrix of Earth rate
Omega_ie = Skew_symmetric([0,0,omega_ie]);

% SYSTEM PROPAGATION PHASE

% 1. Determine transition matrix using (14.50) (first-order approx)
Phi_matrix = eye(17);
Phi_matrix(1:3,1:3) = Phi_matrix(1:3,1:3) - Omega_ie * tor_s;
Phi_matrix(1:3,13:15) = est_C_b_e_old * tor_s;
Phi_matrix(4:6,1:3) = -tor_s * Skew_symmetric(est_C_b_e_old * meas_f_ib_b);
Phi_matrix(4:6,4:6) = Phi_matrix(4:6,4:6) - 2 * Omega_ie * tor_s;
geocentric_radius = R_0 / sqrt(1 - (e * sin(est_L_b_old))^2) *...
    sqrt(cos(est_L_b_old)^2 + (1 - e^2)^2 * sin(est_L_b_old)^2); % from (2.137)
Phi_matrix(4:6,7:9) = -tor_s * 2 * Gravity_ECEF(est_r_eb_e_old) /...
    geocentric_radius * est_r_eb_e_old' / sqrt (est_r_eb_e_old' *...
    est_r_eb_e_old);
Phi_matrix(4:6,10:12) = est_C_b_e_old * tor_s;
Phi_matrix(7:9,4:6) = eye(3) * tor_s;
Phi_matrix(16,17) = tor_s;

% 2. Determine approximate system noise covariance matrix using (14.82)
Q_prime_matrix = zeros(17);
Q_prime_matrix(1:3,1:3) = eye(3) * TC_KF_config.gyro_noise_PSD * tor_s;
Q_prime_matrix(4:6,4:6) = eye(3) * TC_KF_config.accel_noise_PSD * tor_s;
Q_prime_matrix(10:12,10:12) = eye(3) * TC_KF_config.accel_bias_PSD * tor_s;
Q_prime_matrix(13:15,13:15) = eye(3) * TC_KF_config.gyro_bias_PSD * tor_s;
Q_prime_matrix(16,16) = TC_KF_config.clock_phase_PSD * tor_s;
Q_prime_matrix(17,17) = TC_KF_config.clock_freq_PSD * tor_s;

% 3. Propagate state estimates using (3.14) noting that only the clock
% states are non-zero due to closed-loop correction.
x_est_propagated(1:15,1) = 0;
x_est_propagated(16,1) = est_clock_old(1) + est_clock_old(2) * tor_s;
x_est_propagated(17,1) = est_clock_old(2);

% 4. Propagate state estimation error covariance matrix using (3.46)
P_matrix_propagated = Phi_matrix * (P_matrix_old + 0.5 * Q_prime_matrix) *...
    Phi_matrix' + 0.5 * Q_prime_matrix;

% MEASUREMENT UPDATE PHASE
u_as_e_T = zeros(no_meas,3);
pred_meas = zeros(no_meas,2);

% Loop measurements =》Number of satellites
for j = 1:no_meas

    % Predict approx range
    delta_r = GNSS_measurements(j,3:5)' - est_r_eb_e_old; %第j行，第三到五列：Satellite ECEF position (m)- prior estimated ECEF user position (m)
    approx_range = sqrt(delta_r' * delta_r);

    % Calculate frame rotation during signal transit time using (8.36)
    C_e_I = [1, omega_ie * approx_range / c, 0;...
        -omega_ie * approx_range / c, 1, 0;...
        0, 0, 1];

    % Predict pseudo-range using (9.165)
    delta_r = C_e_I *  GNSS_measurements(j,3:5)' - est_r_eb_e_old;
    range = sqrt(delta_r' * delta_r);
    pred_meas(j,1) = range + x_est_propagated(16);

    % Predict line of sight
    u_as_e_T(j,1:3) = delta_r' / range;

    % Predict pseudo-range rate using (9.165)
    range_rate = u_as_e_T(j,1:3) * (C_e_I * (GNSS_measurements(j,6:8)' +...
        Omega_ie * GNSS_measurements(j,3:5)') - (est_v_eb_e_old +...
        Omega_ie * est_r_eb_e_old));
    pred_meas(j,2) = range_rate + x_est_propagated(17);

end % for j

% 5. Set-up measurement matrix using (14.126)
H_matrix = zeros((2 * no_meas),17);
H_matrix(1:no_meas,7:9) = u_as_e_T(1:no_meas,1:3);
H_matrix(1:no_meas,16) = ones(no_meas,1);
H_matrix((no_meas + 1):(2 * no_meas),4:6) = u_as_e_T(1:no_meas,1:3);
H_matrix((no_meas + 1):(2 * no_meas),17) = ones(no_meas,1);

% 6. Set-up measurement noise covariance matrix assuming all measurements
% are independent and have equal variance for a given measurement type.
R_matrix(1:no_meas,1:no_meas) = eye(no_meas) *...
    TC_KF_config.pseudo_range_SD^2;
R_matrix(1:no_meas,(no_meas + 1):(2 * no_meas)) =...
    zeros(no_meas);
R_matrix((no_meas + 1):(2 * no_meas),1:no_meas) =...
    zeros(no_meas);
R_matrix((no_meas + 1):(2 * no_meas),(no_meas + 1):(2 * no_meas)) =...
    eye(no_meas) * TC_KF_config.range_rate_SD^2;

% 7. Calculate Kalman gain using (3.21)
K_matrix_denominator = H_matrix * P_matrix_propagated * H_matrix' + R_matrix;
K_matrix = P_matrix_propagated * H_matrix' * inv(K_matrix_denominator);



% 8. Formulate measurement innovations using (14.119)
delta_z(1:no_meas,1) = GNSS_measurements(1:no_meas,1) -...
    pred_meas(1:no_meas,1);
delta_z((no_meas + 1):(2 * no_meas),1) = GNSS_measurements(1:no_meas,2) -...
    pred_meas(1:no_meas,2);

% 9. Update state estimates using (3.24)
x_est_new = x_est_propagated + K_matrix * delta_z;

% 10. Update state estimation error covariance matrix using (3.25)
P_matrix_new = (eye(17) - K_matrix * H_matrix) * P_matrix_propagated;

% CLOSED-LOOP CORRECTION

% Correct attitude, velocity, and position using (14.7-9)
est_C_b_e_new = (eye(3) - Skew_symmetric(x_est_new(1:3))) * est_C_b_e_old;
est_v_eb_e_new = est_v_eb_e_old - x_est_new(4:6);
est_r_eb_e_new = est_r_eb_e_old - x_est_new(7:9);

% Update IMU bias and GNSS receiver clock estimates
est_IMU_bias_new = est_IMU_bias_old + x_est_new(10:15);
est_clock_new = x_est_new(16:17)';


lamda = (delta_z)' * inv(K_matrix_denominator) * (delta_z);


%======================================================================
% 算法1：两阶段凸近似+SCP优化（基于CVX求解）
% 输入参数：
%   S0          - 标称创新协方差 (2m x 2m), m为卫星数
%   S_k         - 攻击前创新协方差 (2m x 2m)（论文中的S_k）
%   JH          - 雅可比矩阵 J^H (2m x n_s), n_s为δx维度（论文中n_s=17）
%   T           - 检测阈值 (标量)
%   Delta0      - 初始信任域半径 (标量, 如1e-2)
%   eps_num     - 数值保护小量 (标量, 如1e-8)
%   c_shrink    - 信任域收缩系数 (如0.5)
%   c_grow      - 信任域扩张系数 (如2.0)
%   eta1        - 改进率下界阈值 (如0.1)
%   eta2        - 改进率上界阈值 (如0.5)
%   Delta_t     - 采样时间 (标量, 即KF中的tor_s)
%   eps_kin     - 运动学约束阈值 (标量, 如1e-3)
%   t_max       - 最大迭代次数 (标量, 如15)
%   eps_delta   - 解收敛阈值 (标量, 如1e-4)
%   gamma_a     - 攻击后创新向量 (2m x 1)（来自论文公式(9)）
% 输出参数：
%   delta_x_opt - 最优INS偏差修正量 (n_s x 1)
%   tau_opt     - 辅助松弛变量 (标量)
%   lambda_opt  - S-lemma对偶变量 (标量)

%% --------------------------中间变量--------------------------
JH = H_matrix(1:2 * no_meas,4:9);

[H0,P0, S0]= S_t_prime_fun(zeros(6,1),GNSS_measurements,...
    no_meas,tor_s,est_C_b_e_new,est_v_eb_e_new,est_r_eb_e_new,...
    est_IMU_bias_old,est_clock_old,P_matrix_old,meas_f_ib_b,...
    est_L_b_old,TC_KF_config);


delta_temp = [0;0;0;0;1;0];

[Hk, Pk, Sk]= S_t_prime_fun(delta_temp,GNSS_measurements,...
    no_meas,tor_s,est_C_b_e_old,est_v_eb_e_old,est_r_eb_e_old,...
    est_IMU_bias_old,est_clock_old,P_matrix_old,meas_f_ib_b,...
    est_L_b_old,TC_KF_config);


%Sk = S0;

Sk_inv = inv(Sk);
S0_inv = inv(S0);           % 标称协方差逆
%S0 = K_matrix_denominator;   %16*16


% 1. 计算特征值相对偏差
rel_diff = norm(Sk_inv - S0_inv, 'fro') / norm(S0_inv, 'fro');
fprintf('Relative difference = %.3e(可行范围〉0.1)\n', rel_diff);


T = chi2inv(1 - 0.05, 1 * 8 *2);  %chi2inv(1 - Detector.alpha, Detector.time_window * no_GNSS_meas *2);
T =10;
%--------------------------初始化关键参数--------------------------

Delta_t = 1;
%eps_kin = 1e6;
eps_delta = 1;
eps_violation = 1;
%eps_num = 0;
t_max=20;
n_s = size(JH,2);       % δx维度
sample_t = 0.1;
c_shrink = 0.5;
c_grow = 2;
eta1 = 0.25;
eta2 = 0.75;


% ----------------构建运动学约束矩阵C（论文公式） --------------------
% δx状态顺序：[δθ(3); δv(3); δr(3); b_a(3); b_g(3); δt_u(1); δf_u(1)]（17维）
% C矩阵约束：||Cδx|| ≤ ε → C = [0_{1×3}, -Δt*I3, I3, 0_{1×8}]


C(1, 1:3) = -sample_t * ones(1, 3);  % 仅约束速度偏差（4-6列），姿态无运动学约束
C(1, 4:6) = ones(1, 3);  

slack = e-1;
%% 2. Stage 1：凸近似（获取初始点δx(0)）
fprintf('Stage 1: Convex Approximation...\n');
cvx_begin
    cvx_solver sedumi;  % 选择SDP求解器（可替换为sdpt3）
    variable delta_x0(n_s, 1)
    variable tau0 
    variable lambda0
    
    % 目标函数：最小化δx的2范数（论文公式17）
    minimize( norm(delta_x0, 2)+slack );

    LMI0 = [
        Sk_inv - lambda0 * S0_inv, -Sk_inv * JH * delta_x0;
        -(JH * delta_x0)' * Sk_inv, tau0 - (1 - lambda0) * T^2;
        ];

    LMI0 + slack * eye(size(LMI0,1)) >= 0;  % 松弛约束
    %LMI0 >= 0;  % 半正定约束
    
    % 约束2：SOC约束（论文公式24）
    norm( sqrtm(Sk_inv) * JH * delta_x0, 2 ) <= sqrt(tau0);
    
    % 约束3：运动学一致性约束（论文公式25）
    %norm( C * delta_x0, 2 ) <= eps_kin;

    tau0 >= 0;
    lambda0 >= 0;

    lambda0 <= 0.9;

cvx_end

% 检查Stage 1求解状态
if ~strcmp(cvx_status, 'Solved')
    fprintf('Stage 1 Solver Failed: %s', cvx_status);
end
delta_x_t = delta_x0;  % 初始迭代点δx(0)
tau_t = tau0;          % 初始τ
lambda_t = lambda0;    % 初始λ
t = 0;                 % 迭代计数
converged = false;     % 收敛标志
%kappa = 10 * norm(delta_x0, 2) / (T^2);  % 惩罚权重（文档建议：平衡抖动与违反量）
kappa = 0.5;

%% 3. Stage 2：SCP迭代优化
fprintf('Stage 2: SCP Refinement (Max Iter: %d)...\n', t_max);
while ~converged && t < t_max
    t = t + 1;
    fprintf('SCP Iteration %d, Trust Region Radius: %.4e\n', t, Delta_t);
    
    % -------------------------- Step 1：评估精确非线性模型 --------------------------
    % 计算当前δx(t)对应的精确创新协方差S'_t（论文公式12）
    % 注：S'_t依赖H(δx_t)和P(δx_t)，需从KF中获取当前δx_t对应的H和P
    % 此处假设已通过KF计算得到S_t_prime（用户需替换为实际计算逻辑）

    [~,~,S_t_prime] = S_t_prime_fun(delta_x_t,GNSS_measurements,...
    no_meas,tor_s,est_C_b_e_new,est_v_eb_e_new,est_r_eb_e_new,...
    est_IMU_bias_old,est_clock_old,P_matrix_old,meas_f_ib_b,...
    est_L_b_old,TC_KF_config);


    
    A_t = inv(S_t_prime);  % A_t = S'_t^{-1}（论文公式26)
    %A_t1 = inv(S_t_prime1); 
    
    % -------------------------- Step 2：构建凸子问题（带信任域） --------------------------
    cvx_begin quiet
        cvx_solver sedumi;
        variable delta_x(n_s, 1)
        variable tau
        variable lambda
        
        % 目标函数：最小化δx的2范数（与Stage 1一致）
        minimize( norm(delta_x, 2) )

        

        
        % 约束1：LMI半正定约束（替换S0为S'_t，论文公式26）
        LMI = [
            A_t - lambda * S0_inv,          -A_t * JH * delta_x;
            -(JH * delta_x)' * A_t,          tau - (1 - lambda) * T^2;
        ];
        LMI >= 0;
        
        % 约束2：SOC约束（替换S0为S'_t）

        norm( sqrtm(A_t) * JH * delta_x, 2 ) <= sqrt(tau);
        %norm( A_t^(1/2) * JH * delta_x, 2 ) <= sqrt(tau);
        
        % 约束3：运动学一致性约束
        norm( C * delta_x, 2 ) <= eps_kin;
        
        % 约束4：信任域约束（论文Stage 2 Step 1）
        norm( delta_x - delta_x_t, 2 ) <= Delta_t;

        tau >= 0;
        lambda >= 0;

    cvx_end
    
    % 检查当前迭代求解状态
    if ~strcmp(cvx_status, 'Solved')
        warning('SCP Iteration %d Solver Failed! Grow Trust Region.', t);
        Delta_t = c_shrink* Delta_t;  % 求解失败，收缩信任域
        continue;
    end
    % 提取候选解
    delta_x_plus = delta_x;    % δx+
    lambda_plus = lambda;      % λ+
    tau_plus = tau;            % τ+

    % -------------------------- Step 3：计算改进率ρ（论文公式27） --------------------------
    % 1. 计算模型预测的merit值（基于线性化模型S'_t）
    v_model_t = compute_constraint_violation(delta_x_t, lambda_t, S0, S_t_prime, JH, T);  % 当前点违反量
    P_model_t = kappa * norm(delta_x_t, 2) + (1-kappa) * v_model_t;                         % 当前点merit
    
    v_model_plus = compute_constraint_violation(delta_x_plus, lambda_plus, S0, S_t_prime, JH, T);  % 候选点违反量
    P_model_plus = norm(delta_x_plus, 2) + kappa * v_model_plus;                 % 候选点merit
    
    P_pred = P_model_t - P_model_plus;  % 预测改进量（文档公式27）

    % 2. 计算真实的merit值（基于精确非线性模型S'(δx_plus)）
   

    [~,~ ,S_plus_prime]= S_t_prime_fun(delta_x_plus,GNSS_measurements,...
    no_meas,tor_s,est_C_b_e_new,est_v_eb_e_new,est_r_eb_e_new,...
    est_IMU_bias_old,est_clock_old,P_matrix_old,meas_f_ib_b,...
    est_L_b_old,TC_KF_config);


    %v_true_t = compute_constraint_violation(delta_x_t, lambda_t, S0, S_t_prime, JH, T);  % 当前点真实违反量
    v_true_t = v_model_t;
    P_true_t = norm(delta_x_t, 2) + kappa * v_true_t;                         % 当前点真实merit
    
    v_true_plus = compute_constraint_violation(delta_x_plus, lambda_plus, S0, S_plus_prime, JH, T);  % 候选点真实违反量
    P_true_plus = norm(delta_x_plus, 2) + kappa * v_true_plus;                 % 候选点真实merit
    
    P_actual = P_true_t - P_true_plus;  % 实际改进量（文档公式27）

    % 3. 计算改进率（加eps_num防分母为0）
    %rho = P_actual / (P_pred + eps_num);
    rho = P_actual /P_pred;
    fprintf('Iteration %d: ρ = %.4e (η1=%.2f, η2=%.2f)\n', t, rho, eta1, eta2);
    
    % -------------------------- Step 4：信任域调整与迭代点更新 --------------------------
    if rho >= eta1 % eta1〈 eta2
        % 接受候选解，信任域不变
        delta_x_t = delta_x_plus;
        tau_t = tau_plus;
        lambda_t = lambda_plus;
        
        % 调整信任域
        if rho >= eta2
            Delta_t = c_grow * Delta_t;
        end
        
        % 检查收敛条件1：解变化量足够小且约束违反量为0
        if v_true_plus <= eps_violation && norm(delta_x_t - delta_x_t, 2) <= eps_delta
            converged = true;
            fprintf('SCP Converged: Constraint Violation and Change condition are satisfied. \n');

        end
    else
        % 拒绝候选解，收缩信任域
        Delta_t = c_shrink * Delta_t;
        fprintf('Reject Candidate, Shrink Trust Region to %.4e\n', Delta_t);
    end
    
    % 检查收敛条件2：最大迭代次数
    if t >= t_max
        converged = false;
        fprintf('SCP Terminated: Max Iterations Reached (%d)\n', t_max);
    end
end

%% 4. 输出最优解
delta_x_opt = delta_x_t;
tau_opt = tau_t;
lambda_opt = lambda_t;
end

%=====================constraint_violation=====================
 function v = compute_constraint_violation(delta_x, lambda, S_k, S_prime_delta_x, Js, T)
% 计算适配时序的约束违反量（不依赖k时刻GNSS测量）
% 输入参数：
%   delta_x         - 当前INS偏差修正量 (n_s x 1)，n_s为误差状态维度
%   lambda          - S-lemma对偶变量 (标量，≥0)
%   S_k             - k-1时刻已知的攻击前创新协方差 (2m x 2m)（）
%   S_prime_delta_x - 抖动后创新协方差（k-1时刻预测，）
%   Js              - 雅可比矩阵J^H (2m x n_s)（）
%   T               - 检测阈值 (标量)（）
% 输出参数：
%   v               - 约束违反量 (标量，≥0)

% 1. 计算A(δx) = S'(δx)^{-1}（）
A_delta_x = inv(S_prime_delta_x);

% 2. 计算LMI矩阵M(δx, λ)（）
d_z = Js * delta_x;
term1 = A_delta_x - lambda * inv(S_k);  % 左上角块
term2 = -A_delta_x * d_z;      % 右上角块（与左下角块对称）
term3 = d_z'* A_delta_x* d_z - (1 - lambda) * T^2;  % 右下角块
% 构建2×2 LMI矩阵（注：实际维度为(2m+1)×(2m+1)，此处简化为核心结构）
M = [term1, term2;     term2', term3];

% 3. 求解M的最小特征值
eigenvalues = eig(M);
lambda_min = min(real(eigenvalues));  % 取实部避免数值误差

% 4. 计算约束违反量
v = max(0, -lambda_min);  % 仅当最小特征值<0时，违反量>0

end

%==================================================================
function [est_C_b_e_add,est_v_eb_e_add,est_r_eb_e_add, est_L_b_add] = ECEF_add_delta_x( ...
    delta_S, est_C_b_e_old,est_v_eb_e_old,est_r_eb_e_old)

% Step 1: ECEF → NED
[est_L_b, est_lambda_b, est_h_b, est_v_eb_n, est_C_b_n] = ...
    ECEF_to_NED(est_r_eb_e_old, est_v_eb_e_old, est_C_b_e_old);

% Step 2: 在NED坐标下添加扰动（速度、位置）
[est_L_b_new, est_lambda_b_new, est_h_b_new, est_v_eb_n_new] = ...
    NED_add_local_delta(delta_S, est_L_b, est_lambda_b, est_h_b, est_v_eb_n);

% Step 3: NED → ECEF
[est_r_eb_e_add, est_v_eb_e_add, est_C_b_e_add] = ...
    NED_to_ECEF(est_L_b_new, est_lambda_b_new, est_h_b_new, est_v_eb_n_new, est_C_b_n);

est_L_b_add = est_L_b_new;

%检查
% [est_L_b_add,est_lambda_b_add,est_h_b_add,est_v_eb_n_add,est_C_b_n_add] = ECEF_to_NED( ...
%     est_r_eb_e_add, est_v_eb_e_add, est_C_b_e_add);
% 
% delta_S_check = -delta_S;
% 
% [est_L_b_add_before, est_lambda_b__before, est_h_b_before, est_v_eb_n__before] = ...
%     NED_add_local_delta(delta_S_check, est_L_b_add, est_lambda_b_add, est_h_b_add, est_v_eb_n_add);
% 
% [est_r_eb_e_before, est_v_eb_e_before, est_C_b_e_before] = ...
%     NED_to_ECEF(est_L_b_add_before, est_lambda_b__before, est_h_b_before, est_v_eb_n__before, est_C_b_n_add);
% 
% disp("est_r_eb_e_old");disp(est_r_eb_e_old);
% disp("est_r_eb_e_before"); disp(est_r_eb_e_before);
% disp("est_v_eb_e_old"); disp(est_v_eb_e_old);
% disp("est_v_eb_e_before");disp(est_v_eb_e_before);

end

function [L_b_new, lambda_b_new, h_b_new, v_eb_n_new] = ...
    NED_add_local_delta(delta_S, L_b, lambda_b, h_b, v_eb_n)
% --------------------------------------------------------------
% 在NED坐标系下添加扰动 δS = [δv_N; δv_E; δv_D; δr_N; δr_E; δr_D]
% 输入输出的纬度经度均为弧度制。
% --------------------------------------------------------------

% 常数
R_earth = 6378137;             % 地球半径 (m)
e = 0.0818191908425;           % WGS84偏心率
sinL = sin(L_b);
RN = R_earth / sqrt(1 - e^2 * sinL^2);        % 卯酉圈曲率半径
RM = RN * (1 - e^2) / (1 - e^2 * sinL^2);     % 子午圈曲率半径

% 解包 δS
delta_v = delta_S(1:3);  % [N,E,D]
delta_r = delta_S(4:6);  % [N,E,D]

% 更新位置
dL = delta_r(1) / (RM + h_b);                      % 纬度增量 (rad)
dlambda = delta_r(2) / ((RN + h_b) * cos(L_b));    % 经度增量 (rad)
dh = -delta_r(3);                                  % 向下为正 → 高度减少

L_b_new = L_b + dL;
lambda_b_new = lambda_b + dlambda;
h_b_new = h_b + dh;

% 更新速度
v_eb_n_new = v_eb_n + delta_v;

% % Debug 输出（可选）
% disp('--- NED_add_local_delta ---');
% disp(['ΔL = ', num2str(dL*180/pi), ' deg']);
% disp(['Δλ = ', num2str(dlambda*180/pi), ' deg']);
% disp(['Δh = ', num2str(dh), ' m']);
% disp(['v_eb_n_new = ', mat2str(v_eb_n_new,4)]);
end



function [H_matrix,P_matrix_propagated, S_t_prime]= S_t_prime_fun(delta_S,GNSS_measurements,...
    no_meas,tor_s,est_C_b_e_old,est_v_eb_e_old,est_r_eb_e_old,...
    est_IMU_bias_old,est_clock_old,P_matrix_old,meas_f_ib_b,...
    est_L_b_old,TC_KF_config)


c = 299792458; % Speed of light in m/s
omega_ie = 7.292115E-5;  % Earth rotation rate in rad/s
R_0 = 6378137; %WGS84 Equatorial radius in meters
e = 0.0818191908425; %WGS84 eccentricity

% Begins

% Skew symmetric matrix of Earth rate
Omega_ie = Skew_symmetric([0,0,omega_ie]);


[est_C_b_e_add,est_v_eb_e_add,est_r_eb_e_add, est_L_b_add] = ECEF_add_delta_x( ...
    delta_S, est_C_b_e_old,est_v_eb_e_old,est_r_eb_e_old);



% SYSTEM PROPAGATION PHASE
% 1. Determine transition matrix using (14.50) (first-order approx)
Phi_matrix = eye(17);
Phi_matrix(1:3,1:3) = Phi_matrix(1:3,1:3) - Omega_ie * tor_s;
Phi_matrix(1:3,13:15) = est_C_b_e_old * tor_s;
Phi_matrix(4:6,1:3) = -tor_s * Skew_symmetric(est_C_b_e_old * meas_f_ib_b);
Phi_matrix(4:6,4:6) = Phi_matrix(4:6,4:6) - 2 * Omega_ie * tor_s;
geocentric_radius = R_0 / sqrt(1 - (e * sin(est_L_b_add))^2) *...
    sqrt(cos(est_L_b_add)^2 + (1 - e^2)^2 * sin(est_L_b_add)^2); % from (2.137)
Phi_matrix(4:6,7:9) = -tor_s * 2 * Gravity_ECEF(est_r_eb_e_add) /...
    geocentric_radius * est_r_eb_e_add' / sqrt (est_r_eb_e_add' *...
    est_r_eb_e_add);
Phi_matrix(4:6,10:12) = est_C_b_e_add * tor_s;
Phi_matrix(7:9,4:6) = eye(3) * tor_s;
Phi_matrix(16,17) = tor_s;

% 2. Determine approximate system noise covariance matrix using (14.82)
Q_prime_matrix = zeros(17);
Q_prime_matrix(1:3,1:3) = eye(3) * TC_KF_config.gyro_noise_PSD * tor_s;
Q_prime_matrix(4:6,4:6) = eye(3) * TC_KF_config.accel_noise_PSD * tor_s;
Q_prime_matrix(10:12,10:12) = eye(3) * TC_KF_config.accel_bias_PSD * tor_s;
Q_prime_matrix(13:15,13:15) = eye(3) * TC_KF_config.gyro_bias_PSD * tor_s;
Q_prime_matrix(16,16) = TC_KF_config.clock_phase_PSD * tor_s;
Q_prime_matrix(17,17) = TC_KF_config.clock_freq_PSD * tor_s;

% 3. Propagate state estimates using (3.14) noting that only the clock
% states are non-zero due to closed-loop correction.
x_est_propagated(1:15,1) = 0;
x_est_propagated(16,1) = est_clock_old(1) + est_clock_old(2) * tor_s;
x_est_propagated(17,1) = est_clock_old(2);

% 4. Propagate state estimation error covariance matrix using (3.46)
P_matrix_propagated = Phi_matrix * (P_matrix_old + 0.5 * Q_prime_matrix) *...
    Phi_matrix' + 0.5 * Q_prime_matrix;

% MEASUREMENT UPDATE PHASE
u_as_e_T = zeros(no_meas,3);
pred_meas = zeros(no_meas,2);

% Loop measurements =》Number of satellites
for j = 1:no_meas

    % Predict approx range
    delta_r = GNSS_measurements(j,3:5)' - est_r_eb_e_add; %第j行，第三到五列：Satellite ECEF position (m)- prior estimated ECEF user position (m)
    approx_range = sqrt(delta_r' * delta_r);

    % Calculate frame rotation during signal transit time using (8.36)
    C_e_I = [1, omega_ie * approx_range / c, 0;...
        -omega_ie * approx_range / c, 1, 0;...
        0, 0, 1];

    % Predict pseudo-range using (9.165)
    delta_r = C_e_I *  GNSS_measurements(j,3:5)' - est_r_eb_e_add;
    range = sqrt(delta_r' * delta_r);
    pred_meas(j,1) = range + x_est_propagated(16);

    % Predict line of sight
    u_as_e_T(j,1:3) = delta_r' / range;

    % Predict pseudo-range rate using (9.165)
    range_rate = u_as_e_T(j,1:3) * (C_e_I * (GNSS_measurements(j,6:8)' +...
        Omega_ie * GNSS_measurements(j,3:5)') - (est_v_eb_e_add +...
        Omega_ie * est_r_eb_e_add));
    pred_meas(j,2) = range_rate + x_est_propagated(17);

end % for j

% 5. Set-up measurement matrix using (14.126)
H_matrix = zeros((2 * no_meas),17);
H_matrix(1:no_meas,7:9) = u_as_e_T(1:no_meas,1:3);
H_matrix(1:no_meas,16) = ones(no_meas,1);
H_matrix((no_meas + 1):(2 * no_meas),4:6) = u_as_e_T(1:no_meas,1:3);
H_matrix((no_meas + 1):(2 * no_meas),17) = ones(no_meas,1);

% 6. Set-up measurement noise covariance matrix assuming all measurements
% are independent and have equal variance for a given measurement type.
R_matrix(1:no_meas,1:no_meas) = eye(no_meas) *...
    TC_KF_config.pseudo_range_SD^2;
R_matrix(1:no_meas,(no_meas + 1):(2 * no_meas)) =...
    zeros(no_meas);
R_matrix((no_meas + 1):(2 * no_meas),1:no_meas) =...
    zeros(no_meas);
R_matrix((no_meas + 1):(2 * no_meas),(no_meas + 1):(2 * no_meas)) =...
    eye(no_meas) * TC_KF_config.range_rate_SD^2;

% 7. Calculate Kalman gain using (3.21)
S_t_prime = H_matrix * P_matrix_propagated * H_matrix' + R_matrix;
%S_t_prime = H_matrix * P_matrix_propagated * H_matrix' + 0* R_matrix;
end
