%第一次被攻击后，计算一个delta_S 用2.2简单算法
function [r_NED, lamda, x_est_new, est_C_b_e_new,est_v_eb_e_new,est_r_eb_e_new,est_IMU_bias_new,...
    est_clock_new,P_matrix_new] = TC_KF_Epoch_att_1st(diviation_M_M,true_measurements, GNSS_measurements,...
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
% est_C_b_e_new = (eye(3) - Skew_symmetric(x_est_new(1:3))) * est_C_b_e_old;
% est_v_eb_e_new = est_v_eb_e_old - x_est_new(4:6);
% est_r_eb_e_new = est_r_eb_e_old - x_est_new(7:9);


est_C_b_e_new = est_C_b_e_old;
est_v_eb_e_new = est_v_eb_e_old;
est_r_eb_e_new = est_r_eb_e_old;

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
n_s = size(JH,2);

[~,~, Sk]= S_k_prime(zeros(6,1),GNSS_measurements,...
    no_meas,tor_s,est_C_b_e_new,est_v_eb_e_new,est_r_eb_e_new,...
    est_IMU_bias_old,est_clock_old,P_matrix_old,meas_f_ib_b,...
    est_L_b_old,TC_KF_config);

T = chi2inv(1 - 0.05, 1 * 8 *2);  %chi2inv(1 - Detector.alpha, Detector.time_window * no_GNSS_meas *2);
delta_z_add = design_defensive_shake(delta_z, Sk, T);
dt = 0.5;

B = [0.5*dt^2 0 0;
    0 0.5*dt^2 0;
    0 0 0.5*dt^2;
    dt 0 0;
    0 dt 0;
    0 0 dt];
% (delta_z-delta_z_add)' * inv(Sk) * (delta_z-delta_z_add)
r_NED = delta_z_to_rNED(delta_z_add, JH, B, est_C_b_e_new, Sk,T);
%delta_z_add = rNED_to_delta_z_add(r_NED, JH, B, est_C_b_e_new, Sk);
% delta_x_opt = solve_delta_x_direct(JH, Sk_inv, T, tor_s);
% 
% pre_v_eb_e_shake = est_v_eb_e_old + delta_x_opt(1:3);
% pre_r_eb_e_shake = est_r_eb_e_old + delta_x_opt(4:6);
% 
% pred_meas_shake_next_time = JH * ([est_v_eb_e_old;est_r_eb_e_old]+delta_x_opt);

end

function [r_min] = delta_z_to_rNED(delta_z, JH, B, C_b_e, S_k,T)
M = JH * B * C_b_e;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 第二步：计算约束核心矩阵Q = M' * S_k^{-1} * M
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 计算S_k的逆（因S_k正定，直接用inv()，若数值不稳定可改用cholinv）
S_k_inv = inv(S_k);
% 计算3×3正定矩阵Q
Q = M' * S_k_inv * M;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 第三步：特征值分解找最优方向（Q的最小特征值对应特征向量）
% 原理：Q正定，最小2-范数的r必沿Q最小特征值的特征向量（方向最优）
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
[V, Lambda] = eig(Q);  % V: 特征向量矩阵（列向量），Lambda: 特征值对角矩阵
% 提取特征值并找到最小特征值及其索引
eigenvalues = diag(Lambda);
[lambda_min, idx_min] = min(eigenvalues);
% 提取最小特征值对应的特征向量（单位向量，方向最优）
e_min = V(:, idx_min);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 第四步：计算最小r（沿e_min方向缩放，满足约束边界r^T Q r = 4T²）
% 推导：设r = k*e_min，代入约束得k² * e_min^T Q e_min = 4T² → k = 2T / sqrt(lambda_min)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
k_min = 2 * T / sqrt(lambda_min);  % 最小缩放系数
r_min = k_min * e_min;  % 最小2-范数的r

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 第五步：验证约束满足性（确保‖δz_k^INS‖_{S_k^-1} > 2T）
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 计算δz_k^INS = M*r_min
delta_z_INS = M * r_min;
%(delta_z - delta_z_INS)' * S_k_inv * (delta_z - delta_z_INS)
% 计算加权范数‖δz_k^INS‖_{S_k^-1}
weighted_norm = sqrt(delta_z_INS' * S_k_inv * delta_z_INS);
% 输出验证结果
fprintf('==================== 结果验证 ====================\n');
fprintf('加权范数‖δz_k^INS‖_{S_k^-1} = %.4f\n', weighted_norm);
fprintf('阈值2T = %.4f\n', 2*T);
if weighted_norm > 2*T
    fprintf('✓ 计算的r_min满足约束条件（加权范数 > 2T）\n');
else
    warning('✗ 计算的r_min不满足约束条件，需检查参数（如S_k是否正定、M是否满列秩）');
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 第六步：输出最小r
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
fprintf('\n==================== 最小r结果 ====================\n');
fprintf('r_min的2-范数 = %.4f\n', norm(r_min));
fprintf('r_min = \n');
disp(r_min);
end

function delta_z_add = rNED_to_delta_z_add(r_NED, JH, B, C_b_e, S_k)
delta_z_add = JH * B * C_b_e * r_NED;
end

function r_NED = delta_z_to_rNED_3(delta_z, JH, B, C_b_e, S_k)
% delta_z_to_rNED
% 从测量偏移 δz 反推出 NED 坐标下的控制扰动 r_NED
%
% 输入：
%   delta_z  - 测量偏移 (2m×1)
%   JH       - 观测雅可比矩阵
%   B        - 控制到状态的映射矩阵
%   C_b_e    - 姿态矩阵 (body->ECEF)
%   S_k      - 测量协方差矩阵 (可选)
%
% 输出：
%   r_NED    - 控制扰动 (3×1)
    % Step 1: 组合系统映射矩阵
    M = JH * B * C_b_e;   % 尺寸 ~ (2m×3)
    
    % Step 2: 若未提供 S_k，使用普通最小二乘
    if nargin < 5 || isempty(S_k)
        S_k = eye(size(M,1));
    end

    % Step 3: 计算加权最小二乘解
    S_inv = inv(S_k);
    H = M' * S_inv * M;
    b = M' * S_inv * delta_z;

    % Step 4: 数值稳定性增强（防奇异）
    if rcond(H) < 1e-8
        warning('Matrix is ill-conditioned. Applying Tikhonov regularization.');
        H = H + 1e-6 * eye(size(H));
    end

    % Step 5: 求解 r_NED
    r_NED = H \ b;

    % Step 6: 输出调试信息
    disp('||delta_z - M*r|| = ');
    disp(norm(delta_z - M*r_NED));
end


function delta_x_opt = solve_delta_x_direct(JH,Sk_inv, T, tor_s)

% ---------- 参数设置 ----------
v_max = 1;          % 最大速度扰动 (m/s)
r_max = 100;         % 最大位置扰动 (m)
eps_r = 0.01;       % 运动学容差 (m)
n_s = 6;

% ---------- 目标函数 ----------
obj = @(dx) norm(dx)^2;   % minimize ||δx||²

% ---------- 非线性约束 ----------
nonlcon = @(dx) deal([], nonlinear_constraints(dx, JH, Sk_inv, T, tor_s, eps_r));

% ---------- 线性约束 ----------
A = []; b = []; Aeq = []; beq = [];
lb = [-v_max*ones(3,1); -r_max*ones(3,1)];
ub = [ v_max*ones(3,1);  r_max*ones(3,1)];

% ---------- 优化选项 ----------
opts = optimoptions('fmincon','Display','iter','Algorithm','interior-point',...
    'MaxIterations',300,'StepTolerance',1e-8);

% ---------- 求解 ----------
delta_x0 = zeros(n_s,1);
[delta_x_opt,~,exitflag,output] = fmincon(obj, delta_x0, A,b,Aeq,beq,lb,ub,nonlcon,opts);

if exitflag <= 0
    warning('fmincon未收敛: %s', output.message);
end

end


function [c, ceq] = nonlinear_constraints(dx, JH, Sk_inv, T, tor_s, eps_r)
    delta_z = JH * dx;
    % ---- 检测约束 (逼近公式19) ----
    detect_term = delta_z' * Sk_inv * delta_z - T^2;
    c1 = -detect_term;  % >=0 → detect_term >= 0
    
    % ---- 动力学约束 ----
    delta_v = dx(1:3);
    delta_r = dx(4:6);
    c2 = norm(delta_r - delta_v * tor_s) - eps_r;
    
    % 聚合约束
    c = [c1; c2];
    ceq = [];
end
function [delta_z] = design_defensive_shake(delta_z, S, T)
slack=0.01;
v = delta_z / norm(delta_z);  
temp = v' * inv(S) *v;
k = T / sqrt(temp)+slack;
delta_z = k*v;
end

function [delta_z] = design_defensive_shake_2(delta_z, S, T)
% ==========================================================
%  Defensive Shake Design (sufficient condition version)
% ==========================================================
% 输入：
%   S             - innovation covariance matrix (2m x 2m)
%   T             - detection threshold (scalar)
%   scale_factor  - optional scaling (>1), e.g. 1.05 or 1.2
%
% 输出：
%   delta_z       - designed defensive shake (2m x 1)
%
% 理论依据：
%   要满足   ||delta_z||_{S^{-1}} > 2T
%   即：     delta_z' * S^{-1} * delta_z > (2T)^2
%
% 设计思路：
%   1. 选择一个“方向”向量 v；
%   2. 在该方向上调整幅值，使其满足上述条件；
%   3. 可选地乘以 scale_factor (>1) 增加鲁棒性。
%
% ==========================================================
scale_factor = 1.00005;

n = size(S,1);  % 16

% Step 1: 计算加权逆矩阵
S_inv = inv(S);

% Step 2: 生成一个随机方向向量 (单位化)
v = -delta_z / norm(delta_z);  

% v = randn(n,1);
% v = v / norm(v);

% Step 3: 计算在该方向上范数的S^{-1}-加权系数
norm_Sinv = sqrt(v' * S_inv * v);   % 这代表||v||_{S^{-1}}

% Step 4: 计算所需的放大因子alpha，使得 ||delta_z||_{S^{-1}} = 2T
%         => alpha * norm_Sinv = 2T  => alpha = 2T / norm_Sinv
alpha = 2 * T / norm_Sinv;

% Step 5: 生成delta_z并加上安全系数scale_factor
delta_z_add = scale_factor * alpha * v;

% Step 6: 验证条件是否满足
norm_Sinv_delta = sqrt(delta_z_add' * S_inv * delta_z_add);
fprintf('||delta_z||_{S^{-1}} = %.4f, target = %.4f -> %s\n', ...
        norm_Sinv_delta, 2*T, string(norm_Sinv_delta > 2*T));

end

function [est_C_b_e_old,est_v_eb_e_old,est_r_eb_e_old, est_L_b_old] = ECEF_old_delta_x( ...
    delta_S, est_C_b_e_old,est_v_eb_e_old,est_r_eb_e_old)

% Step 1: ECEF → NED
[est_L_b, est_lambda_b, est_h_b, est_v_eb_n, est_C_b_n] = ...
    ECEF_to_NED(est_r_eb_e_old, est_v_eb_e_old, est_C_b_e_old);

% Step 2: 在NED坐标下添加扰动（速度、位置）
[est_L_b_new, est_lambda_b_new, est_h_b_new, est_v_eb_n_new] = ...
    NED_old_local_delta(delta_S, est_L_b, est_lambda_b, est_h_b, est_v_eb_n);

% Step 3: NED → ECEF
[est_r_eb_e_old, est_v_eb_e_old, est_C_b_e_old] = ...
    NED_to_ECEF(est_L_b_new, est_lambda_b_new, est_h_b_new, est_v_eb_n_new, est_C_b_n);

est_L_b_old = est_L_b_new;

end

function [H_matrix,P_matrix_propagated, S_k_prime]= S_k_prime(delta_S,GNSS_measurements,...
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


% [est_C_b_e_old,est_v_eb_e_old,est_r_eb_e_old, est_L_b_old] = ECEF_old_delta_x( ...
%     delta_S, est_C_b_e_old,est_v_eb_e_old,est_r_eb_e_old);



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
S_k_prime = H_matrix * P_matrix_propagated * H_matrix' + R_matrix;
%S_t_prime = H_matrix * P_matrix_propagated * H_matrix' + 0* R_matrix;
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

% Debug 输出（可选）
disp('--- NED_add_local_delta ---');
disp(['ΔL = ', num2str(dL*180/pi), ' deg']);
disp(['Δλ = ', num2str(dlambda*180/pi), ' deg']);
disp(['Δh = ', num2str(dh), ' m']);
disp(['v_eb_n_new = ', mat2str(v_eb_n_new,4)]);
end
