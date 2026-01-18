function [quant_residuals,out_profile_a, out_profile_d, ...
    old_est_r_eb_e_d,old_est_v_eb_e_d,old_est_C_b_e_d,old_est_r_eb_e_a, old_est_v_eb_e_a,...
    GNSS_epoch,exposure_flag,...
    old_true_r_eb_e_d, old_true_v_eb_e_d, old_true_C_b_e_d,...
    old_time,est_IMU_bias_d, est_clock_a] = State_estimation_in_exposure_check(K_matrix_denominator, K_matrix,Detector, ...
   GNSS_epoch,GNSS_config,GNSS_biases,...
    in_profile_a, in_profile_d, quant_residuals,IMU_errors,...
old_est_r_eb_e_d,old_est_v_eb_e_d,old_est_C_b_e_d, old_est_r_eb_e_a,old_est_v_eb_e_a,old_est_C_b_e_a, ...
old_true_r_eb_e_d, old_true_v_eb_e_d, old_true_C_b_e_d,est_clock_a,old_time,est_IMU_bias_d,e_fixed)


%inputs:
    % old_est_C_b_e_a 不变
    % old_est_r_eb_e_d,old_est_v_eb_e_d,old_est_C_b_e_d  defender——IMU的测量值
    % old_est_r_eb_e_a,old_est_v_eb_e_a,old_est_C_b_e_a  attacker——GNSS的测量值

%defender只使用IMU数值，attacker基于自己维护的state计算spoofed GNSS measurement
%===========================
% 算defender的IMU检测值
%============================

time = in_profile_d(1);

true_L_b = in_profile_d(2);
true_lambda_b = in_profile_d(3);
true_h_b = in_profile_d(4);
true_v_eb_n = in_profile_d(5:7);
true_eul_nb = in_profile_d(8:10)';
true_C_b_n = Euler_to_CTM(true_eul_nb)';

[true_r_eb_e_d,true_v_eb_e_d,true_C_b_e_d] =...
    NED_to_ECEF(true_L_b,true_lambda_b,true_h_b,true_v_eb_n,true_C_b_n);


% Time interval
tor_i = time - old_time;

% Calculate specific force and angular rate
[true_f_ib_b,true_omega_ib_b] = Kinematics_ECEF(tor_i,true_C_b_e_d,...
    old_true_C_b_e_d,true_v_eb_e_d,old_true_v_eb_e_d,old_true_r_eb_e_d);


% Simulate IMU errors  %角速度和特定力
[meas_f_ib_b,meas_omega_ib_b,quant_residuals] = IMU_model(tor_i,...
    true_f_ib_b,true_omega_ib_b,IMU_errors,quant_residuals);

% Correct IMU errors修改
% meas_f_ib_b = meas_f_ib_b - est_IMU_bias_d(1:3);
% meas_omega_ib_b = meas_omega_ib_b - est_IMU_bias_d(4:6);

% Update estimated navigation solution  位置、速度、转移矩阵
%   r_eb_e        Cartesian position of body frame w.r.t. ECEF frame, resolved
%                 along ECEF-frame axes (m)
%   v_eb_e        velocity of body frame w.r.t. ECEF frame, resolved along
%                 ECEF-frame axes (m/s)
%   C_b_e         body-to-ECEF-frame coordinate transformation matrix
[est_r_eb_e_d,est_v_eb_e_d,est_C_b_e_d] = Nav_equations_ECEF(tor_i,...
    old_est_r_eb_e_d,old_est_v_eb_e_d,old_est_C_b_e_d,meas_f_ib_b,...
    meas_omega_ib_b);

% Convert navigation solution to NED 输出经、纬、高、速度、转换矩阵
[est_L_b,est_lambda_b,est_h_b,est_v_eb_n,est_C_b_n] =...
    ECEF_to_NED(est_r_eb_e_d,est_v_eb_e_d,est_C_b_e_d);

% Generate defender output profile record
out_profile_d(1,1) = time;
out_profile_d(1,2) = est_L_b;
out_profile_d(1,3) = est_lambda_b;
out_profile_d(1,4) = est_h_b;
out_profile_d(1,5:7) = est_v_eb_n;

%  defender维护的旧值
% Reset old values
old_true_r_eb_e_d = true_r_eb_e_d;
old_true_v_eb_e_d = true_v_eb_e_d;
old_true_C_b_e_d = true_C_b_e_d;
old_est_C_b_e_d = est_C_b_e_d;
old_est_v_eb_e_d = est_v_eb_e_d;
old_est_r_eb_e_d = est_r_eb_e_d;

%===========================
% 算attacker这一把的攻击值
%============================

GNSS_epoch = GNSS_epoch + 1;

% Determine satellite positions and velocities
[sat_r_es_e,sat_v_es_e] = Satellite_positions_and_velocities(time,...
    GNSS_config);

%==========真实GNSS measurement begin===========
[GNSS_measurements,no_meas] = Generate_GNSS_measurements(...
    time,sat_r_es_e,sat_v_es_e,true_r_eb_e_d,true_L_b,true_lambda_b,...
    true_v_eb_e_d,GNSS_biases,GNSS_config);

% Constants
c = 299792458; % Speed of light in m/s
omega_ie = 7.292115E-5;  % Earth rotation rate in rad/s
Omega_ie = Skew_symmetric([0,0,omega_ie]);


%==========predicted GNSS measurement begin===========
%T2的计算不累加
pred_meas = zeros(no_meas,2);
u_as_e_T = zeros(no_meas,3);

tor_s = 0.5;

% 3. Propagate state estimates using (3.14) noting that only the clock
% states are non-zero due to closed-loop correction.
x_est_propagated(1:15,1) = 0;
x_est_propagated(16,1) = est_clock_a(1) + est_clock_a(2) * tor_s;
x_est_propagated(17,1) = est_clock_a(2);

for j = 1:no_meas

    % Predict approx range 
    delta_r = GNSS_measurements(j,3:5)' - est_r_eb_e_d; %第j行，第三到五列：Satellite ECEF position (m)- prior estimated ECEF user position (m)
    approx_range = sqrt(delta_r' * delta_r);

    % Calculate frame rotation during signal transit time using (8.36)
    C_e_I = [1, omega_ie * approx_range / c, 0;...4444
             -omega_ie * approx_range / c, 1, 0;...
             0, 0, 1];

    % Predict pseudo-range using (9.165)
    delta_r = C_e_I *  GNSS_measurements(j,3:5)' - est_r_eb_e_d;
    range = sqrt(delta_r' * delta_r);
    pred_meas(j,1) = range + x_est_propagated(16);
        
    % Predict line of sight
    u_as_e_T(j,1:3) = delta_r' / range;
        
    % Predict pseudo-range rate using (9.165)
    range_rate = u_as_e_T(j,1:3) * (C_e_I * (GNSS_measurements(j,6:8)' +...
        Omega_ie * GNSS_measurements(j,3:5)') - (est_v_eb_e_d +...
        Omega_ie * est_r_eb_e_d));        
    pred_meas(j,2) = range_rate + x_est_propagated(17);
end % for j

%==========predicted GNSS measurement end===========
delta_z(1:no_meas,1) = GNSS_measurements(1:no_meas,1) -pred_meas(1:no_meas,1);
delta_z((no_meas + 1):(2 * no_meas),1) = GNSS_measurements(1:no_meas,2) -pred_meas(1:no_meas,2);

delta_x = K_matrix * delta_z;

% Update IMU bias and GNSS receiver clock estimates
% 9. Update state estimates using (3.24)
x_est_new = x_est_propagated + delta_x;
est_IMU_bias_d = est_IMU_bias_d + x_est_new(10:15);
est_clock_a = x_est_new(16:17)';

old_est_v_eb_e_a = old_est_v_eb_e_a + delta_x(4:6);
old_est_r_eb_e_a = old_est_r_eb_e_a+  delta_x(7:9);
%old_est_C_b_e_a不变


exposure_flag=0;

lamda = (delta_z)' * inv(K_matrix_denominator) * (delta_z);

if lamda> Detector.threshold
    exposure_flag =1;
else
    %====================
    %通过detection 1，检查detector 2
    %====================
    if max(abs(delta_x(4:9)) - Detector.T_ECEF(4:9))>1e-05
        exposure_flag =1;
    end

end
disp(['GNSS_epoch=', num2str(GNSS_epoch), '  ,exposure_flag = ', num2str(exposure_flag), ...
    '  ,detection statistic = ', num2str(lamda)]);

%==========真实GNSS measurement end===========

% Convert navigation solution to NED 输出经、纬、高、速度、转换矩阵
[est_L_b_a,est_lambda_b_a,est_h_b_a,est_v_eb_n_a,~] =...
    ECEF_to_NED(old_est_r_eb_e_a,old_est_v_eb_e_a,old_est_C_b_e_a);

% Generate defender output profile record
out_profile_a(1,1) = time;
out_profile_a(1,2) = est_L_b_a;
out_profile_a(1,3) = est_lambda_b_a;
out_profile_a(1,4) = est_h_b_a;
out_profile_a(1,5:7) = est_v_eb_n_a;

old_time = time;

end % if time
