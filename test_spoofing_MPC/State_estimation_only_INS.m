%加上攻击，有检测器
function [out_profile_1,old_time,quant_residuals,est_IMU_bias, ...
    old_est_r_eb_e, old_est_v_eb_e,old_est_C_b_e,old_true_C_b_e,old_true_v_eb_e,...
    old_true_r_eb_e] = State_estimation_only_INS(in_profile, quant_residuals, ...
    est_IMU_bias, old_est_r_eb_e,old_est_v_eb_e,old_est_C_b_e,old_true_C_b_e,old_true_v_eb_e,old_true_r_eb_e,IMU_errors)



time = in_profile(1);
true_L_b = in_profile(2);
true_lambda_b = in_profile(3);
true_h_b = in_profile(4);
true_v_eb_n = in_profile(5:7);
true_eul_nb = in_profile(8:10)';
true_C_b_n = Euler_to_CTM(true_eul_nb)';
[true_r_eb_e,true_v_eb_e,true_C_b_e] =...
    NED_to_ECEF(true_L_b,true_lambda_b,true_h_b,true_v_eb_n,true_C_b_n);

% Time interval
tor_i = 0.5;

% Calculate specific force and angular rate
[true_f_ib_b,true_omega_ib_b] = Kinematics_ECEF(tor_i,true_C_b_e,...
    old_true_C_b_e,true_v_eb_e,old_true_v_eb_e,old_true_r_eb_e);

% Simulate IMU errors  %角速度和特定力
[meas_f_ib_b,meas_omega_ib_b,quant_residuals] = IMU_model(tor_i,...
    true_f_ib_b,true_omega_ib_b,IMU_errors,quant_residuals);

% Correct IMU errors
meas_f_ib_b = meas_f_ib_b - est_IMU_bias(1:3);
meas_omega_ib_b = meas_omega_ib_b - est_IMU_bias(4:6);

% Update estimated navigation solution  位置、速度、转移矩阵
%   r_eb_e        Cartesian position of body frame w.r.t. ECEF frame, resolved
%                 along ECEF-frame axes (m)
%   v_eb_e        velocity of body frame w.r.t. ECEF frame, resolved along
%                 ECEF-frame axes (m/s)
%   C_b_e         body-to-ECEF-frame coordinate transformation matrix
[est_r_eb_e,est_v_eb_e,est_C_b_e] = Nav_equations_ECEF(tor_i,...
    old_est_r_eb_e,old_est_v_eb_e,old_est_C_b_e,meas_f_ib_b,...
    meas_omega_ib_b);


%---前移，目的是不混合GNSS测量值。GNSS测量值解析只用于计算检检测值-----
% Convert navigation solution to NED 输出经、纬、高、速度、转换矩阵
[est_L_b,est_lambda_b,est_h_b,est_v_eb_n,est_C_b_n] =...
    ECEF_to_NED(est_r_eb_e,est_v_eb_e,est_C_b_e);

% Generate output profile record
out_profile_1(1,1) = time;
out_profile_1(1,2) = est_L_b;
out_profile_1(1,3) = est_lambda_b;
out_profile_1(1,4) = est_h_b;
out_profile_1(1,5:7) = est_v_eb_n;

% Reset old values
old_time = time;
old_true_r_eb_e = true_r_eb_e;
old_true_v_eb_e = true_v_eb_e;
old_true_C_b_e = true_C_b_e;
old_est_r_eb_e = est_r_eb_e;
old_est_v_eb_e = est_v_eb_e;
old_est_C_b_e = est_C_b_e;
end






