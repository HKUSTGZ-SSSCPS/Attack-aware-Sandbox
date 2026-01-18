function [meas_add_divi_M,diviation_M_M, attack_flag, detection_value_attacker] = Attacker_Against_M(Detector, ...
    no_meas,GNSS_measurements,...
  est_clock_old, tor_s, est_r_eb_e,est_v_eb_e,delta_a,TC_KF_config, P_matrix_propagated, e_fixed)

%output:
% attack_flag: 如果攻击者知道真实的累积检测值，当攻击余量小于0（阈值-累积检测值）的时候，攻击者可能会放弃攻击，知道攻击余量大于0.
%1. detection_value_attacker: the detector value calculated by the attacker
 
% Constants (sone of these could be changed to inputs at a later date)
c = 299792458; % Speed of light in m/s
omega_ie = 7.292115E-5;  % Earth rotation rate in rad/s

% Begins

% Skew symmetric matrix of Earth rate
Omega_ie = Skew_symmetric([0,0,omega_ie]);

%T2的计算不累加
pred_meas = zeros(no_meas,2);
meas_add_divi_M = zeros(no_meas,2); 
u_as_e_T = zeros(no_meas,3);

diviation_M_M = zeros(no_meas*2, 1);

%在原measurement上添加一个偏移量，添加后仍处于一个范围内。
%1 计算范围
[L_b_spoofer,lambda_b_spoofer,h_b_spoofer,v_eb_n_spoofer] = pv_ECEF_to_NED(est_r_eb_e,est_v_eb_e);

%经度纬度高度速度 
L_b_spoofer = L_b_spoofer + delta_a(1,1);                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                  
lambda_b_spoofer = lambda_b_spoofer + delta_a(2,1);
h_b_spoofer = h_b_spoofer + delta_a(3,1);
v_eb_n_spoofer =  v_eb_n_spoofer + delta_a(4:6,1);

[est_r_eb_e_spoofer,est_v_eb_e_spoofer] = pv_NED_to_ECEF(L_b_spoofer,lambda_b_spoofer,h_b_spoofer,v_eb_n_spoofer);



% 3. Propagate state estimates using (3.14) noting that only the clock
% states are non-zero due to closed-loop correction.
x_est_propagated(1:15,1) = 0;
x_est_propagated(16,1) = est_clock_old(1) + est_clock_old(2) * tor_s;
x_est_propagated(17,1) = est_clock_old(2);


% Loop measurements =》Number of satellites
for j = 1:no_meas

    % Predict approx range 
    delta_r = GNSS_measurements(j,3:5)' - est_r_eb_e_spoofer; %第j行，第三到五列：Satellite ECEF position (m)- prior estimated ECEF user position (m)
    approx_range = sqrt(delta_r' * delta_r);

    % Calculate frame rotation during signal transit time using (8.36)
    C_e_I = [1, omega_ie * approx_range / c, 0;...4444
             -omega_ie * approx_range / c, 1, 0;...
             0, 0, 1];

    % Predict pseudo-range using (9.165)
    delta_r = C_e_I *  GNSS_measurements(j,3:5)' - est_r_eb_e_spoofer;
    range = sqrt(delta_r' * delta_r);
    pred_meas(j,1) = range + x_est_propagated(16);
        
    % Predict line of sight
    u_as_e_T(j,1:3) = delta_r' / range;
        
    % Predict pseudo-range rate using (9.165)
    range_rate = u_as_e_T(j,1:3) * (C_e_I * (GNSS_measurements(j,6:8)' +...
        Omega_ie * GNSS_measurements(j,3:5)') - (est_v_eb_e_spoofer +...
        Omega_ie * est_r_eb_e_spoofer));        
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
K_matrix_denominator = H_matrix *P_matrix_propagated * H_matrix' + R_matrix;
K_matrix = P_matrix_propagated * H_matrix' * inv(K_matrix_denominator);


[L, flag] = chol(K_matrix_denominator, 'lower');
if flag~=0
    error('Attacker_Against_M中的矩阵K_matrix_denominator不是正定矩阵，无法cholesky分解。');
end

attack_margin = Detector.threshold;

violate_detection = 1;

while violate_detection==1 %构造并检查是否满足第二个detection条件
    %-------------------
    % use an ramdom attack direction vector
    %-------------------
    e = randn(2*no_meas,1);
    e = e/norm(e);

    e1 = sqrt(attack_margin) * e;
    a =L*e1;

    %-------------------
    % use a fixed attack direction vector
    %-------------------
    % e1 = sqrt(attack_margin) * e_fixed;
    % a =L*e1;

    %-------------------
    %Spoofing ALgorithm 1：
    % e is used same though the whole spoofing process
    %-------------------
    meas_add_divi_M(1:no_meas,1)= pred_meas(1:no_meas,1) + a(1:no_meas,1);
    meas_add_divi_M(1:no_meas,2)= pred_meas(1:no_meas,2) + a(no_meas+1:no_meas*2,1);

    %-------------------
    %Spoofing ALgorithm 2：
    % e is added to the original measurements in the first half process and
    % subtracted in secnd half process
    %-------------------
    % if GNSS_epoch/2==0  %the first 20s of attack
    %     meas_add_divi_M(1:no_meas,1)= pred_meas(1:no_meas,1) + a(1:no_meas,1);
    %     meas_add_divi_M(1:no_meas,2)= pred_meas(1:no_meas,2) + a(no_meas+1:no_meas*2,1);
    % else
    %     meas_add_divi_M(1:no_meas,1)= pred_meas(1:no_meas,1) - a(1:no_meas,1);
    %     meas_add_divi_M(1:no_meas,2)= pred_meas(1:no_meas,2) - a(no_meas+1:no_meas*2,1);
    % end

    meas_add_divi_M(1:no_meas,3:8) = GNSS_measurements(1:no_meas, 3:8);
    diviation_M = meas_add_divi_M -GNSS_measurements;
    diviation_M_M = [diviation_M(1:8,1);diviation_M(1:8,2)];


    delta_z(1:no_meas,1) = meas_add_divi_M(1:no_meas,1) -pred_meas(1:no_meas,1);
    delta_z((no_meas + 1):(2 * no_meas),1) = meas_add_divi_M(1:no_meas,2) -pred_meas(1:no_meas,2);

    detection_value_attacker = (delta_z)' * inv(K_matrix_denominator) * (delta_z);

%----检查是否可通过detector2，如果可通过用，不可通过缩小-----
    delta_x =K_matrix * delta_z;

    violate_detection=0;
    for i=1:17  %有超过阈值的
        if delta_x(i) > Detector.T_ECEF(i)
            violate_detection=1;
            disp("The attack deviation did not pass the detector 2, reconstructing...");
        end
        %y有违反的，减小a
        a = 0.9* L*e1;
        meas_add_divi_M(1:no_meas,1)= pred_meas(1:no_meas,1) + a(1:no_meas,1);
        meas_add_divi_M(1:no_meas,2)= pred_meas(1:no_meas,2) + a(no_meas+1:no_meas*2,1);
        meas_add_divi_M(1:no_meas,3:8) = GNSS_measurements(1:no_meas, 3:8);
        diviation_M = meas_add_divi_M -GNSS_measurements;
        diviation_M_M = [diviation_M(1:8,1);diviation_M(1:8,2)];
        delta_z(1:no_meas,1) = meas_add_divi_M(1:no_meas,1) -pred_meas(1:no_meas,1);
        delta_z((no_meas + 1):(2 * no_meas),1) = meas_add_divi_M(1:no_meas,2) -pred_meas(1:no_meas,2);
        detection_value_attacker = (delta_z)' * inv(K_matrix_denominator) * (delta_z);
    end
end





%GNSS_measurement
% Outputs:
%   GNSS_measurements     GNSS measurement data:
%     Column 1              Pseudo-range measurements (m)
%     Column 2              Pseudo-range rate measurements (m/s)
%     Columns 3-5           Satellite ECEF position (m)
%     Columns 6-8           Satellite ECEF velocity (m/s)

