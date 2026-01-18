clear all

p = 100;         %预期前进距离
v_target = 1;   %预期前进速度
dt = 0.1;          % 时间步长 (秒)

C = [1 0 0 dt 0 0;
    0 1 0 0 dt 0;
    0 0 1 0 0 dt;
    0 0 0 1 0 0;
    0 0 0 0 1 0;
    0 0 0 0 0 1];

% C = [
%     0.95   0.02   0      0      0      0;
%     0.02   0.92   0.03   0      0      0;
%     0      0.03   0.89   0.02   0      0;
%     0      0      0.02   0.86   0.01   0;
%     0      0      0      0.01   0.83   0.02;
%     0      0      0      0      0.02   0.88;];

D = [0.5*dt^2 0 0;
    0 0.5*dt^2 0;
      0 0 0.5*dt^2;
    dt 0 0;
    0 dt 0;
    0 0 dt];
%-------------------
% Initialize MPC parameters
%--------------------
params.A = C;
params.B = D;
%params.C = eye(6);Q = blkdiag(Q1, Q2);
params.C = blkdiag(eye(3), zeros(3,3));
%params.Ao = C;
params.Bo = [0.005 0     0;
             0     0.005 0;
             0     0     0.005;
             0.001 0     0;
             0     0.001 0;
             0     0     0.001;];

params.R = 1 * eye(3);  % 输入惩罚提高10倍（抑制大输入）
params.L = 1 * eye(12);  % 状态惩罚降低10倍（允许更大状态偏差）

% desired_poles = [0.5, 0.41, 0.3, 0.43, 0.33,0.36];  % 观测器极点
% params.Lo = place(params.A, params.C', desired_poles)';
% params.Lo= ...
%    [0.9900         0         0         0         0         0
%          0    0.9900         0         0         0         0
%          0         0    0.9900         0         0         0
%     0.1000         0         0    0.9200         0         0
%          0    0.1000         0         0    0.9200         0
%          0         0    0.1000         0         0    0.9200];
params.Lo= ...
   [0.009900         0         0         0         0         0
         0    0.009900         0         0         0         0
         0         0    0.009900         0         0         0
    000         0         0    0.0009200         0         0
         0    000         0         0    0.0009200         0
         0         0    000         0         0    0.0009200];
%换方法，%哪一步。涉及到A矩阵范数的运算！｜A｜^h迭代后很小。
params.rho = 0.005;
params.u_bar = 20;
params.psi_bar = 100;  % 放宽输出误差限制
params.a = 5; %攻击周期
params.N =1;  %预测时域
params.dim_x = 6; % 状态维度n_x
params.dim_u = 3;
params.e =1;
params.K = 1;

%Me = diag([0.01, 0.01, 0.01, 0.5, 0.5, 0.5]);
Me = diag([10, 10, 10, 0.5, 0.5, 0.5]);

alpha_list=[0,0,0,0,0];
delta_list = [0,0,0,0,0];

x_hat= [-0.0385,  202.1379,  100.0573,   -0.0177,   10.0429,   -0.0133]';
x_hat_MPC = [-0.0385,  202.1379,  100.0573,   -0.0177,   10.0429,   -0.0133]';  % 初始状态估计
x_bar = [0, 202, 100, 0, 10, 0]';  % 参考
%x = [-3.3578,  205.7405,  100.0011,   -0.0179,   10.0363 ,  -0.0223]';% 当前系统状态
x = [0.33, 202.1, 100, 0, 10, 0]';
x_hat_MPC = [0.34, 202.1, 100, 0, 10, 0]'; 

x_bar = [0,0,0,0,0,0]';
x_hat_MPC = [0.1,0,0,0,0,0]';
x = [0.11,0,0,0,0,0]';

disp('-------- MPC 切换前状态 --------');
% disp('x ='); disp(x);
% disp('x_hat_MPC ='); disp(x_hat_MPC);
% disp('x_bar ='); disp(x_bar);
disp('Me = ');disp((x-x_hat_MPC)'*Me*(x-x_hat_MPC));

% 3. 调用 MPC 控制器
disp(alpha_list);
disp(delta_list);

[Ao, F_opt, Q1_opt, Q2_opt] = robust_mpc_controller_3(x_hat_MPC', x_bar', x', Me, alpha_list, delta_list, params,v_target, dt);
disp("F_opt");disp(F_opt);


% 步骤4：实施控制输入（公式9）
a = F_opt* (x_hat_MPC - x_bar);
a = max(min(a, params.u_bar), -params.u_bar);  % 饱和
disp(a);

% 5. 系统状态更新
x = C*x + D*a;
x(6) = -x(6);
y = x_hat;
x_hat_MPC = Ao * x_hat_MPC + params.Bo * a + params.Lo * (y-x_hat_MPC);

% 7. 误差椭球更新
Me = inv(Q2_opt) / (1 - x_hat_MPC' * (inv(Q1_opt) * x_hat_MPC));
e = x - x_hat_MPC;