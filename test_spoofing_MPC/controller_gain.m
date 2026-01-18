% 1. 基础参数与系统矩阵（完全复用你的定义，确保一致）
dt = 0.5;
A = [1 0 0 dt 0 0;   % 行：x_pos, y_pos, z_pos, x_vel, y_vel, z_vel
     0 1 0 0 dt 0;
     0 0 1 0 0 dt;
     0 0 0 1 0 0;
     0 0 0 0 1 0;
     0 0 0 0 0 1];
B = [0.5*dt^2 0 0;   % 列：x_acc, y_acc, z_acc
     0 0.5*dt^2 0;
     0 0 0.5*dt^2;
     dt 0 0;
     0 dt 0;
     0 0 dt];

% 7. 第五步：验证整体闭环系统
closed_loop = A + B * Kc;
actual_poles = eig(closed_loop);
actual_poles_sorted = sort(actual_poles);

% 8. 输出最终结果

fprintf('===== 整体实际极点（排序后） =====\n');
disp(actual_poles_sorted);


 %2. 期望极点（按子系统拆分，与你的需求一致）
p_x = [0.85, 0.82];   % x方向：位置+速度子系统的极点
p_y = [0.86, 0.83];  % y方向：位置+速度子系统的极点
p_z = [0.96, 0.92];   % z方向：位置+速度子系统的极点
p_total = [p_x, p_y, p_z];

% 3. 第一步：正确提取子系统矩阵（关键！标注索引含义）
% --------------------------
% x方向子系统：状态=【x位置(第1行)、x速度(第4行)】，输入=【x加速度(第1列)】
% --------------------------
A_x = A([1, 4], [1, 4]);  % 行索引：1(x_pos)、4(x_vel)；列索引：1(x_pos)、4(x_vel)
B_x = B([1, 4], 1);       % 行索引同上；列索引：1(x_acc)
% --------------------------
% y方向子系统：状态=【y位置(第2行)、y速度(第5行)】，输入=【y加速度(第2列)】
% --------------------------
A_y = A([2, 5], [2, 5]);  % 行索引：2(y_pos)、5(y_vel)；列索引：2(y_pos)、5(y_vel)
B_y = B([2, 5], 2);       % 行索引同上；列索引：2(y_acc)
% --------------------------
% z方向子系统：状态=【z位置(第3行)、z速度(第6行)】，输入=【z加速度(第3列)】
% --------------------------
A_z = A([3, 6], [3, 6]);  % 行索引：3(z_pos)、6(z_vel)；列索引：3(z_pos)、6(z_vel)
B_z = B([3, 6], 3);       % 行索引同上；列索引：3(z_acc)

% 4. 第二步：单输入子系统极点配置（用acker，参数顺序：A→B→poles）
K_x = acker(A_x, B_x, p_x);  % x方向增益（1×2）
K_y = acker(A_y, B_y, p_y);  % y方向增益（1×2）
K_z = acker(A_z, B_z, p_z);  % z方向增益（1×2）

% 5. 第三步：验证单个子系统是否稳定（关键排查步骤）
closed_x = A_x + B_x * K_x;  % x子系统闭环矩阵
closed_y = A_y + B_y * K_y;  % y子系统闭环矩阵
closed_z = A_z + B_z * K_z;  % z子系统闭环矩阵
fprintf('===== 单个子系统极点验证（应与期望一致） =====\n');
fprintf('x子系统实际极点：\n'); disp(eig(closed_x));
fprintf('y子系统实际极点：\n'); disp(eig(closed_y));
fprintf('z子系统实际极点：\n'); disp(eig(closed_z));

% 6. 第四步：组合整体反馈增益K（3×6）
K = zeros(3, 6);
K(1, [1, 4]) = K_x;  % x通道：控制x位置(1列)、x速度(4列)
K(2, [2, 5]) = K_y;  % y通道：控制y位置(2列)、y速度(5列)
K(3, [3, 6]) = K_z;  % z通道：控制z位置(3列)、z速度(6列)

% 7. 第五步：验证整体闭环系统
closed_loop = A - B * K;
actual_poles = eig(closed_loop);
actual_poles_sorted = sort(actual_poles);
p_total_sorted = sort(p_total);

% 8. 输出最终结果
fprintf('\n===== 最终反馈增益矩阵K =====\n');
disp(K);
fprintf('\n===== 期望极点（排序后） =====\n');
disp(p_total_sorted);
fprintf('===== 整体实际极点（排序后） =====\n');
disp(actual_poles_sorted);
fprintf('===== 极点模值（均<1则稳定） =====\n');
disp(abs(actual_poles_sorted));


