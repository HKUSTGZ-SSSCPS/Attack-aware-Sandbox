function [u_opt,ok] = robust_mpc(time, x_I, x_bar_list, A, B, MPC , n_x, n_u,a)

Q = diag([5,5,5,5,5,5]); % 状态惩罚权重（位置惩罚>速度）
R = diag([0,0,0]);          % 输入惩罚权重
U = [1;1;];         % 控制量上界（文档公式19，需设定）
U_change = [0.2;0.2;0.2];  % 控制量每次变化的上界
N=2;

    %inputs:
        % time          当前time instant
        % x_I           当前的系统状态 NED坐标
        % x_hat_a       当前攻击者认为的系统状态。 NED坐标
        % T_delta_ned   检测器2的ECEF的阈值，转化为NED坐标
        % Kc            攻击者使用的控制器增益
        % x_bar_list    预期轨迹
        % C，D          攻击者使用的系统矩阵
        % MPC           参数，包括k_exp, N, cost函数权重Q, R, 控制输入限制U

    u = sdpvar(n_u, N); % 控制输入
    x_I_pred_ned = sdpvar(n_x, N+1); % 防御者预测状态
    

    % 目标函数（min_u max_Δx^a J，文档式MPC1）
    J = 0;
    for i = 1:N
        J = J + (x_I_pred_ned(:,i)-x_bar_list(:,time-1+i))'*Q *(x_I_pred_ned(:,i)- ...
            x_bar_list(:,i)) + u(:,i)'* R *u(:,i);
    end

    % 约束构建
    constraints = [];
    % 初始状态约束
    constraints = constraints+(x_I_pred_ned(:,1) == x_I);

    % 防御者状态更新（文档式18）
    for i = 1:N
        constraints = constraints+  (x_I_pred_ned(:,i+1) == A*x_I_pred_ned(:,i) + B*u(:,i));
        % 输入约束（文档式20）
        for r = 1:n_u
            constraints =constraints + (abs(u(r,i)) <=U(r));
            constraints =constraints  + (abs(u(r,i) -  a(r)) <= U_change(r));   %变化范围。  %MPC.U_change = [1;1;1];
        end
        %第一列是x<50, 第二列是 不往回走
        constraints =constraints + (abs(x_I_pred_ned(4,i)) <=0.05);
        constraints =constraints + (abs(x_I_pred_ned(5,i)) >=0);
        % if i>1
        %     constraints =constraints + (abs(x_I_pred_ned(4,i)-x_I_pred_ned(4,i-1)) <=0.01);
        % end
        constraints =constraints + (abs(x_I_pred_ned(1,i)) <=10);
        constraints =constraints + (x_I_pred_ned(2,i) >=110);
        %constraints =constraints + (abs(x_I_pred_ned(1,6)) <=0.05);

    end


    % 求解鲁棒优化
    ops = sdpsettings('solver','mosek','verbose',1);  %mosek
    result = optimize(constraints, J, ops);
    
    ok=0;
    % 新增：判断问题类型（infeasible/unbounded/成功）
    if result.problem == 0
        disp('求解成功（问题可行且有界）')
        u_opt = value(u(:,1));
        ok=1;

    elseif result.problem == 1
        disp('优化问题：INFEASIBLE（不可行），约束条件冲突')
        disp('求解器详细信息：');
        disp(result.info);  % 输出具体冲突相关信息
        u_opt = zeros(3,1); % 延用上一次控制量

    elseif result.problem == 3
        disp('优化问题：UNBOUNDED（无界），目标函数可无限优化')
        disp('求解器详细信息：');
        disp(result.info);  % 输出无界相关诊断
        u_opt = zeros(3,1);  % 延用上一次控制量

    else
        disp(['求解异常，问题编码：', num2str(result.problem)])
        disp('求解器详细信息：');
        disp(result.info);
        u_opt = zeros(3,1);

    end
    
    disp("u_opt");
    disp(u_opt);

end