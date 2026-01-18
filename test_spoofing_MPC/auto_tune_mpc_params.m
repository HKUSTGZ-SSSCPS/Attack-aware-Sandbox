function [Ao, F_opt, Q1, Q2, params] = auto_tune_mpc_params(x_hat_MPC, x_bar, x, Me, alpha_list, d_list, params)
    
max_trials = 5;
    success = false;
    original_params = params;

    for trial = 1:max_trials
        try
            [Ao, F_opt, Q1, Q2] = robust_mpc_controller(x_hat_MPC, x_bar, x, Me, alpha_list, d_list, params);
            success = true;
            disp(['MPC solved successfully at trial ', num2str(trial)]);
            break;
        catch ME
            warning(['MPC infeasible at trial ', num2str(trial), ': ', ME.message]);

            % 调参策略：逐步放松约束
            if trial == 1
                params.psi_bar = params.psi_bar * 2;
            elseif trial == 2
                params.rho = params.rho / 10;
            elseif trial == 3
                params.u_bar = params.u_bar * 2;
            elseif trial == 4
                params.rho = 0.001;
                params.psi_bar = 50;
                params.u_bar = 5;
            end
        end
    end

    if ~success
        error('MPC still infeasible after all tuning attempts. Try checking initial x_hat or Me.');
    end
end
