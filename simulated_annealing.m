function [rbg_ue_map_lss_ann1, rbg_ue_map_lss_ann2, sse_max] = simulated_annealing( ...
    H_freq_ls,noise_var_zk,P_RBG_TX_W,nof_ant_per_rru,nof_max_ue_per_rbg, ...
    nof_ue, nof_ue_g1, nof_rru, nof_rru_r1, nof_rbg, max_iter, initial_temp, cooling_rate)

    % 初始化结果
    rbg_ue_map_lss_ann1 = cell(nof_rbg, 1);
    rbg_ue_map_lss_ann2 = cell(nof_rbg, 1);
    sse_max = 0;
    
    % 每一个rbg解耦
    for i_rbg = 1 : nof_rbg
        % 初始化当前rbg的调度结果
        rbg_ue_map_currRBG_ucdu1 = cell(1,1);
        rbg_ue_map_currRBG_ucdu2 = cell(1,1);
        sse_currRBG_max = 0;

        % 初始化温度
        temp = initial_temp;

        for iter = 1:max_iter % 模拟退火

            % 随机当前rbg上的解[从候选用户中随机选择nof_max_ue_per_rbg个用户]
            active_ue_1 = randperm(nof_ue_g1, nof_max_ue_per_rbg);
            active_ue_2 = randperm(nof_ue_g1, nof_max_ue_per_rbg)+nof_ue_g1;

            % 计算ucdu1、ucdu2的近似SINR，计算当前rbg上的近似和谱效
            [sinr_1, sinr_2, ~, ~, ~, ~] = calculate_sinr_app(i_rbg, active_ue_1, active_ue_2, ...
                nof_ue, nof_ue_g1, nof_rru, nof_rru_r1, H_freq_ls, noise_var_zk(i_rbg,:), P_RBG_TX_W, nof_ant_per_rru);
            sse_current = sum(log2(1+[sinr_1(active_ue_1),sinr_2(active_ue_2-nof_ue_g1)]));
    
            % 保存最优的近似和谱效和调度矩阵
            if(sse_current > sse_currRBG_max)
                sse_currRBG_max = sse_current;
                rbg_ue_map_currRBG_ucdu1 = active_ue_1;
                rbg_ue_map_currRBG_ucdu2 = active_ue_2;
            end

            % 降温
            temp = temp * cooling_rate;
        end

        % 保存当前rbg的调度结果
        rbg_ue_map_lss_ann1{i_rbg} = rbg_ue_map_currRBG_ucdu1;
        rbg_ue_map_lss_ann2{i_rbg} = rbg_ue_map_currRBG_ucdu2;
        sse_max = sse_max + sse_currRBG_max;

    end

end

