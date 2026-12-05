function [candidate_ues_1, candidate_ues_2] = zfs_max_utility(i_rbg, active_ue_1, active_ue_2, ...
                        H_freq_ls, nof_ue, nof_ue_g1, nof_rru, nof_rru_r1, p, M, nof_max_ue_per_rbg, noise_var_zk, ...
                        inertia_weight)

% zfs_max_utility: 在当前决策下，为两个ucdu用ZFS计算出新的调度决策
% 输入：
% active_ue_1, active_ue_2 当前ucdu1和ucdu2的决策

candidate_ues_1 = [];
candidate_ues_2 = [];
current_sum_utility = -100;


%% 预先计算当前c1和c2（用于验算）

% H_ls 当前rbg上的全局大尺系数矩阵 
H_ls_temp = reshape(H_freq_ls(i_rbg,:,:),[nof_ue, nof_rru]);
% 预计算全局大尺度inner归一化系数，用于计算归一化系数c
H_ls_g1Tr1 = H_ls_temp(1:nof_ue_g1, 1:nof_rru_r1);
H_ls_g2Tr2 = H_ls_temp((nof_ue_g1+1):nof_ue, (nof_rru_r1+1):nof_rru);

% 计算% 全局 %大尺归一化系数 beta/(sum beta)^2
beta_g1Tr1 = zeros(nof_ue_g1, nof_rru_r1);
beta_g2Tr2 = zeros(nof_ue_g1, nof_rru_r1);
for i_ue = 1 : nof_ue_g1
    for i_rru = 1 : nof_rru_r1
        beta_g1Tr1(i_ue, i_rru) = H_ls_g1Tr1(i_ue, i_rru)/ (sum(H_ls_g1Tr1(i_ue,:)).^2);
        beta_g2Tr2(i_ue, i_rru) = H_ls_g2Tr2(i_ue, i_rru)/ (sum(H_ls_g2Tr2(i_ue,:)).^2);
    end
end

sum_beta_g1Tr1 = beta_g1Tr1(active_ue_1,:);
sum_beta_g2Tr2 = beta_g2Tr2(active_ue_2-nof_ue_g1,:);
    

%% ========== 计算ucdu1的新决策，ucdu2决策固定 （c2不变，寻找最优的c1）===========
% 候选用户集合（初始为本ucdu的所有用户1~32）
    candidate_ues = 1:nof_ue_g1;
    
    for i = 1:nof_max_ue_per_rbg  % Kmax个萝卜坑逐个填上
        best_ue_to_add = -1;
        best_utility_this_round = -100;
        
        % 尝试将每一个候选用户加入当前集合
        for idx = 1:length(candidate_ues)
            ue_under_test = candidate_ues(idx);  % 当前加入的用户
            test_set = [candidate_ues_1, ue_under_test];
            
            %% 用于验证：计算当前策略下ucdu1的 c^2、2->1&1->2干扰（可删除）
            % % 根据公式：c^2 = M * min_{l \in L} ( p / sum_{k \in S} beta_tilde_{l,k} )
            % % 计算每个 RRU 上的分母部分
            % sum_beta = sum(beta_g1Tr1(test_set,:),1); % [1 x L]
            % % 计算每个RRU限制下的比值，取最小值
            % c_2_g1Tr1_newtry = M * min(p ./ sum_beta);
            % % 计算当前ucdu1的策略下，1->2的用户的干扰
            % [err2To1try, err1To2try] = get_approx_interference(i_rbg, test_set, active_ue_2, nof_rru_r1, nof_rru, H_freq_ls, p, M, nof_ue, nof_ue_g1);

            %% 计算当前方案下的ucdu效用函数

            % 1. 计算当前策略下ucdu1的 c^2
            % 2. 当前效用函数= ucdu1的SINR和谱效-所有1->2的用户的干扰
            % SINR
            % sinr_1 = ones(1,nof_ue_g1)*c_2_g1Tr1_new ./ (err2To1 + noise_var_zk(i_rbg, 1:nof_ue_g1));
            [sinr_1, ~, ~, err1To2, ~, c_2_g2Tr2_app] = calculate_sinr_app(i_rbg, test_set, active_ue_2, ...
                    nof_ue, nof_ue_g1, nof_rru, nof_rru_r1, H_freq_ls, noise_var_zk(i_rbg,:), p, M);
            % 和谱效
            se_test_ucdu1 = sum(log2(1+sinr_1(test_set)));
            % 对2的用户的总影响
            % 所有用户收到的有效信号s\噪声n\干扰i
            % lambda*I = 1/ln2 * s*I/(s+n+I)(n+I)
            signal_to_ues_of_ucdu2 = ones(1,nof_ue_g1)*c_2_g2Tr2_app;
            noise_of_ues_of_ucdu2 = noise_var_zk(i_rbg,nof_ue_g1+1:nof_ue);
            Inter_1_to_2 = signal_to_ues_of_ucdu2.*err1To2./((signal_to_ues_of_ucdu2+noise_of_ues_of_ucdu2+err1To2).*(noise_of_ues_of_ucdu2+err1To2));
            % 总影响(所有被调度的用户2的影响之和)
            penalty_1_to_2 = 1/log(2) * sum(Inter_1_to_2(active_ue_2-nof_ue_g1));
            % 效用函数
            test_utility = se_test_ucdu1 - inertia_weight*penalty_1_to_2;
 
            % 3. 记录本轮最优
            if test_utility > best_utility_this_round
                best_utility_this_round = test_utility;
                best_ue_to_add = ue_under_test;
                best_ue_idx_in_candidates = idx;
            end
        end
        
        % 判断是否继续加入用户
        % 贪婪准则：只有当加入新用户后和谱效确实提升时才加入
        if best_utility_this_round > current_sum_utility
            current_sum_utility = best_utility_this_round;
            candidate_ues_1 = [candidate_ues_1, best_ue_to_add];
            % 从候选名单中移除已选用户
            candidate_ues(best_ue_idx_in_candidates) = [];
        else
            % 如果加入新用户导致谱效下降，则停止循环
            break;
        end
        
    end
    % 更新历史效用
    utility_history_1(i_rbg) = current_sum_utility;

%% ========== 计算ucdu2的新决策，ucdu1决策固定 ===========
% 候选用户集合（初始为本ucdu的所有用户1~32）
    current_sum_utility = -100;
    candidate_ues = (nof_ue_g1+1):nof_ue;
    
    for i = 1:nof_max_ue_per_rbg  % Kmax个萝卜坑逐个填上
        best_ue_to_add = -1;
        best_utility_this_round = -100;
        
        % 尝试将每一个候选用户加入当前集合
        for idx = 1:length(candidate_ues)
            ue_under_test = candidate_ues(idx);  % 当前加入的用户
            test_set = [candidate_ues_2, ue_under_test];

            %% 计算当前方案下的ucdu效用函数

            % 1. 计算当前策略下ucdu2的 c^2
            % 2. 当前效用函数= ucdu2的SINR和谱效-所有2->1的用户的干扰
            % SINR
            % sinr_1 = ones(1,nof_ue_g1)*c_2_g1Tr1_new ./ (err2To1 + noise_var_zk(i_rbg, 1:nof_ue_g1));
            [~, sinr_2, err2To1, ~, c_2_g1Tr1_app, ~] = calculate_sinr_app(i_rbg, active_ue_1, test_set, ...
                    nof_ue, nof_ue_g1, nof_rru, nof_rru_r1, H_freq_ls, noise_var_zk(i_rbg,:), p, M);
            % 和谱效
            se_test_ucdu2 = sum(log2(1+sinr_2(test_set-nof_ue_g1)));
            % 对1的用户的总影响
            % 所有用户收到的有效信号s\噪声n\干扰i
            % lambda*I = 1/ln2 * s*I/(s+n+I)(n+I)
            signal_to_ues_of_ucdu1 = ones(1,nof_ue_g1)*c_2_g1Tr1_app;
            noise_of_ues_of_ucdu1 = noise_var_zk(i_rbg,1:nof_ue_g1);
            Inter_2_to_1 = signal_to_ues_of_ucdu1.*err2To1./((signal_to_ues_of_ucdu1 + noise_of_ues_of_ucdu1 + err2To1).*(noise_of_ues_of_ucdu1 + err2To1));

            % 总影响
            penalty_2_to_1 = 1/log(2) * sum(Inter_2_to_1(active_ue_1));
            % 效用函数
            test_utility = se_test_ucdu2 - inertia_weight*penalty_2_to_1;

            % 3. 记录本轮最优
            if test_utility > best_utility_this_round
                best_utility_this_round = test_utility;
                best_ue_to_add = ue_under_test;
                best_ue_idx_in_candidates = idx;
            end
        end
        
        % 判断是否继续加入用户
        % 贪婪准则：只有当加入新用户后和谱效确实提升时才加入
        if best_utility_this_round > current_sum_utility
            current_sum_utility = best_utility_this_round;
            candidate_ues_2 = [candidate_ues_2, best_ue_to_add];
            % 从候选名单中移除已选用户
            candidate_ues(best_ue_idx_in_candidates) = [];
        else
            % 如果加入新用户导致谱效下降，则停止循环
            break;
        end
        
    end
    % 更新历史效用
    utility_history_2(i_rbg) = current_sum_utility;
    max_sum_utility = current_sum_utility;

end