function [candidate_ues_1, candidate_ues_2, sse_inturns] = centralized_zfs_in_turn(i_rbg, H_freq_ls, ...
            nof_ue, nof_ue_g1, nof_rru, nof_rru_r1, noise_var_k, M, p, nof_max_ue_per_rbg)

    % 初始化结果
    candidate_ues_1 = [];
    candidate_ues_2 = [];
    sse_inturns_1 = 0;
    sse_inturns_2 = 0;

    % 候选用户
    candidate_ues_ucdu1 = 1:nof_ue_g1;
    candidate_ues_ucdu2 = (nof_ue_g1+1):nof_ue;

    % ucdu1和ucdu2轮流加入用户
    for i_choosed_ue = 1:nof_max_ue_per_rbg
        % candidate_ues_1
        % sse_inturns_1
        % candidate_ues_2
        % sse_inturns_2

        % == 选择ucdu1加入的用户 ==================
        best_ue_to_add = -1;
        best_sse_this_round = -100;
        % 尝试将每一个候选用户加入当前集合
        for idx = 1:length(candidate_ues_ucdu1)
            ue_under_test_ucdu1 = candidate_ues_ucdu1(idx);  % 当前加入的用户
            test_set_ucdu1 = [candidate_ues_1, ue_under_test_ucdu1];

            % 计算当前方案下的系统近似和谱效
            if i_choosed_ue == 1
                % 选择ucdu1中snr最大的用户
                snr_1 = calculate_snr_app(i_rbg, test_set_ucdu1, 1, nof_ue_g1, 1, nof_rru_r1, H_freq_ls, noise_var_k, p, M);
                sse_test = sum(log2(1+snr_1(test_set_ucdu1)));
            else   
                [sinr_1, sinr_2, ~, ~, ~, ~] = calculate_sinr_app(i_rbg, test_set_ucdu1, candidate_ues_2, ...
                        nof_ue, nof_ue_g1, nof_rru, nof_rru_r1, H_freq_ls, noise_var_k, p, M);
                sse_test = sum(log2(1+sinr_1(test_set_ucdu1)))+sum(log2(1+sinr_2(candidate_ues_2-nof_ue_g1)));
            end

            % 3. 记录本轮最优
            if sse_test > best_sse_this_round
                best_sse_this_round = sse_test;
                best_ue_to_add = ue_under_test_ucdu1;
                best_ue_idx_in_candidates = idx;
            end
        end
        % 判断是否继续加入用户(只有当加入新用户后和谱效确实提升时才加入)
        if best_sse_this_round > sse_inturns_1
            sse_inturns_1 = best_sse_this_round;
            candidate_ues_1 = [candidate_ues_1, best_ue_to_add];
            % 从候选名单中移除已选用户
            candidate_ues_ucdu1(best_ue_idx_in_candidates) = [];
        else
            % 如果加入新用户导致谱效下降，则停止循环
            break;
        end

        % == 选择ucdu2加入的用户 ==================
        best_ue_to_add = -1;
        best_sse_this_round = -100;
        % 尝试将每一个候选用户加入当前集合
        for idx = 1:length(candidate_ues_ucdu2)
            ue_under_test_ucdu2 = candidate_ues_ucdu2(idx);  % 当前加入的用户
            test_set_ucdu2 = [candidate_ues_2, ue_under_test_ucdu2];

            % 计算当前方案下的系统近似和谱效 
            [sinr_1, sinr_2, ~, ~, ~, ~] = calculate_sinr_app(i_rbg, candidate_ues_1, test_set_ucdu2, ...
                    nof_ue, nof_ue_g1, nof_rru, nof_rru_r1, H_freq_ls, noise_var_k, p, M);
            sse_test = sum(log2(1+sinr_1(candidate_ues_1)))+sum(log2(1+sinr_2(test_set_ucdu2-nof_ue_g1)));

            % 3. 记录本轮最优
            if sse_test > best_sse_this_round
                best_sse_this_round = sse_test;
                best_ue_to_add = ue_under_test_ucdu2;
                best_ue_idx_in_candidates = idx;
            end
        end
        % 判断是否继续加入用户(只有当加入新用户后和谱效确实提升时才加入)
        if best_sse_this_round > sse_inturns_2
            sse_inturns_2 = best_sse_this_round;
            candidate_ues_2 = [candidate_ues_2, best_ue_to_add];
            % 从候选名单中移除已选用户
            candidate_ues_ucdu2(best_ue_idx_in_candidates) = [];
        else
            % 如果加入新用户导致谱效下降，则停止循环
            break;
        end

    end

     sse_inturns =  max(sse_inturns_1 , sse_inturns_2);

end