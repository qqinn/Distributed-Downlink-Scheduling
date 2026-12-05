function [candidate_ues_1, candidate_ues_2, sse_max] = centralized_zfs_chooseMax(i_rbg, H_freq_ls, ...
            nof_ue, nof_ue_g1, nof_rru, nof_rru_r1, noise_var_k, M, p, nof_max_ue_per_rbg)

    % 初始化结果
    candidate_ues_1 = [];
    candidate_ues_2 = [];
    sse_max = 0;
    sse_max_1 = 0;
    sse_max_2 = 0;

    % 候选用户
    candidate_ues_ucdu1 = 1:nof_ue_g1;
    candidate_ues_ucdu2 = (nof_ue_g1+1):nof_ue;

    while (size(candidate_ues_1,2)<nof_max_ue_per_rbg || size(candidate_ues_2,2)<nof_max_ue_per_rbg)
        % == 选择ucdu1效果最好的用户 ==================
        best_ue_to_add1 = -1;
        best_sse_this_round1 = -100;
        % 尝试将每一个候选用户加入当前集合
        for idx = 1:length(candidate_ues_ucdu1)
            ue_under_test_ucdu1 = candidate_ues_ucdu1(idx);  % 当前加入的用户
            test_set_ucdu1 = [candidate_ues_1, ue_under_test_ucdu1];

            % 计算当前方案下的系统近似和谱效
            if size(candidate_ues_2) == 0
                % 选择ucdu1中snr最大的用户
                snr_1 = calculate_snr_app(i_rbg, test_set_ucdu1, 1, nof_ue_g1, 1, nof_rru_r1, H_freq_ls, noise_var_k, p, M);
                sse_test = sum(log2(1+snr_1(test_set_ucdu1)));
            else   
                [sinr_1, sinr_2, ~, ~, ~, ~] = calculate_sinr_app(i_rbg, test_set_ucdu1, candidate_ues_2, ...
                        nof_ue, nof_ue_g1, nof_rru, nof_rru_r1, H_freq_ls, noise_var_k, p, M);
                sse_test = sum(log2(1+sinr_1(test_set_ucdu1)))+sum(log2(1+sinr_2(candidate_ues_2-nof_ue_g1)));
            end

            % 3. 记录本轮最优
            if sse_test > best_sse_this_round1
                best_sse_this_round1 = sse_test;
                best_ue_to_add1 = ue_under_test_ucdu1;
                best_ue_idx_in_candidates1 = idx;
            end
        end

        % == 选择ucdu2效果最好的用户 ==================
        best_ue_to_add2 = -1;
        best_sse_this_round2 = -100;
        % 尝试将每一个候选用户加入当前集合
        for idx = 1:length(candidate_ues_ucdu2)
            ue_under_test_ucdu2 = candidate_ues_ucdu2(idx);  % 当前加入的用户
            test_set_ucdu2 = [candidate_ues_2, ue_under_test_ucdu2];

            % 计算当前方案下的系统近似和谱效 
            if size(candidate_ues_1) == 0
                % 选择ucdu2中snr最大的用户
                snr_2 = calculate_snr_app(i_rbg, test_set_ucdu2, nof_ue_g1+1, nof_ue, nof_rru_r1+1, nof_rru, H_freq_ls, noise_var_k, p, M);
                sse_test = sum(log2(1+snr_2(test_set_ucdu2-nof_ue_g1)));
            else
                [sinr_1, sinr_2, ~, ~, ~, ~] = calculate_sinr_app(i_rbg, candidate_ues_1, test_set_ucdu2, ...
                    nof_ue, nof_ue_g1, nof_rru, nof_rru_r1, H_freq_ls, noise_var_k, p, M);
                sse_test = sum(log2(1+sinr_1(candidate_ues_1)))+sum(log2(1+sinr_2(test_set_ucdu2-nof_ue_g1)));
            end

            % 3. 记录本轮最优
            if sse_test > best_sse_this_round2
                best_sse_this_round2 = sse_test;
                best_ue_to_add2 = ue_under_test_ucdu2;
                best_ue_idx_in_candidates2 = idx;
            end
        end
        
        % == 如果当前和谱效没有超过历史和谱效，就退出 ==================
        if (best_sse_this_round1 < sse_max && best_sse_this_round2 < sse_max )
            break;
        end


        % == 选择对系统最有益的用户 ==================

        if (size(candidate_ues_1,2)<nof_max_ue_per_rbg && size(candidate_ues_2,2)<nof_max_ue_per_rbg)
            % 两个ucdu都可以加入用户
            if  best_sse_this_round1 >= best_sse_this_round2 && best_sse_this_round1 > sse_max
                candidate_ues_1 = [candidate_ues_1, best_ue_to_add1];
                % 从候选名单中移除已选用户
                candidate_ues_ucdu1(best_ue_idx_in_candidates1) = [];
                sse_max = best_sse_this_round1;
            elseif best_sse_this_round1 < best_sse_this_round2 && best_sse_this_round2 > sse_max
                candidate_ues_2 = [candidate_ues_2, best_ue_to_add2];
                % 从候选名单中移除已选用户
                candidate_ues_ucdu2(best_ue_idx_in_candidates2) = [];
                sse_max = best_sse_this_round2;
            end

        elseif size(candidate_ues_1,2)<nof_max_ue_per_rbg
            % 只加入ucdu1
            candidate_ues_1 = [candidate_ues_1, best_ue_to_add1];
            % 从候选名单中移除已选用户
            candidate_ues_ucdu1(best_ue_idx_in_candidates1) = [];
            sse_max = best_sse_this_round1;
        elseif size(candidate_ues_2,2)<nof_max_ue_per_rbg
            % 只加入ucdu2
            candidate_ues_2 = [candidate_ues_2, best_ue_to_add2];
            % 从候选名单中移除已选用户
            candidate_ues_ucdu2(best_ue_idx_in_candidates2) = [];
            sse_max = best_sse_this_round2;
        end

    end


end