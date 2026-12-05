function [max_sum_se, scheduled_map] = zfs_scheduled(beta_tilde, sigma, M, p, nof_max_ue_per_rbg)
% 基于大尺度系数的ZFS贪婪调度(已在RBG上解耦)
%
% 输入参数:
%   beta_tilde : [L x K] 矩阵，c^2公式右侧简化后的大尺度系数 \tilde{\beta}_{l,k}
%   sigma   : [1 x K] 向量，每个用户的噪声功率 (对应 sigma_k^2)
%   M          : 标量，每个RRU的天线数
%   p          : 标量，每个RRU的最大发射功率
%   nof_max_ue_per_rbg : 标量，每个RBG最大调度用户数
%
% 输出参数:
%   max_sum_se      : 最终达到的最大系统和谱效
%   scheduled_map : 最终选中的用户序号集合


    nof_ue = size(beta_tilde,2);
    nof_rru = size(beta_tilde,3);
    beta_tilde = reshape(beta_tilde,[nof_ue, nof_rru]);
    scheduled_map = [];
    current_sum_se = 0;

    % 候选用户集合（初始为所有用户）
    candidate_ues = 1:nof_ue;
    
    for i = 1:nof_max_ue_per_rbg  % Kmax个萝卜坑逐个填上
        best_ue_to_add = -1;
        best_se_this_round = -1;
        
        % 尝试将每一个候选用户加入当前集合
        for idx = 1:length(candidate_ues)
            ue_under_test = candidate_ues(idx);  % 当前加入的用户
            test_set = [scheduled_map, ue_under_test];
            
            % 1. 计算当前集合下的 c^2
            % 根据公式：c^2 = M * min_{l \in L} ( p / sum_{k \in S} beta_tilde_{l,k} )
            % 计算每个 RRU 上的分母部分
            sum_beta_per_rru = sum(beta_tilde(test_set,:),1); % [1 x L]
            
            % 计算每个RRU限制下的比值，取最小值
            c_sq = M * min(p ./ sum_beta_per_rru);
            
            % 2. 计算 SNR 和 和谱效
            % SNR_k = c^2 / sigma_k^2
            snrs = c_sq ./ sigma(test_set);
            se_list = log2(1 + snrs);
            test_sum_se = sum(se_list);
            
            % 3. 记录本轮最优
            if test_sum_se > best_se_this_round
                best_se_this_round = test_sum_se;
                best_ue_to_add = ue_under_test;
                best_ue_idx_in_candidates = idx;
            end
        end
        
        % 判断是否继续加入用户
        % 贪婪准则：只有当加入新用户后和谱效确实提升时才加入
        if best_se_this_round > current_sum_se
            current_sum_se = best_se_this_round;
            scheduled_map = [scheduled_map, best_ue_to_add];
            % 从候选名单中移除已选用户
            candidate_ues(best_ue_idx_in_candidates) = [];
        else
            % 如果加入新用户导致谱效下降，则停止循环
            break;
        end
        
    end
    
    max_sum_se = current_sum_se;

end