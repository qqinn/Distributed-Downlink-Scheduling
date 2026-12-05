function [sum_se, selected_ue_indices] = random_scheule(beta_tilde, sigma_sq, M, p, nof_max_ue_per_rbg)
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
    selected_ue_indices = [];

    % 1. 确定实际调度的用户数
    % 如果总用户数少于最大限制，则全选；否则随机抽选 nof_max_ue_per_rbg 个
    num_to_schedule = min(nof_ue, nof_max_ue_per_rbg);
    
    % 2. 随机生成不重复的用户序号
    selected_ue_indices = randperm(nof_ue, num_to_schedule);
    % selected_ue_indices = paired_ue_temp_1;
    
    % 3. 计算 c^2
    % 公式：c^2 = M * min_{l \in L} ( p / sum_{k \in S} beta_tilde_{l,k} )
    sum_beta_per_rru = sum(beta_tilde(selected_ue_indices,:), 1);
    
    % 规避分母为0
    sum_beta_per_rru(sum_beta_per_rru == 0) = inf;
    
    c_sq = M * min(p ./ sum_beta_per_rru);
    
    % 4. 计算 SNR 和 和谱效
    snrs = c_sq ./ sigma_sq(selected_ue_indices);
    se_list = log2(1 + snrs);
    sum_se = sum(se_list);

end