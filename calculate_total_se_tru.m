function [se_system, se_ucdu1, se_ucdu2] = calculate_total_se_tru(i_rbg, active_ue1, active_ue2, ...
    nof_ue, nof_ue_g1, nof_rru, nof_rru_r1, H_f_comp, noise_var_k, P_RBG_TX_W, nof_ant_per_ue, nof_ant_per_rru)
% calculate_total_se_tru: 计算分布式场景下真实的 SINR 和谱效
%
% 输入参数:
%   active_ue1, active_ue2: 当前 RBG 被调度的用户序号 
%      (由 zfs_scheduled 产生，active_ue1序号1:nof_ue_g1, active_ue2序号nof_ue_g1+1:nof_ue)
%   H_f_comp: 完整信道矩阵 [ant_ue x ue x ant_rru x rru x nof_rbg]
%   noise_var_zk_rbg: 当前 RBG 的噪声功率向量 [1 x nof_ue]
%   p: 每个 RRU 的最大功率

    nof_u1_scheduled = size(active_ue1,2);  % ucdu1选择的用户数
    nof_u2_scheduled = size(active_ue2,2);
    sigtru = zeros(1, nof_u1_scheduled+nof_u2_scheduled);        % 真实有效
    errtru = zeros(1, nof_u1_scheduled+nof_u2_scheduled);        % 真实干扰
    c_2_g1Tr1_true = 0;     % 真实归一化系数
    c_2_g2Tr2_true = 0;

    %% 提取当前子带上的真实有效/干扰信道
    % 得到每个ucdu的有效信号矩阵和干扰信号矩阵
    % 并合并矩阵为(ant_ue x ue)K x (ant_rru x rru)LM
    H_temp = H_f_comp(:, :, :, :, i_rbg);                   
    H_temp_g1Tr1 = H_temp(:, active_ue1, :, 1:nof_rru_r1);    
    H_temp_g1Tr1 = reshape(H_temp_g1Tr1, [nof_ant_per_ue * nof_u1_scheduled, nof_ant_per_rru * nof_rru_r1]);
    H_temp_g1Tr2 = H_temp(:, active_ue1, :, (nof_rru_r1+1):nof_rru);    
    H_temp_g1Tr2 = reshape(H_temp_g1Tr2, [nof_ant_per_ue * nof_u1_scheduled, nof_ant_per_rru * nof_rru_r1]);
    H_temp_g2Tr1 = H_temp(:, active_ue2, :, 1:nof_rru_r1);
    H_temp_g2Tr1 = reshape(H_temp_g2Tr1, [nof_ant_per_ue * nof_u2_scheduled, nof_ant_per_rru * nof_rru_r1]);
    H_temp_g2Tr2 = H_temp(:, active_ue2, :, (nof_rru_r1+1):nof_rru);
    H_temp_g2Tr2 = reshape(H_temp_g2Tr2, [nof_ant_per_ue * nof_u2_scheduled, nof_ant_per_rru * nof_rru_r1]);
    
    %% 真实预编码矩阵、归一化系数计算
    % 计算不含c^2的预编码矩阵W（用有效信号矩阵计算）%LM x K
    W_g1Tr1 = H_temp_g1Tr1' * inv(H_temp_g1Tr1 * H_temp_g1Tr1'); 
    W_g2Tr2 = H_temp_g2Tr2' * inv(H_temp_g2Tr2 * H_temp_g2Tr2'); 
    
    % 计算归一化系数c^2及包含c的预编码矩阵
    c_2_g1Tr1_l = zeros(nof_rru_r1,1);
    c_2_g2Tr2_l = zeros(nof_rru_r1,1);
    for i_rru = 1 : nof_rru_r1
        W_temp1 = W_g1Tr1((i_rru-1)*nof_ant_per_rru+1 : i_rru*nof_ant_per_rru , :);  %取出第l个RRU对应的预编码矩阵 M x K
        tra_W_temp1 = trace(W_temp1'*W_temp1);   %求迹
        c_2_g1Tr1_l(i_rru) = P_RBG_TX_W/ tra_W_temp1;    %求出所有RRU的归一化系数
        W_temp2 = W_g2Tr2((i_rru-1)*nof_ant_per_rru+1 : i_rru*nof_ant_per_rru , :);  %取出第l个RRU对应的预编码矩阵 M x K
        tra_W_temp2 = trace(W_temp2'*W_temp2);   %求迹
        c_2_g2Tr2_l(i_rru) = P_RBG_TX_W/ tra_W_temp2;    %求出所有RRU的归一化系数
    end
    c_2_g1Tr1_true= min(c_2_g1Tr1_l);
    c_2_g2Tr2_true = min(c_2_g2Tr2_l);
    W_g1Tr1_true = W_g1Tr1* sqrt(c_2_g1Tr1_true);
    W_g2Tr2_true = W_g2Tr2* sqrt(c_2_g2Tr2_true);

    %% 真实干扰信号
    % 计算干扰信号(组1的用户k被组2所有rru干扰)
    for i_ue = 1:nof_u1_scheduled
        signal_Intf_g1Tr2 = H_temp_g1Tr2(i_ue,:)* W_g2Tr2_true; 
        errtru(1, i_ue) = norm(signal_Intf_g1Tr2)^2;  % 二范数平方得到功率
    end
    % 组2的用户k被组1所有rru干扰
    for i_ue = 1:nof_u2_scheduled
        signal_Intf_g2Tr1 = H_temp_g2Tr1(i_ue,:)* W_g1Tr1_true; 
        errtru(1, i_ue+nof_u1_scheduled) = norm(signal_Intf_g2Tr1)^2;
    end

    %% 真实有效信号
    sigtru(1,1:nof_u1_scheduled) = ones(1,nof_u1_scheduled) * c_2_g1Tr1_true;
    sigtru(1,(nof_u1_scheduled+1):(nof_u1_scheduled+nof_u2_scheduled)) = ones(1,nof_u2_scheduled) * c_2_g2Tr2_true;
    
    %% 真实SINR
    sinr_tru = zeros(1, nof_u1_scheduled+nof_u2_scheduled);

    % 选出被调度用户的噪声
    noise = noise_var_k([active_ue1,active_ue2]);
    sinr_tru = sigtru./ (noise + errtru);

    %% 和谱效计算
    se_true = log2(1+sinr_tru);
    se_ucdu1 = sum(se_true(1:nof_u1_scheduled));
    se_ucdu2 = sum(se_true(nof_u1_scheduled+1:nof_u1_scheduled+nof_u2_scheduled));
    se_system = se_ucdu1+se_ucdu2;


end