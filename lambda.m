function [lambda_1_to_2, lambda_2_to_1] = lambda(nof_rbg, nof_ue, nof_ue_g1, nof_rru, nof_rru_r1, M,...
                                                 H_freq_ls, rbg_ue_map_dstb_1, rbg_ue_map_dstb_2,...
                                                 sinr_pwzf_approx_1_current, sinr_pwzf_approx_2_current,...
                                                 P_RBG_TX_W, noise_var_zk)
% lambda: 计算博弈模型中的惩罚因子 (Taxing coefficients)
% 维度: nof_rbg x nof_ue_g1 (对应每个UCDU服务的用户)

    lambda_2_to_1 = zeros(nof_rbg, nof_ue_g1);      % ucdu2 对 ucdu1 的所有用户的惩罚系数
    lambda_1_to_2 = zeros(nof_rbg, nof_ue_g1);      % ucdu1 对 ucdu2 的所有用户的惩罚系数
    
    ln2 = log(2);

    for i_rbg = 1 : nof_rbg
        % 1. 提取大尺度信息
        H_ls_temp = squeeze(H_freq_ls(i_rbg, :, :));
        
        % 2. 提取当前被调度的用户序号
        ue1_active = rbg_ue_map_dstb_1(i_rbg, :);       % UCDU1 选中的用户 (1~32中的序号)
        ue2_active = rbg_ue_map_dstb_2(i_rbg, :);       % UCDU2 选中的用户 (33~64中的序号)      

        % 获取当前所有活跃用户的干扰功率（复用之前的近似计算逻辑）
        [err_2_to_1, err_1_to_2] = get_approx_interference(i_rbg, ue1_active, ue2_active, nof_rru_r1, nof_rru, H_freq_ls, P_RBG_TX_W, M, nof_ue, nof_ue_g1);

        % 计算lambda_a_to_b = (1/ln2)*(sinr_b)/((1+sinr_b)(N_b+I_aTb))
        % --- 计算 lambda_2_to_1 ---
        for p = 1:nof_ue_g1

            sinr_val = sinr_pwzf_approx_1_current(i_rbg, p);  % 取出该用户的sinr
            noise_plus_intf = noise_var_zk(i_rbg, p) + err_2_to_1(p);
            
            % lambda = SINR / (ln2 * (1+SINR) * (N+I))
            lambda_2_to_1(i_rbg, p) = sinr_val / (ln2 * (1 + sinr_val) * (noise_plus_intf));
        end

        % --- 计算 lambda_1_to_2 ---
        for p = 1:nof_ue_g1

            sinr_val = sinr_pwzf_approx_2_current(i_rbg, p);
            noise_plus_intf = noise_var_zk(i_rbg, p+nof_ue_g1) + err_1_to_2(p);
            
            lambda_1_to_2(i_rbg, p) = sinr_val / (ln2 * (1 + sinr_val) * (noise_plus_intf));
        end
    end

end
