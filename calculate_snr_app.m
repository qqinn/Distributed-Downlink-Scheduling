function [snr_app] = calculate_snr_app(i_rbg, active_ue, nof_ue_start, nof_ue_end, nof_rru_start, ...
    nof_rru_end, H_freq_ls, noise_var_k, p, M)
% calculate_sinr_app: 基于大尺度系数计算包含组间干扰的近似 SINR
%
% 计算当前snr

    nof_u1_scheduled = size(active_ue,2);  % ucdu选择的用户数
    nof_ue = size(nof_ue_start:nof_ue_end,2);
    nof_rru = size(nof_rru_start:nof_rru_end,2);
    sigapp = zeros(1, nof_ue);              % 近似有效
    snr_app = zeros(1, nof_ue);             % 近似sinr

    % 得到各组RRU和UE之间的大尺度系数矩阵
    H_ls_temp = squeeze(H_freq_ls(i_rbg, :, :));
    H_temp_g1Tr1 = H_ls_temp(active_ue, nof_rru_start:nof_rru_end); 
    
    % 计算大尺归一化系数 beta/(sum beta)^2
    beta_g1Tr1 = zeros(nof_u1_scheduled, nof_rru);

    for i_ue = 1 : nof_u1_scheduled
        for i_rru = 1 : nof_rru
            beta_g1Tr1(i_ue, i_rru) = H_temp_g1Tr1(i_ue, i_rru)/ (sum(H_temp_g1Tr1(i_ue,:)).^2);
        end
    end

    % 计算近似归一化系数c^2
    c_2_g1Tr1_app = M* min(p./sum(beta_g1Tr1,1));
    
    % 有效信号
    sigapp(1,1:nof_ue) = ones(1,nof_ue) * c_2_g1Tr1_app;

    % sinr
    snr_app = sigapp./ noise_var_k(nof_ue_start:nof_ue_end);

end