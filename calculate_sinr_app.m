function [sinr_1, sinr_2, err2To1, err1To2, c_2_g1Tr1_app, c_2_g2Tr2_app] = calculate_sinr_app(i_rbg, active_ue1, active_ue2, ...
    nof_ue, nof_ue_g1, nof_rru, nof_rru_r1, H_freq_ls, noise_var_k, P_RBG_TX_W, M)
% calculate_sinr_app: 基于大尺度系数计算包含组间干扰的近似 SINR
%
% 输入参数:
%   active_ue1, active_ue2 : [1 x nof_max_ue] 包含当前调度的用户序号
%   H_freq_ls : 大尺度系数矩阵 [nof_rbg x nof_ue x nof_rru]
%   noise_var_zk_rbg : 当前RBG的噪声方差 [1 x nof_ue]
%   M : RRU天线数

    nof_u1_scheduled = size(active_ue1,2);  % ucdu1选择的用户数
    nof_u2_scheduled = size(active_ue2,2);
    errapp = zeros(1, nof_ue);   % 每个用户收到的干扰
    sigapp = zeros(1, nof_ue);              % 近似有效
    sinr_app = zeros(1, nof_ue);      % 近似sinr

    % 得到各组RRU和UE之间的大尺度系数矩阵
    H_ls_temp = squeeze(H_freq_ls(i_rbg, :, :));
    H_temp_g1Tr1 = H_ls_temp(active_ue1, 1:nof_rru_r1); 
    H_temp_g2Tr2 = H_ls_temp(active_ue2, (nof_rru_r1+1):nof_rru);

    % 干扰信道的 近似矩阵
    H_temp_g1Tr2 = H_ls_temp(1:nof_ue_g1, (nof_rru_r1+1):nof_rru); 
    H_temp_g2Tr1 = H_ls_temp((nof_ue_g1+1):nof_ue, 1:nof_rru_r1); 
    
    % 计算大尺归一化系数 beta/(sum beta)^2
    beta_g1Tr1 = zeros(nof_u1_scheduled, nof_rru_r1);
    beta_g2Tr2 = zeros(nof_u2_scheduled, nof_rru_r1);
    for i_ue = 1 : nof_u1_scheduled
        for i_rru = 1 : nof_rru_r1
            beta_g1Tr1(i_ue, i_rru) = H_temp_g1Tr1(i_ue, i_rru)/ (sum(H_temp_g1Tr1(i_ue,:)).^2);
        end
    end
    for i_ue = 1 : nof_u2_scheduled
        for i_rru = 1 : nof_rru_r1
            beta_g2Tr2(i_ue, i_rru) = H_temp_g2Tr2(i_ue, i_rru)/ (sum(H_temp_g2Tr2(i_ue,:)).^2);
        end
    end

    % 计算近似归一化系数c^2
    c_2_g1Tr1_app = M* min(P_RBG_TX_W./sum(beta_g1Tr1,1));
    c_2_g2Tr2_app = M* min(P_RBG_TX_W./sum(beta_g2Tr2,1));
    
    % 干扰计算(组1的用户k被组2所有rru干扰)
    for i_ue = 1:nof_ue_g1
        temp1 = H_temp_g2Tr2* H_temp_g1Tr2(i_ue,:)'; %K*1
        temp2 = M.* (sum(H_temp_g2Tr2,2).^2); %K*1
        errapp(1, i_ue) = c_2_g2Tr2_app* sum(temp1./temp2);
    end
    % 组2的用户k被组1所有rru干扰
    for i_ue = 1:nof_ue_g1
        temp1 = H_temp_g1Tr1* H_temp_g2Tr1(i_ue,:)'; %K*1
        temp2 = M.* (sum(H_temp_g1Tr1,2).^2); %K*1
        errapp(1, i_ue+nof_ue_g1) = c_2_g1Tr1_app* sum(temp1./temp2);
    end

    % 有效信号
    sigapp(1,1:nof_ue_g1) = ones(1,nof_ue_g1) * c_2_g1Tr1_app;
    sigapp(1,(nof_ue_g1+1):nof_ue) = ones(1,nof_ue_g1) * c_2_g2Tr2_app;

    % sinr
    sinr_app = sigapp./ (noise_var_k + errapp);
    sinr_1 = sinr_app(1:nof_ue_g1);
    sinr_2 = sinr_app((nof_ue_g1+1):nof_ue);
    err2To1 = errapp(1:nof_ue_g1);
    err1To2 = errapp((nof_ue_g1+1):nof_ue);

end