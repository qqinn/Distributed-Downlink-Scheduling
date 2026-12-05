function [total_se_tru, total_se_1_tru, total_se_2_tru] = calculate_total_se_tru(rbg, selected_ue1, selected_ue2, ...
    nof_ue, nof_ue_g1, nof_rru, nof_rru_g1, H_f_comp, noise_var, pow_tx_1, pow_tx_2, nof_ant_per_ue, nof_ant_per_rru)
    % 计算给定用户选择下的系统和谱效
        errtru_1 = zeros(length(selected_ue1),1);
        noitru_1 = zeros(length(selected_ue1),1);
        errtru_2 = zeros(length(selected_ue2),1);
        noitru_2 = zeros(length(selected_ue2),1);
        noise_var_1 = noise_var(rbg, 1:nof_rru_g1);
        noise_var_2 = noise_var(rbg, nof_rru_g1+1:end);


        % re-arrange channel matrix: (ant_ue x ue) x (ant_rru x rru)
        H_temp = H_f_comp(:, :, :, :, rbg);
        H_temp = reshape(H_temp, [nof_ant_per_ue * nof_ue , nof_ant_per_rru * nof_rru]);
        H_temp_g1 = H_temp(1:nof_ue_g1, 1:nof_rru_g1 * nof_ant_per_rru).';
        H_temp_g2 = H_temp((nof_ue_g1+1):end, 1:nof_rru_g1 * nof_ant_per_rru).';
        H_temp_g3 = H_temp(1:nof_ue_g1, nof_rru_g1 * nof_ant_per_rru + 1:end).';
        H_temp_g4 = H_temp((nof_ue_g1+1):end, nof_rru_g1 * nof_ant_per_rru + 1:end).';
        
        % UCDU1用户
        % 干扰
        errtru_temp = (H_temp_g1(:, selected_ue1)' * (diag(repelem(noise_var_1, nof_ant_per_rru))\H_temp_g1(:, selected_ue1)))...
                       \ H_temp_g1(:, selected_ue1)' * (diag(repelem(noise_var_1, nof_ant_per_rru))\H_temp_g2(:, selected_ue2))...
                       * diag(pow_tx_2(selected_ue2))...
                       * H_temp_g2(:, selected_ue2)' * (diag(repelem(noise_var_1, nof_ant_per_rru))'\H_temp_g1(:, selected_ue1))...
                       / (H_temp_g1(:, selected_ue1)' * (diag(repelem(noise_var_1, nof_ant_per_rru))'\H_temp_g1(:, selected_ue1)));

        for k = 1:length(selected_ue1)
            errtru_1(k, 1) = real(errtru_temp(k,k));
        end
        
        % 噪声
        noitru_temp = inv(H_temp_g1(:, selected_ue1)' * (diag(repelem(noise_var_1, nof_ant_per_rru))\ H_temp_g1(:, selected_ue1)));  

        for k = 1:length(selected_ue1)
            noitru_1(k, 1) = real(noitru_temp(k,k));
        end

        % UCDU1用户和谱效
        total_se_1_tru = sum(log2(1 + pow_tx_1(selected_ue1)./(errtru_1 + noitru_1)));


        % UCDU2用户
        % 干扰
        errtru_temp = (H_temp_g4(:, selected_ue2)' * (diag(repelem(noise_var_2, nof_ant_per_rru))\H_temp_g4(:, selected_ue2)))...
                       \ H_temp_g4(:, selected_ue2)' * (diag(repelem(noise_var_2, nof_ant_per_rru))\H_temp_g3(:, selected_ue1))...
                       * diag(pow_tx_1(selected_ue1))...
                       * H_temp_g3(:, selected_ue1)' * (diag(repelem(noise_var_2, nof_ant_per_rru))'\H_temp_g4(:, selected_ue2))...
                       / (H_temp_g4(:, selected_ue2)' * (diag(repelem(noise_var_2, nof_ant_per_rru))'\H_temp_g4(:, selected_ue2)));

        for k = 1:length(selected_ue2)
            errtru_2(k, 1) = real(errtru_temp(k,k));
        end
        
        % 噪声
        noitru_temp = inv(H_temp_g4(:, selected_ue2)' * (diag(repelem(noise_var_2, nof_ant_per_rru))\ H_temp_g4(:, selected_ue2)));  

        for k = 1:length(selected_ue2)
            noitru_2(k, 1) = real(noitru_temp(k,k));
        end

        % UCDU2用户和谱效
        total_se_2_tru = sum(log2(1 + pow_tx_2(selected_ue2)./(errtru_2 + noitru_2)));


        % 系统和谱效
        total_se_tru = total_se_1_tru + total_se_2_tru;


end