function [sinr_1, sinr_2] = calculate_sinr_app(rbg, selected_ue1, selected_ue2, ...
    nof_ue, nof_ue_g1, nof_rru_g1, H_freq_ls, noise_var, pow_tx_1, pow_tx_2, nof_ant_per_rru)
    % 计算给定用户选择下的系统sinr矩阵
    
    H_ls_temp = squeeze(H_freq_ls(rbg, :, :));
    H_ls_temp_g1 = H_ls_temp(1:nof_ue_g1, 1:nof_rru_g1);
    H_ls_temp_g2 = H_ls_temp(nof_ue_g1+1:end, 1:nof_rru_g1);
    H_ls_temp_g3 = H_ls_temp(1:nof_ue_g1, nof_rru_g1+1:end);
    H_ls_temp_g4 = H_ls_temp(nof_ue_g1+1:end, nof_rru_g1+1:end);
    
    
    % 计算UCDU1
    if ~isempty(selected_ue1)
        % 计算UCDU2对UCDU1的干扰
        interference_from_2 = zeros(nof_ue_g1, 1);
        for i = 1:nof_ue_g1
            if ~isempty(selected_ue2)
                temp = H_ls_temp_g1(i, :) .* H_ls_temp_g2(selected_ue2, :);  
                interference = sum(pow_tx_2(selected_ue2) .* ...
                    sum(temp ./ noise_var(rbg, 1:nof_rru_g1).^2, 2), 1);       %计算两重求和项
                interference_from_2(i) = interference;
            end
        end
        
        % 计算UCDU1用户的SINR
        sinr_1 = nof_ant_per_rru .* pow_tx_1 ./ ...
                (sum(H_ls_temp_g1 ./ noise_var(rbg, 1:nof_rru_g1), 2).^(-1) + ...
                 sum(H_ls_temp_g1 ./ noise_var(rbg, 1:nof_rru_g1), 2).^(-2) .* interference_from_2);
        
    end
    
    % 计算UCDU2
    if ~isempty(selected_ue2)
        % 计算UCDU1对UCDU2的干扰
        interference_from_1 = zeros(nof_ue-nof_ue_g1, 1);
        for i = 1:nof_ue-nof_ue_g1
            if ~isempty(selected_ue1)
                temp = H_ls_temp_g4(i, :) .* H_ls_temp_g3(selected_ue1, :);
                interference = sum(pow_tx_1(selected_ue1) .* ...
                    sum(temp ./ noise_var(rbg, nof_rru_g1+1:end).^2, 2), 1);
                interference_from_1(i) = interference;
            end
        end
        
        % 计算UCDU2用户的SINR
        sinr_2 = nof_ant_per_rru .* pow_tx_2 ./ ...
                (sum(H_ls_temp_g4 ./ noise_var(rbg, nof_rru_g1+1:end), 2).^(-1) + ...
                 sum(H_ls_temp_g4 ./ noise_var(rbg, nof_rru_g1+1:end), 2).^(-2) .* interference_from_1);  
        
    end

end
