function [lambda_1_to_2, lambda_2_to_1] = lambda(nof_rbg, nof_ue, nof_ue_g1, nof_rru, nof_rru_g1, nof_ant_per_rru,...
                                                 H_freq_ls, rbg_ue_map_dstb_1, rbg_ue_map_dstb_2,...
                                                 sinr_pwzf_approx_1_current, sinr_pwzf_approx_2_current,...
                                                 pow_tx_1, pow_tx_2, noise_var)
        % 计算干扰价格
        lambda_1_to_2 = zeros(nof_rbg, nof_ue_g1);  % UCDU1对UCDU2的干扰价格
        lambda_2_to_1 = zeros(nof_rbg, nof_ue-nof_ue_g1);  % UCDU2对UCDU1的干扰价格
        
        for i_rbg = 1:nof_rbg
            H_ls_temp = squeeze(H_freq_ls(i_rbg, :, :));
            H_ls_temp_g1 = H_ls_temp(1:nof_ue_g1, 1:nof_rru_g1);
            H_ls_temp_g2 = H_ls_temp(nof_ue_g1+1:nof_ue, 1:nof_rru_g1);
            H_ls_temp_g3 = H_ls_temp(1:nof_ue_g1, nof_rru_g1+1:nof_rru);
            H_ls_temp_g4 = H_ls_temp(nof_ue_g1+1:nof_ue, nof_rru_g1+1:nof_rru);
            active_ue1 = rbg_ue_map_dstb_1(i_rbg, :);
            active_ue2 = rbg_ue_map_dstb_2(i_rbg, :);
            
            % 预计算A和B矩阵
            A_1 = zeros(nof_ue_g1, 1); 
            A_2 = zeros(nof_ue-nof_ue_g1, 1); 
            
            % 计算A_{ik} = sum_l (β_{il,ik}/σ_{il}^2)
            for i_ue = 1:nof_ue_g1             % 计算UCDU2—>1干扰时用
                A_1(i_ue) = sum(H_ls_temp_g1(i_ue, :) ./ noise_var(i_rbg, 1:nof_rru_g1));
            end
            for i_ue = 1:(nof_ue-nof_ue_g1)    % 计算UCDU1—>2干扰时用
                A_2(i_ue) = sum(H_ls_temp_g4(i_ue, :) ./ noise_var(i_rbg, nof_rru_g1+1:nof_rru));
            end
            
            % 计算UCDU1对UCDU2的干扰价格
            if ~isempty(active_ue1) && ~isempty(active_ue2)
                for ue1 = 1:nof_ue_g1 
                    lambda_temp = 0;
                    for idx_2 = 1:length(active_ue2)  % UCDU2被调度的用户，计算对它们可能的干扰
                        ue2 = active_ue2(idx_2);
                        
                        % 计算B_{ik,jk'} = sum_l (β_{il,ik}β_{il,jk'}/σ_{il}^4)
                        B_val = sum( (H_ls_temp_g4(ue2, :) .* H_ls_temp_g3(ue1, :)) ./ ...
                            (noise_var(i_rbg, nof_rru_g1+1:nof_rru).^2) );
                        
                        % 获取当前SINR
                        current_sinr = sinr_pwzf_approx_2_current(i_rbg, ue2);
                        
                        % 计算边际干扰成本
                        marginal_cost = (current_sinr^2) / ((1 + current_sinr) * nof_ant_per_rru * pow_tx_2(ue2));
                        marginal_cost = marginal_cost * (A_2(ue2)^(-2)) * B_val / log(2);
                        
                        lambda_temp = lambda_temp + marginal_cost;   %累加，将该ue对所有其他UCDU下ue造成的干扰成本累加
                    end
                lambda_1_to_2(i_rbg, ue1) = lambda_temp; 
                end
            end
        
            % 类似地计算UCDU2对UCDU1的干扰价格
            if ~isempty(active_ue1) && ~isempty(active_ue2)
                for ue2 = 1:nof_ue-nof_ue_g1 
                    lambda_temp = 0;
                    for idx_1 = 1:length(active_ue1)  % UCDU1被调度的用户，计算对它们可能的干扰
                        ue1 = active_ue1(idx_1);
                        
                        % 计算B_{ik,jk'} = sum_l (β_{il,ik}β_{il,jk'}/σ_{il}^4)
                        B_val = sum( (H_ls_temp_g1(ue1, :) .* H_ls_temp_g2(ue2, :)) ./ ...
                            (noise_var(i_rbg, 1:nof_rru_g1).^2) );
                        
                        % 获取当前SINR
                        current_sinr = sinr_pwzf_approx_1_current(i_rbg, ue1);
                        
                        % 计算边际干扰成本
                        marginal_cost = (current_sinr^2) / ((1 + current_sinr) * nof_ant_per_rru * pow_tx_1(ue1));
                        marginal_cost = marginal_cost * (A_1(ue1)^(-2)) * B_val / log(2);
                        
                        lambda_temp = lambda_temp + marginal_cost;
                    end
                lambda_2_to_1(i_rbg, ue2) = lambda_temp;
                end
            end

        end

end

