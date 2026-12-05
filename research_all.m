function [best_ue1, best_ue2, best_sse] = research_all(i_rbg, ...
        H_freq_ls,noise_var_zk,P_RBG_TX_W,nof_ant_per_rru,nof_max_ue_per_rbg, nof_ue, nof_ue_g1, nof_rru, nof_rru_r1, nof_rbg)
    
    % 1. 预先生成所有可能的子集
    subsets1 = {};                  % 第一组的所有合法子集（局部编号 1~nof_ue_g1）
    for k =  nof_max_ue_per_rbg-1 : nof_max_ue_per_rbg
        if k == 0
            subsets1{end+1} = [];
        else
            comb_mat = nchoosek(1:nof_ue_g1, k);
            for r = 1 : size(comb_mat, 1)
                subsets1{end+1} = comb_mat(r, :);
            end
        end
    end
    subsets2 = {};                  % 第二组的所有合法子集（局部编号 1~nof_ue_g1）
    for k =  nof_max_ue_per_rbg-1 : nof_max_ue_per_rbg
        if k == 0
            subsets2{end+1} = [];
        else
            comb_mat = nchoosek(1:nof_ue_g1, k);
            for r = 1 : size(comb_mat, 1)
                subsets2{end+1} = comb_mat(r, :);
            end
        end
    end

    % 2. 初始化最优结果
    best_sse = -inf;
    best_ue1 = cell(1);      % 第一组选中的用户（局部编号）
    best_ue2 = cell(1);      % 第二组选中的用户（全局编号）

    % 遍历所有组合
    for i = 1 : length(subsets1)
        active1 = subsets1{i};      % 第一组选中的局部编号
        for j = 1 : length(subsets2)
            active2_local = subsets2{j};                % 第二组选中的局部编号
            active2_global = active2_local + nof_ue_g1;        % 转换为全局编号（9~16）
            
            % 调用函数计算 SINR
            [sinr_1, sinr_2, ~, ~, ~, ~] = calculate_sinr_app(i_rbg, active1, active2_global, ...
                nof_ue, nof_ue_g1, nof_rru, nof_rru_r1, H_freq_ls, noise_var_zk(i_rbg,:), ...
                P_RBG_TX_W, nof_ant_per_rru);
            
            % 计算和谱效
            sse = 0;
            if ~isempty(active1)
                sse = sse + sum(log2(1 + sinr_1(active1)));
            end
            if ~isempty(active2_global)
                sse = sse + sum(log2(1 + sinr_2(active2_global - nof_ue_g1)));
            end
            
            % 更新最优解
            if sse > best_sse
                best_sse = sse;
                best_ue1 = active1;
                best_ue2 = active2_global;
            end
        end
    end



end