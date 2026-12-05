clear;
clc;

%% 小区配置
nof_rru = 16;
nof_rru_g1 = 8;
nof_ant_per_rru = 8;      % RRU天线数

nof_ue = 64;
nof_ue_g1 = 32;
nof_ant_per_ue = 1;

cell_radius = 200;          % meter

%% 调度变量设置 
nof_max_ue_per_rbg = 8;

%% NR参数配置

fftSize = 4096;             % FFT大小
subcarrierSpacing = 30e3;   % 子载波间隔 (Hz)
sampleRate = fftSize * subcarrierSpacing; % 采样率  %%%不懂

nof_rbg = 18;
nof_rb_per_rbg = 12;
nof_re_per_rb = 12;

nof_re = nof_rbg * nof_rb_per_rbg * nof_re_per_rb;
nof_re_per_rbg = nof_rb_per_rbg * nof_re_per_rb;


%% 信道参数
centerFrequency = 3.5e9;    % 载波频率 3.5GHz
lightSpeed = 3e8;           % 光速
wavelength = lightSpeed / centerFrequency;% 计算波长 λ = c/f


% 设置时延扩展 (可选参数, 不设置则使用TDL-C原始值)
delaySpread = 100e-9; % 100ns时延扩展

antennaSpacing = 0.5;

% 天线阵列配置 (假设均匀线性阵列ULA)
rruArray = (0:nof_ant_per_rru-1) * antennaSpacing;
ueArray = (0:nof_ant_per_ue-1) * antennaSpacing;


[R_rru, R_ue] = calculateSpatialCorrelation(rruArray, ueArray, wavelength);  %%%计算空间相关矩阵 用到波长-中心频率与贝塞尔函数

sqrt_R_rru = sqrtm(R_rru);
sqrt_R_ue = sqrtm(R_ue);

H_freq = zeros(nof_re, nof_ant_per_ue, nof_ant_per_rru, nof_ue, nof_rru);
H_freq_comp = zeros(nof_rbg, nof_ant_per_ue, nof_ant_per_rru, nof_ue, nof_rru);
H_freq_ls = zeros(nof_rbg, nof_ue, nof_rru);
% H_ls nof_ue x nof_rru only used for power control
H_ls = zeros(nof_ue, nof_rru);


% link budget

total_nof_rb = nof_rb_per_rbg;                                   % total nof RB per RBG
bw_rbg = total_nof_rb * nof_re_per_rb * subcarrierSpacing;       %4.32Mhz 一个RBG占多少带宽

shadow_fading = 8;                                               % dB

alpha = 0.8;                                                     % 路损补偿因子 (0~1)
P0 = -90;                                                        % 目标接收功率基础值 (dBm)
delta_TF = 0;                                                    % MCS偏移量 (简化设为0)
f_delta = 0;                                                     % 闭环功控调整值 (简化设为0)
Pmax_UE = 23;                                                    % UE最大发射功率 (dBm)

% 接收端参数
noise_figure = 5;                                                % 基站噪声系数 (dB)
target_snr = 5;                                                  % 目标接收SNR (dB)
IM = 3;                                                          % 干扰余量 (dB)

% 热噪声计算

n0_dBm = -174;                                                   % -174dbm/Hz
no_dBm_BW = n0_dBm + 10*log10(bw_rbg);                           % 带宽内噪声

% 总接收噪声功率 (含干扰余量)
noise_base_dBm = no_dBm_BW + noise_figure + IM;

%% Monte carlo初始化

ntrials = 1;
tp_dstb_record = zeros(ntrials,1);     % 分布式tp记录
tp_gre_record = zeros(ntrials,1);      % 贪婪算法tp记录
tp_ga_record = zeros(ntrials, 1);      % 遗传算法tp记录

for i_trial = 1:ntrials
    %% 信道建模
    % generate locations of each UE and each RRU  %%%设置rru与ue直角坐标位置
    [rru_pos, ue_pos] = set_bg(nof_rru, nof_ue, cell_radius);

    % compute distances between UEs and RRUs:    nof_ue  x   nof_rru %%%计算两两之间距离
    d_ue_rru = sqrt((ue_pos(:,1)-rru_pos(:,1)').^2 + (ue_pos(:,2)-rru_pos(:,2)').^2);

    % a simple large-scale fading model
    pow_lsf_db = 28.0 + 22 * log10(d_ue_rru) + 20 * log10(centerFrequency/1e9) +...
        shadow_fading * randn(nof_ue, nof_rru);

    pow_lsf = 10 .^ ( -pow_lsf_db / 10);     %%%大尺度衰落系数？

    % different RRU has different IPN at each RBG   %%%不同rru 不同rbg有不同的噪声方差
    noise_dbm = (rand(nof_rbg, nof_rru) - 0.5) * 12 + noise_base_dBm;
    noise_var = 10.^(noise_dbm/10);


    for i_ue = 1:nof_ue
        for i_rru = 1:nof_rru
            % 生成MIMO信道
            [H_temp, ~] = generateMIMO_TDLC(fftSize, sampleRate, delaySpread, ...
                nof_ant_per_rru, nof_ant_per_ue, sqrt_R_rru, sqrt_R_ue, centerFrequency);

            H_temp = H_temp(:, :, 1:nof_re) * sqrt(pow_lsf(i_ue, i_rru));
            
            % re-arrange channel matrix: SubCarr x UEAnt x RRUAnt 
            H_ttemp = permute(H_temp, [3 1 2]);

            H_freq(:, :, :, i_ue, i_rru) = H_ttemp;

        end
    end
    
    % compress the channel
    for i_rbg = 1:nof_rbg
        % 提取当前RBG所有RE
        start_idx = (i_rbg-1)*nof_re_per_rbg + 1;
        end_idx = i_rbg*nof_re_per_rbg;
        
        % 计算信道平均值
        H_freq_comp(i_rbg, :, :, :, :) = mean(H_freq(start_idx:end_idx, :, :, :, :), 1);
        

        for i_ue = 1:nof_ue
            for i_rru = 1:nof_rru
                temp = abs(H_freq_comp(i_rbg, :, :, i_ue, i_rru)).^2;   %%%大尺度衰落为啥这么算
                H_freq_ls(i_rbg, i_ue, i_rru) = mean(temp(:));
            end
        end
    end

    % re-arrange channel matrix: ant_ue x ue x ant_rru x rru x rbg
    H_f_comp = permute(H_freq_comp, [2 4 3 5 1]);

    % H_ls nof_ue x nof_rru only used for power control
    for i_ue = 1:nof_ue
        for i_rru = 1:nof_rru
            H_ls(i_ue, i_rru) = mean(squeeze(H_freq_ls(:, i_ue, i_rru)));
        end
    end

    % UE power control
    pow_target_rx_dbm = target_snr + noise_base_dBm;
    pl_max_dBm = max(10 * log10(H_ls), [], 2);
    pow_tx_dbm = pow_target_rx_dbm - pl_max_dBm;
    pow_tx = 10 .^ (pow_tx_dbm / 10);
    pow_tx_1 = pow_tx(1:nof_ue_g1);
    pow_tx_2 = pow_tx(nof_ue_g1+1:nof_ue);
    
    %% UCDU分布式调度
    % 初始策略：每个UCDU第一次直接选择SNR最大的用户，不考虑干扰
    sinr_pwzf_approx_1 = zeros(nof_rbg, nof_ue_g1);
    sinr_pwzf_approx_2 = zeros(nof_rbg, nof_ue-nof_ue_g1);

    for i_rbg = 1:nof_rbg
        H_ls_temp = squeeze(H_freq_ls(i_rbg, :, :));     % nof_ue x nof_rru
        H_ls_temp_g1 = H_ls_temp(1:nof_ue_g1, 1:nof_rru_g1);
        H_ls_temp_g2 = H_ls_temp(nof_ue_g1+1:nof_ue, 1:nof_rru_g1);
        H_ls_temp_g3 = H_ls_temp(1:nof_ue_g1, nof_rru_g1+1:nof_rru);
        H_ls_temp_g4 = H_ls_temp(nof_ue_g1+1:nof_ue, nof_rru_g1+1:nof_rru);
        
       sinr_pwzf_approx_1(i_rbg, :) = nof_ant_per_rru.* pow_tx(1:nof_ue_g1)./sum(H_ls_temp_g1./noise_var(i_rbg, 1:nof_rru_g1),2).^(-1);
       sinr_pwzf_approx_2(i_rbg, :) = nof_ant_per_rru.* pow_tx(nof_ue_g1+1:nof_ue)./sum(H_ls_temp_g4./noise_var(i_rbg, nof_rru_g1+1:nof_rru),2).^(-1);
    end
    
    se_pwzf_approx_1 = log2(1 + sinr_pwzf_approx_1);   %%% se_pwzf_approx为每个rbg上每个用户的谱效，本代码由信道建模直接获得
    se_pwzf_approx_2 = log2(1 + sinr_pwzf_approx_2);

    rbg_ue_map_dstb_1 = zeros(nof_rbg, nof_max_ue_per_rbg);
    rbg_ue_map_dstb_2 = zeros(nof_rbg, nof_max_ue_per_rbg);

    % UCDU第一次直接选择谱效最大的用户
    for i_rbg = 1:nof_rbg
        [~, paired_ue_temp] = maxk(se_pwzf_approx_1(i_rbg, :), nof_max_ue_per_rbg);
        rbg_ue_map_dstb_1(i_rbg, :) = paired_ue_temp;
        [~, paired_ue_temp] = maxk(se_pwzf_approx_2(i_rbg, :), nof_max_ue_per_rbg);
        rbg_ue_map_dstb_2(i_rbg, :) = paired_ue_temp;
    end

    %% 迭代优化初始化
    n = 50;   %迭代次数
    tp_record_1 = zeros(n, 1);
    tp_record_2 = zeros(n, 1);
    
    inertia_weight = 0.3;                                    % 惯性权重系数
    utility_history_1 = zeros(nof_rbg, nof_ue_g1);           % UCDU1历史效用
    utility_history_2 = zeros(nof_rbg, nof_ue-nof_ue_g1);    % UCDU2历史效用

    %% 迭代优化
    for i = 1:n  
        % 重新计算当前策略下的SINR，考虑干扰
        if  i==1  %这里是保留第一次上报时（未考虑干扰）的和谱效
            tp_initial_1 = 0;
            tp_initial_2 = 0;
        end
        for i_rbg = 1:nof_rbg
            active_ue1 = rbg_ue_map_dstb_1(i_rbg, :);
            active_ue2 = rbg_ue_map_dstb_2(i_rbg, :);
            % 重新计算UCDU1的SINR（考虑UCDU2的实际干扰）
            % 重新计算UCDU2的SINR（考虑UCDU1的实际干扰）
            [sinr_1, sinr_2] = calculate_sinr_app_gxp(i_rbg, active_ue1, active_ue2, ...
                               nof_ue, nof_ue_g1, nof_rru_g1, H_freq_ls, noise_var, pow_tx_1, pow_tx_2, nof_ant_per_rru);
            sinr_pwzf_approx_1_current(i_rbg, :) = sinr_1';
            sinr_pwzf_approx_2_current(i_rbg, :) = sinr_2';
            
            if  i==1  
            % 这里是保留第一次上报时（未考虑干扰）的tp
            % 真实se
                [~, se_initial_1, se_initial_2] = calculate_total_se_tru_gxp(i_rbg, active_ue1, active_ue2, ...
                      nof_ue, nof_ue_g1, nof_rru, nof_rru_g1, H_f_comp, noise_var, pow_tx_1, pow_tx_2, nof_ant_per_ue, nof_ant_per_rru);    

                tp_initial_1 = tp_initial_1 + se_initial_1 * subcarrierSpacing * nof_re_per_rbg / 1e6;
                tp_initial_2 = tp_initial_2 + se_initial_2 * subcarrierSpacing * nof_re_per_rbg / 1e6;
            end
        end

        %以上计算的SINR与调度矩阵都需要经过CU分发给各UCDU
       

        %% 每个UCDU优化策略 - 加入惯性加权
        % 加入惯性加权的意义在于引入了对历史调度结果的考量
        % 例如：UCDU1在第一次迭代中在RBG1上调度了1356，在第二轮迭代即将调用2678，对于UCDU2的第三轮调度，不仅考虑了UCDU1的第二轮调度结果，也考虑了第一轮的结果，即UCDU2会对UCDU1的历史调度偏好进行考量
        % 以此类推，UCDU2的第四轮调度则会对UCDU1的前两轮及第三轮都有所考量

        % 计算惩罚项
        [lambda_1_to_2, lambda_2_to_1] = lambda_gxp(nof_rbg, nof_ue, nof_ue_g1, nof_rru, nof_rru_g1, nof_ant_per_rru,...
                                                 H_freq_ls, rbg_ue_map_dstb_1, rbg_ue_map_dstb_2,...
                                                 sinr_pwzf_approx_1_current, sinr_pwzf_approx_2_current,...
                                                 pow_tx_1, pow_tx_2, noise_var);
        for i_rbg = 1:nof_rbg
            % 计算当前效用
            current_utility_1 = log2(1 + sinr_pwzf_approx_1_current(i_rbg, :)) - lambda_1_to_2(i_rbg, :) .* pow_tx_1';    %效用函数第一项改为对数值log2(1+SINR)
            current_utility_2 = log2(1 + sinr_pwzf_approx_2_current(i_rbg, :)) - lambda_2_to_1(i_rbg, :) .* pow_tx_2';
            
            % % 惯性加权效用计算
            % if i > 1
            %     % 混合效用 = 惯性权重 × 历史效用 + (1-惯性权重) × 当前效用
            %     weighted_utility_1 = inertia_weight * utility_history_1(i_rbg, :) + ...
            %                         (1 - inertia_weight) * current_utility_1;
            %     weighted_utility_2 = inertia_weight * utility_history_2(i_rbg, :) + ...
            %                         (1 - inertia_weight) * current_utility_2;
            % else
            %     % 第一轮直接使用当前效用
            %     weighted_utility_1 = current_utility_1;
            %     weighted_utility_2 = current_utility_2;
            % end

            weighted_utility_1 = current_utility_1;
            weighted_utility_2 = current_utility_2;
            
            % 保存加权效用供下一轮使用
            utility_history_1(i_rbg, :) = weighted_utility_1;
            utility_history_2(i_rbg, :) = weighted_utility_2;
            
            % 基于加权效用选择用户
            [~, sorted_idx_1] = sort(weighted_utility_1, 'descend');
            candidate_ues_1 = sorted_idx_1(1:min(nof_max_ue_per_rbg, length(sorted_idx_1)));
            
            [~, sorted_idx_2] = sort(weighted_utility_2, 'descend');
            candidate_ues_2 = sorted_idx_2(1:min(nof_max_ue_per_rbg, length(sorted_idx_2)));
            
            % 更新策略
            rbg_ue_map_dstb_1(i_rbg, :) = candidate_ues_1;
            rbg_ue_map_dstb_2(i_rbg, :) = candidate_ues_2;
        end

        %% 计算新策略下的性能 这里相当于上帝视角，在每一轮迭代完成后计算和谱效
        total_tp_1 = 0;
        total_tp_2 = 0;

        for i_rbg = 1:nof_rbg
            % 计算在新策略下的tp
            active_ue1 = rbg_ue_map_dstb_1(i_rbg, :);
            active_ue2 = rbg_ue_map_dstb_2(i_rbg, :);
            % 真实se
            [~, temp_se_1, temp_se_2] = calculate_total_se_tru_gxp(i_rbg, active_ue1, active_ue2, ...
                      nof_ue, nof_ue_g1, nof_rru, nof_rru_g1, H_f_comp, noise_var, pow_tx_1, pow_tx_2, nof_ant_per_ue, nof_ant_per_rru);

            total_tp_1 = total_tp_1 + temp_se_1 * subcarrierSpacing * nof_re_per_rbg / 1e6;

            total_tp_2 = total_tp_2 + temp_se_2 * subcarrierSpacing * nof_re_per_rbg / 1e6;

        end
        tp_record_1(i) = total_tp_1;
        tp_record_2(i) = total_tp_2;

    end

    %% 记录分布式和谱效
    tp_dstb_record(i_trial) = tp_record_1(i) + tp_record_2(i);
    
    %% 分布式迭代绘图(100+1)
    figure;
    plot([tp_initial_1 tp_record_1(1:i)'],'r','linewidth',1.5);
    hold on;
    plot([tp_initial_2 tp_record_2(1:i)'],'b','linewidth',1.5);
    hold on;
    plot([tp_initial_1 tp_record_1(1:i)'] + [tp_initial_2 tp_record_2(1:i)'],'g','linewidth',1.5);
    xlim([1 i+1]);
    xlabel('迭代次数');
    ylabel('Throughput [Mps]');

    %% 分布式迭代绘图(100 论文演示)
    % figure;
    % plot(tp_record_1(1:i)'+tp_record_2(1:i)','g','linewidth',2);
    % xlim([1 i]);
    % xlabel('n');
    % ylabel('Throughput [Mps]');

    %% 贪婪算法(gre)调度
    % 初始化
    rbg_ue_map_gre_1 = zeros(nof_rbg, nof_max_ue_per_rbg); %贪婪算法得到的rbg_ue_map取名为gre
    rbg_ue_map_gre_2 = zeros(nof_rbg, nof_max_ue_per_rbg);

    % 对每个RBG独立处理
    for rbg = 1:nof_rbg
        selected_ue1 = [];  % UCDU1已选用户
        selected_ue2 = [];  % UCDU2已选用户
        candidate_ue1 = 1:nof_ue_g1;  % UCDU1候选用户
        candidate_ue2 = 1:(nof_ue-nof_ue_g1);  % UCDU2候选用户

        % 迭代选择用户，直到达到最大用户数
        while length(selected_ue1) < nof_max_ue_per_rbg || length(selected_ue2) < nof_max_ue_per_rbg
            % 计算所有候选用户的和谱效增益
            gre_gains = zeros(length(candidate_ue1) + length(candidate_ue2), 3);
            % [用户索引, UCDU标识, 增益]

            % 评估UCDU1候选用户
            for i = 1:length(candidate_ue1)
                ue = candidate_ue1(i);
                temp_selected = [selected_ue1, ue];
                % 计算添加该用户后的系统和谱效
                % 近似sinr配对
                % [temp_se, ~, ~] = calculate_total_se_app(rbg, temp_selected, selected_ue2, ...
                %                               nof_ue_g1, nof_rru_g1, H_freq_ls, noise_var, pow_tx_1, pow_tx_2, nof_ant_per_rru);

                % 真实sinr配对
                [temp_se, ~, ~] = calculate_total_se_tru(rbg, temp_selected, selected_ue2, ...
                                              nof_ue, nof_ue_g1, nof_rru, nof_rru_g1, H_f_comp, noise_var, pow_tx_1, pow_tx_2, nof_ant_per_ue, nof_ant_per_rru);

                gre_gains(i, :) = [ue; 1; temp_se];
            end

            % 评估UCDU2候选用户
            for i = 1:length(candidate_ue2)
                ue = candidate_ue2(i);
                temp_selected = [selected_ue2, ue];
                % 计算添加该用户后的系统和谱效
                % 近似sinr配对
                % [temp_se, ~, ~] = calculate_total_se_app(rbg, selected_ue1, temp_selected, ...
                %                               nof_ue_g1, nof_rru_g1, H_freq_ls, noise_var, pow_tx_1, pow_tx_2, nof_ant_per_rru);

                % 真实sinr配对
                [temp_se, ~, ~] = calculate_total_se_tru(rbg, selected_ue1, temp_selected, ...
                                              nof_ue, nof_ue_g1, nof_rru, nof_rru_g1, H_f_comp, noise_var, pow_tx_1, pow_tx_2, nof_ant_per_ue, nof_ant_per_rru);

                gre_gains(length(candidate_ue1)+i, :) = [ue; 2; temp_se];
            end

            [before_se, ~, ~] = calculate_total_se_tru(rbg, selected_ue1, selected_ue2, ...
                                        nof_ue, nof_ue_g1, nof_rru, nof_rru_g1, H_f_comp, noise_var, pow_tx_1, pow_tx_2, nof_ant_per_ue, nof_ant_per_rru);

            % [before_se, ~, ~] = calculate_total_se_app(rbg, selected_ue1, selected_ue2, ...
            %                                 nof_ue_g1, nof_rru_g1, H_freq_ls, noise_var, pow_tx_1, pow_tx_2, nof_ant_per_rru);

            gre_gains(:,3) = gre_gains(:,3) - before_se;

            % 选择边际增益最大的用户
            if length(selected_ue1) >= nof_max_ue_per_rbg % 如果UCDU1调度满了，就从2调
                max_gain = max(gre_gains(gre_gains(:,2)==2, 3)); 
                max_idx = find(gre_gains(:,3)==max_gain & gre_gains(:,2)==2, 1);
                if max_gain <= 0
                    break;  % 没有正增益用户，提前终止
                end
            elseif length(selected_ue2) >= nof_max_ue_per_rbg %如果UCDU2调度满了，就从1调
                max_gain = max(gre_gains(gre_gains(:,2)==1, 3));
                max_idx = find(gre_gains(:,3)==max_gain & gre_gains(:,2)==1, 1);
                if max_gain <= 0
                    break;  % 没有正增益用户，提前终止
                end

            else
                [max_gain, max_idx] = max(gre_gains(:, 3));
                if max_gain <= 0
                    break;  % 没有正增益用户，提前终止
                end
            end

            best_ue = gre_gains(max_idx, 1);
            best_ucdu = gre_gains(max_idx, 2);

            % 更新选择集合
            if best_ucdu == 1
                selected_ue1 = [selected_ue1, best_ue];
                candidate_ue1 = setdiff(candidate_ue1, best_ue);
            else
                selected_ue2 = [selected_ue2, best_ue];
                candidate_ue2 = setdiff(candidate_ue2, best_ue);
            end
        end

        rbg_ue_map_gre_1(rbg,1:length(selected_ue1)) = selected_ue1;
        rbg_ue_map_gre_2(rbg,1:length(selected_ue2)) = selected_ue2;

    end  %对应贪婪算法调度rbg遍历
 
    %% 贪婪算法调度性能计算
    total_tp = 0;

    for i_rbg = 1:nof_rbg
        % 计算在新策略下的se
        active_ue1 = rbg_ue_map_gre_1(i_rbg, :);
        active_ue1 = active_ue1(active_ue1 > 0);
        active_ue2 = rbg_ue_map_gre_2(i_rbg, :);
        active_ue2 = active_ue2(active_ue2 > 0);

        % 真实se
        [temp_se, ~, ~] = calculate_total_se_tru(i_rbg, active_ue1, active_ue2, ...
                      nof_ue, nof_ue_g1, nof_rru, nof_rru_g1, H_f_comp, noise_var, pow_tx_1, pow_tx_2, nof_ant_per_ue, nof_ant_per_rru);

        total_tp = total_tp + temp_se * subcarrierSpacing * nof_re_per_rbg / 1e6;

    end
    tp_gre_record(i_trial) = total_tp;

    %% 遗传算法(ga)调度
    total_ga_tps = 0;
    rbg_ue_map_ga_1 = zeros(nof_rbg, nof_max_ue_per_rbg);
    rbg_ue_map_ga_2 = zeros(nof_rbg, nof_max_ue_per_rbg);

    % 对每个RBG使用遗传算法
    for rbg = 1:nof_rbg

        % 真实sinr调度
        [optimal_ue1, optimal_ue2, best_se] = genetic_algorithm_scheduling_tru(...
            rbg, nof_ue, nof_ue_g1, nof_rru, nof_rru_g1, H_f_comp, noise_var, pow_tx_1, pow_tx_2, nof_ant_per_ue, nof_ant_per_rru, nof_max_ue_per_rbg);

        % 近似sinr调度
        % [optimal_ue1, optimal_ue2, ~] = genetic_algorithm_scheduling_app(...
        %     rbg, nof_ue, nof_ue_g1, nof_rru_g1, H_freq_ls, noise_var, pow_tx_1, pow_tx_2, nof_ant_per_rru, nof_max_ue_per_rbg);
        % [best_se, ~, ~] = calculate_total_se_tru(rbg, optimal_ue1, optimal_ue2, ...
        %                   nof_ue, nof_ue_g1, nof_rru, nof_rru_g1, H_f_comp, noise_var, pow_tx_1, pow_tx_2, nof_ant_per_ue, nof_ant_per_rru);

        % 存储调度结果
        rbg_ue_map_ga_1(rbg, 1:length(optimal_ue1)) = optimal_ue1;
        rbg_ue_map_ga_2(rbg, 1:length(optimal_ue2)) = optimal_ue2;

        % 累加谱效
        total_ga_tps = total_ga_tps + best_se * (subcarrierSpacing * nof_re_per_rbg / 1e6);
    end

    tp_ga_record(i_trial) = total_ga_tps;

end   %对应一次蒙特卡洛结束

%% 绘制贪婪算法，分布式与遗传算法吞吐量cdf图
% figure;
% hold on;
% 
% h1 = cdfplot(tp_gre_record);
% h2 = cdfplot(tp_dstb_record);
% h3 = cdfplot(tp_ga_record);
% 
% set(h1,'LineStyle', '-.', 'Color', 'b','LineWidth', 2)
% set(h2,'LineStyle', '-.', 'Color', 'k','LineWidth', 2)
% set(h3,'LineStyle', '-.', 'Color', 'r','LineWidth', 2)
% 
% title('');
% ylabel('CDF');
% xlabel('Throughput [Mps]');
% legend({'gre', 'dstb', 'ga'}, 'Location', 'best');
% set(gca, 'fontname', 'times new roman', 'fontsize', 12);
% grid on; box on;
