
% % % 下行分布式调度

% % 场景设置：
% 2个ucdu，每个ucdu各一个edu，
% 共16个rru，每个edu有8个rru，
% 共32个UE，每个ucdu有16个ue

clear all;
clc;

%% 小区配置
nof_rru = 8;
nof_rru_r1 = 4;             % 每组rru的数量
nof_ant_per_rru = 16;

nof_ue = 20;
nof_ue_g1 = 10;             % 每组用户的数量
nof_ant_per_ue = 1;

cell_radius = 1000;          % meter

nof_edu = 1;

%% schedule 

nof_max_ue_per_rbg = 4;


%% NR参数配置

fftSize = 4096;             % FFT大小
subcarrierSpacing = 30e3;   % 子载波间隔 (Hz)
sampleRate = fftSize * subcarrierSpacing; % 采样率

nof_rbg = 18;               %在RBG上调度
nof_rb_per_rbg = 12;
nof_re_per_rb = 12;

nof_ucdu = 2;               % ucdu的数量
nof_edu_pre_ucdu = 1;       % 每个ucdu关联的edu

nof_re = nof_rbg * nof_rb_per_rbg * nof_re_per_rb;
nof_re_per_rbg = nof_rb_per_rbg * nof_re_per_rb;


%% 信道参数
centerFrequency = 3.5e9;    % 载波频率 3.5GHz
lightSpeed = 3e8;           % 光速
wavelength = lightSpeed / centerFrequency;


% 设置时延扩展 (可选参数, 不设置则使用TDL-C原始值)
delaySpread = 100e-9; % 100ns时延扩展

antennaSpacing = 0.5;

% 天线阵列配置 (假设均匀线性阵列ULA)
rruArray = (0:nof_ant_per_rru-1) * antennaSpacing;
ueArray = (0:nof_ant_per_ue-1) * antennaSpacing;


[R_rru, R_ue] = calculateSpatialCorrelation(rruArray, ueArray, wavelength);

sqrt_R_rru = sqrtm(R_rru);
sqrt_R_ue = sqrtm(R_ue);

% H_freq-RE信道
% H_freq_comp-RBG信道
% RBG的信道信息看作RBG上所有RE的平均信道
% H_freq_ls-RRU与UE间的信道，取各天线平均
H_freq = zeros(nof_re, nof_ant_per_ue, nof_ant_per_rru, nof_ue, nof_rru);
H_freq_comp = zeros(nof_rbg, nof_ant_per_ue, nof_ant_per_rru, nof_ue, nof_rru);
H_freq_ls = zeros(nof_rbg, nof_ue, nof_rru);
H_ls = zeros(nof_ue, nof_rru);


% link budget

total_nof_rb = nof_rb_per_rbg;                                   % total nof RB per RBG
bw_rbg = total_nof_rb * nof_re_per_rb * subcarrierSpacing;

shadow_fading = 8;                                               % dB

alpha = 0.8;                                                     % 路损补偿因子 (0~1)
P0 = -90;                                                        % 目标接收功率基础值 (dBm)
delta_TF = 0;                                                    % MCS偏移量 (简化设为0)
f_delta = 0;                                                     % 闭环功控调整值 (简化设为0)
P_RRU_Total_dBm = 46;                                             % RRU最大发射功率 (dBm)

P_RBG_TX_dBm = P_RRU_Total_dBm - 10*log10(nof_rbg);              % 平均分配到每个 RBG 的发射功率 (dBm)
P_RBG_TX_W = 10^((P_RBG_TX_dBm-30) / 10)*0.5;                        % 平均分配到每个 RBG 的发射功率 (W)

% 接收端参数
noise_figure = 5;                                                % 基站噪声系数 (dB)
target_snr = 5;                                                  % 目标接收SNR (dB)
IM = 3;                                                          % 干扰余量 (dB)

%% 不同RBG上的噪声
% 热噪声计算
n0_dBm = -174;                                                   % -174dbm/Hz
no_dBm_BW = n0_dBm + 10*log10(bw_rbg);                           % 带宽内噪声

% 总接收噪声功率 (含干扰余量)
noise_base_dBm = no_dBm_BW + noise_figure + IM;

%% Monte carlo
ntrials =1;

sinr_deviation_records = cell(ntrials, 1);

% 真实和谱效记录
tp_dstb_record = zeros(ntrials, 1);
tp_zfs_record = zeros(ntrials, 1);
tp_annealing_record = zeros(ntrials, 1);
tp_zfsTurns_record = zeros(ntrials, 1);
tp_zfsMax_record = zeros(ntrials, 1);
tp_research_record = zeros(ntrials, 1);

% 近似和谱效记录
tp_dstb_apprecord = zeros(ntrials, 1);
tp_zfs_apprecord = zeros(ntrials, 1);
tp_annealing_apprecord = zeros(ntrials, 1);
tp_zfsTurns_apprecord = zeros(ntrials, 1);
tp_zfsMax_apprecord = zeros(ntrials, 1);

% 运行事件记录
time_dstb_record = zeros(ntrials, 1);
time_research_record = zeros(ntrials, 1);
time_annealing_record = zeros(ntrials, 1);

for i_trial = 1:ntrials
    i_trial
    % generate locations of each UE and each RRU
    [rru_pos, ue_pos] = set_bg(nof_rru, nof_ue, cell_radius);
    % figure
    % scatter(ue_pos(1:nof_ue,1),ue_pos(1:nof_ue,2));
    % hold on
    % scatter(rru_pos(1:nof_rru,1),rru_pos(1:nof_rru,2));

    % compute distances between UEs and RRUs:    nof_ue  x   nof_rru
    d_ue_rru = sqrt((ue_pos(:,1)-rru_pos(:,1)').^2 + (ue_pos(:,2)-rru_pos(:,2)').^2);

    % a simple large-scale fading model
    pow_lsf_db = 28.0 + 22 * log10(d_ue_rru) + 20 * log10(centerFrequency/1e9) +...
        shadow_fading;
    pow_lsf = 10 .^ ( -pow_lsf_db / 10);
    % small_scale = abs(randn(nof_ue,nof_rru) + 1i*randn(nof_ue,nof_rru)).^2 ./ 2;  % 瑞利衰落
    % pow_lsf = pow_lsf.* small_scale;


    % different RRU has different IPN at each RBG
    noise_dbm = (rand(nof_rbg, nof_ue) - 0.5) * 12 + noise_base_dBm;
    noise_var_zk = 10.^(noise_dbm/10);

    for i_ue = 1:nof_ue
        for i_rru = 1:nof_rru
            % 生成MIMO信道
            [H_temp, ~] = generateMIMO_TDLC(fftSize, sampleRate, delaySpread, ...
                nof_ant_per_rru, nof_ant_per_ue, sqrt_R_rru, sqrt_R_ue, centerFrequency);

            scale_power = mean(abs(H_temp(:)).^2);
            H_temp = H_temp ./ sqrt(scale_power);

            H_temp = H_temp(:, :, 1:nof_re) * sqrt(pow_lsf(i_ue, i_rru));
            
            % re-arrange channel matrix: SubCarr x UEAnt x RRUAnt 
            H_ttemp = permute(H_temp, [3 1 2]);

            H_freq(:, :, :, i_ue, i_rru) = H_ttemp;

        end
    end
    
    % compress the channel 
    % H_freq_ls 信道的大尺度系数近似增益
    for i_rbg = 1:nof_rbg
        H_freq_comp(i_rbg, :, :, :, :) = mean(H_freq((i_rbg-1) * nof_re_per_rbg + 1: ...
            i_rbg * nof_re_per_rbg, :, :, :, :), 1);

        for i_ue = 1:nof_ue
            for i_rru = 1:nof_rru
                temp = abs(H_freq_comp(i_rbg, :, :, i_ue, i_rru)).^2;
                H_freq_ls(i_rbg, i_ue, i_rru) = mean(temp(:));
            end
        end
    end

    % H_ls nof_ue x nof_rru 大尺度系数矩阵
    for i_ue = 1:nof_ue
        for i_rru = 1:nof_rru
            H_ls(i_ue, i_rru) = mean(squeeze(H_freq_ls(:, i_ue, i_rru)));
        end
    end
    
    % re-arrange channel matrix: ant_ue x ue x ant_rru x rru x rbg
    H_f_comp = permute(H_freq_comp, [2 4 3 5 1]);% 真实信道

    % %% SNR
    % % 初始化 SNR 矩阵 [RBG x UE x RRU]
    % snr_rbg_linear = zeros(nof_rbg, nof_ue, nof_rru);
    % 
    % for i_rbg = 1:nof_rbg
    %     for i_ue = 1:nof_ue
    %         % 该 UE 在该 RBG 上的噪声功率
    %         current_noise = noise_var_zk(i_rbg, i_ue); 
    % 
    %         for i_rru = 1:nof_rru
    %             % 信号功率 = 该 RBG 的发射功率 * 该 RBG 的平均信道增益(已平方)
    %             sig_pow = P_RBG_TX_W * H_freq_ls(i_rbg, i_ue, i_rru);
    % 
    %             % 计算 SNR
    %             snr_rbg_linear(i_rbg, i_ue, i_rru) = sig_pow / current_noise;
    %         end
    %     end
    % end
    % 
    % % 转换为 dB 形式进行观察
    % snr_rbg_db = 10 * log10(snr_rbg_linear);
    % 
    % % 统计输出
    % fprintf('--- RBG 级 SNR 统计 (Trial %d) ---\n', i_trial);
    % fprintf('RBG SNR 均值: %.2f dB\n', mean(snr_rbg_db(:)));
    % fprintf('RBG SNR 范围: [%.2f, %.2f] dB\n', min(snr_rbg_db(:)), max(snr_rbg_db(:)));

    %% 分组策略
    
    % 生成UE和RRU时，分别在区域的左右两边生成
    % 用户[平分到两个组中]:  1：nof_ue_g1为ucdu1的用户； (nof_ue_g1+1):nof_ue为ucdu2的用户
    % RRU[平分到两个组中]:  1：nof_rru_r1为ucdu1的rru； (nof_rru_r1+1):nof_rru为ucdu2的rru(每个ucdu设置一个edu)

    %% 初始策略：每个UCDU第一次直接进行大尺近似集中式ZFS调度，用SNR进行判断

    % 归一化系数
    c_2_g1Tr1_app = zeros(nof_rbg, 1);
    c_2_g2Tr2_app = zeros(nof_rbg, 1);

    % 大尺度系数矩阵 rbg*ue*rru
    H_ls_g1Tr1 = H_freq_ls(:, 1:nof_ue_g1, 1:nof_rru_r1);
    H_ls_g2Tr2 = H_freq_ls(:, (nof_ue_g1+1):nof_ue, (nof_rru_r1+1):nof_rru);

    % 计算% 全局 %大尺归一化系数 beta/(sum beta)^2
    beta_g1Tr1 = zeros(nof_rbg, nof_ue_g1, nof_rru_r1);
    beta_g2Tr2 = zeros(nof_rbg, nof_ue_g1, nof_rru_r1);
    for i_rbg = 1 : nof_rbg
        for i_ue = 1 : nof_ue_g1
            for i_rru = 1 : nof_rru_r1
                beta_g1Tr1(i_rbg, i_ue, i_rru) = H_ls_g1Tr1(i_rbg, i_ue, i_rru)/ (sum(H_ls_g1Tr1(i_rbg, i_ue,:)).^2);
                beta_g2Tr2(i_rbg, i_ue, i_rru) = H_ls_g2Tr2(i_rbg, i_ue, i_rru)/ (sum(H_ls_g2Tr2(i_rbg, i_ue,:)).^2);
            end
        end
    end

    % 每个ucdu单独计算ZFS决策(rbg解耦) 存储用户序号
    % rbg_ue_map_dstb_1 = zeros(nof_rbg, nof_max_ue_per_rbg);
    % rbg_ue_map_dstb_2 = zeros(nof_rbg, nof_max_ue_per_rbg);
    rbg_ue_map_dstb_1 = cell(nof_rbg, 1);
    rbg_ue_map_dstb_2 = cell(nof_rbg, 1);
    for i_rbg = 1:nof_rbg
        [zfs_se_1, paired_ue_temp_1] = zfs_scheduled(beta_g1Tr1(i_rbg,:,:), noise_var_zk(i_rbg, 1:nof_ue_g1), nof_ant_per_rru, P_RBG_TX_W, nof_max_ue_per_rbg);
        rbg_ue_map_dstb_1{i_rbg} = paired_ue_temp_1;

        [zfs_se_2, paired_ue_temp_2] = zfs_scheduled(beta_g2Tr2(i_rbg,:,:), noise_var_zk(i_rbg, (nof_ue_g1+1):nof_ue), nof_ant_per_rru, P_RBG_TX_W, nof_max_ue_per_rbg);
        rbg_ue_map_dstb_2{i_rbg} = paired_ue_temp_2+nof_ue_g1;
    end

    %% 迭代优化初始化
    n = 20;   %迭代次数
    tp_record_1 = zeros(n, 1);  % 每一次迭代的和谱效保存
    tp_record_2 = zeros(n, 1);
    
    inertia_weight = 1.5;                                    % 惯性权重系数

    tic;
    %% 迭代优化
    for i = 1:n 
        fprintf('--- 迭代 第 %d 次 ---\n', i);
        %% step1: 重新计算当前策略下的SINR，考虑干扰【计算第一次调度的真实和谱效，画图用，不计入复杂度】
        if  i==1  %这里是初始化第一次上报时（未考虑干扰）的真实和谱效
            tp_initial_1 = 0;
            tp_initial_2 = 0;
        end
        for i_rbg = 1 : nof_rbg
            % 取出决策中i_rbg上的调度用户
            active_ue_1 = rbg_ue_map_dstb_1{i_rbg};
            active_ue_2 = rbg_ue_map_dstb_2{i_rbg};
            % 重新计算UCDU1的SINR（考虑UCDU2的实际干扰）
            % 重新计算UCDU2的SINR（考虑UCDU1的实际干扰）
            % sinr
            % [sinr_1, sinr_2, ~, ~, ~, ~] = calculate_sinr_app(i_rbg, active_ue_1, active_ue_2, ...
            %                    nof_ue, nof_ue_g1, nof_rru, nof_rru_r1, H_freq_ls, noise_var_zk(i_rbg,:), P_RBG_TX_W, nof_ant_per_rru);
            % sinr_pwzf_approx_1_current(i_rbg, :) = sinr_1';
            % sinr_pwzf_approx_2_current(i_rbg, :) = sinr_2';

            % 计算第一次上报时的真实SSE
            if i==1
                [~, se_initial_1, se_initial_2] = calculate_total_se_tru(i_rbg, active_ue_1, active_ue_2, ...
                      nof_ue, nof_ue_g1, nof_rru, nof_rru_r1, H_f_comp, noise_var_zk(i_rbg,:), P_RBG_TX_W, nof_ant_per_ue, nof_ant_per_rru);    
                tp_initial_1 = tp_initial_1 + se_initial_1;
                tp_initial_2 = tp_initial_2 + se_initial_2;
            end
        end


        %% step2：每个UCDU优化策略——ZFS
        % RBG解耦，ZFS贪婪算出本地ucdu的最佳策略
        % 以ucdu1的决策为例，此时假设ucdu2决策不变，ucdu1的决策目标就是让其整体效用函数max
        % 效用函数可分为两部分：
        % （1）本地和谱效计算——决策与求和用户、归一化系数c1相关
        % （2）本ucdu对其他用户的总影响——决策与求和用户、归一化系数c1相关
        % ZFS算法思路：
        %       逐个加入能使当前ucdu1效用函数受益最大的用户【把原本的计算c --> 计算近似和谱效  变成了  计算c --> 计算效用函数】

        for i_rbg = 1:nof_rbg

            % 当前i_rbg上的决策
            active_ue_1 = rbg_ue_map_dstb_1{i_rbg};
            active_ue_2 = rbg_ue_map_dstb_2{i_rbg};

            [candidate_ues_1, candidate_ues_2] = zfs_max_utility(i_rbg, active_ue_1, active_ue_2, H_freq_ls, nof_ue, nof_ue_g1, ...
                                            nof_rru, nof_rru_r1, P_RBG_TX_W, nof_ant_per_rru, nof_max_ue_per_rbg, noise_var_zk,  inertia_weight);

            % 更新策略
            rbg_ue_map_dstb_1{i_rbg} = candidate_ues_1;
            rbg_ue_map_dstb_2{i_rbg} = candidate_ues_2;
        end


        %% step3：计算本次ucdu1和ucdu2的真实和谱效并记录
        for i_rbg = 1 : nof_rbg
            [~, se_1, se_2] = calculate_total_se_tru(i_rbg, rbg_ue_map_dstb_1{i_rbg}, rbg_ue_map_dstb_2{i_rbg}, ...
                          nof_ue, nof_ue_g1, nof_rru, nof_rru_r1, H_f_comp, noise_var_zk(i_rbg,:), P_RBG_TX_W, nof_ant_per_ue, nof_ant_per_rru);    
            tp_record_1(i) = tp_record_1(i) + se_1;
            tp_record_2(i) = tp_record_2(i) + se_2;
        end
    end

    % 记录稳定后的系统真实和谱效\时间
    tp_dstb_record(i_trial) = tp_record_1(i) + tp_record_2(i);
    time_dstb_record(i_trial) = toc;
    % 稳定后的近似和谱效
    for i_rbg = 1:nof_rbg
        [sinr_1, sinr_2, ~, ~, ~, ~] = calculate_sinr_app(i_rbg, rbg_ue_map_dstb_1{i_rbg}, rbg_ue_map_dstb_2{i_rbg}, ...
                               nof_ue, nof_ue_g1, nof_rru, nof_rru_r1, H_freq_ls, noise_var_zk(i_rbg,:), P_RBG_TX_W, nof_ant_per_rru);
        tp_dstb_apprecord(i_trial) = tp_dstb_apprecord(i_trial) + sum(log2(1+sinr_1(rbg_ue_map_dstb_1{i_rbg}))) + sum(log2(1+sinr_2(rbg_ue_map_dstb_2{i_rbg}-nof_ue_g1)));
    end


    %% 集中式ZFS调度（大尺计算）(不用这个了)

    % % 初始化调度结果
    % rbg_ue_map_zfs_1_turns = cell(nof_rbg, 1);
    % rbg_ue_map_zfs_2_turns = cell(nof_rbg, 1);
    % rbg_ue_map_zfs_1_Max = cell(nof_rbg, 1);
    % rbg_ue_map_zfs_2_Max = cell(nof_rbg, 1);
    % 
    % for i_rbg = 1 : nof_rbg
    %     % 两个ucdu轮流加入用户
    %     [active_ue_1_turns, active_ue_2_turns, sse_inturns] = centralized_zfs_in_turn(i_rbg, H_freq_ls, ...
    %         nof_ue, nof_ue_g1, nof_rru, nof_rru_r1, noise_var_zk(i_rbg, :), nof_ant_per_rru, P_RBG_TX_W, nof_max_ue_per_rbg);
    %     rbg_ue_map_zfs_1_turns{i_rbg} = active_ue_1_turns;
    %     rbg_ue_map_zfs_2_turns{i_rbg} = active_ue_2_turns;
    % 
    %     % 每一次添加用户时，选择对系统增益最大的用户加入（不用轮流加入用户）
    %     [active_ue_1_max, active_ue_2_max, sse_chooseMax] = centralized_zfs_chooseMax(i_rbg, H_freq_ls, ...
    %         nof_ue, nof_ue_g1, nof_rru, nof_rru_r1, noise_var_zk(i_rbg, :), nof_ant_per_rru, P_RBG_TX_W, nof_max_ue_per_rbg);
    %     rbg_ue_map_zfs_1_Max{i_rbg} = active_ue_1_max;
    %     rbg_ue_map_zfs_2_Max{i_rbg} = active_ue_2_max;
    % 
    %     % 近似系统和谱效记录
    %     tp_zfsTurns_apprecord(i_trial) = tp_zfsTurns_apprecord(i_trial) + sse_inturns;
    %     tp_zfsMax_apprecord(i_trial) = tp_zfsMax_apprecord(i_trial) + sse_chooseMax;
    % end
    % 
    % % 根据调度结果计算真实和谱效
    % for i_rbg = 1 : nof_rbg
    %     [~, se_1, se_2] = calculate_total_se_tru(i_rbg, rbg_ue_map_zfs_1_turns{i_rbg}, rbg_ue_map_zfs_2_turns{i_rbg}, ...
    %                   nof_ue, nof_ue_g1, nof_rru, nof_rru_r1, H_f_comp, noise_var_zk(i_rbg,:), P_RBG_TX_W, nof_ant_per_ue, nof_ant_per_rru);    
    %     tp_zfsTurns_record(i_trial) = tp_zfsTurns_record(i_trial) + se_1 + se_2;
    % end
    % for i_rbg = 1 : nof_rbg
    %     [~, se_1, se_2] = calculate_total_se_tru(i_rbg, rbg_ue_map_zfs_1_Max{i_rbg}, rbg_ue_map_zfs_2_Max{i_rbg}, ...
    %                   nof_ue, nof_ue_g1, nof_rru, nof_rru_r1, H_f_comp, noise_var_zk(i_rbg,:), P_RBG_TX_W, nof_ant_per_ue, nof_ant_per_rru);    
    %     tp_zfsMax_record(i_trial) = tp_zfsMax_record(i_trial) + se_1 + se_2;
    % end

    %% 穷举调度
    tic;
    % step1 对每种组合进行穷举
    rbg_ue_map_lss_research_1 = cell(nof_rbg, 1);
    rbg_ue_map_lss_research_2 = cell(nof_rbg, 1);
    for i_rbg = 1 : nof_rbg
        [rbg_ue_map_lss_research_1{i_rbg}, rbg_ue_map_lss_research_2{i_rbg},~] = research_all(i_rbg, ...
            H_freq_ls,noise_var_zk,P_RBG_TX_W,nof_ant_per_rru,nof_max_ue_per_rbg, nof_ue, nof_ue_g1, nof_rru, nof_rru_r1, nof_rbg);
    end
    time_research_record(i_trial) = toc;

    % step2 计算本次ucdu1和ucdu2的真实和谱效并记录
    tp_research_record_1 = zeros(ntrials, 1);
    tp_research_record_2 = zeros(ntrials, 1);
    for i_rbg = 1 : nof_rbg
        [~, se_1, se_2] = calculate_total_se_tru(i_rbg, rbg_ue_map_lss_research_1{i_rbg}, rbg_ue_map_lss_research_2{i_rbg}, ...
                      nof_ue, nof_ue_g1, nof_rru, nof_rru_r1, H_f_comp, noise_var_zk(i_rbg,:), P_RBG_TX_W, nof_ant_per_ue, nof_ant_per_rru);    
        tp_research_record_1(i_trial) = tp_research_record_1(i_trial) + se_1;
        tp_research_record_2(i_trial) = tp_research_record_2(i_trial) + se_2;
    end
    tp_research_record(i_trial) = tp_research_record_1(i_trial) + tp_research_record_2(i_trial);
    
    %% 集中式模拟退火（大尺计算调度结果+计算真实和谱效）
    % 参数设置
    params = struct(...
        'max_iter',      800, ...    % 总迭代次数
        'initial_temp',  50, ...      % 初始温度
        'cooling_rate',  0.95 ...     % 冷却速率
    );

    tic;
    % 大尺度系数近似计算Annealing的调度结果
    [rbg_ue_map_lss_ann1, rbg_ue_map_lss_ann2, sse_max] = simulated_annealing(...
        H_freq_ls,noise_var_zk,P_RBG_TX_W,nof_ant_per_rru,nof_max_ue_per_rbg, nof_ue, nof_ue_g1, nof_rru, nof_rru_r1, nof_rbg, ...
        params.max_iter, params.initial_temp, params.cooling_rate);

    time_annealing_record(i_trial) = toc;

    % 根据调度结果计算真实和谱效
    for i_rbg = 1 : nof_rbg
        [~, se_1, se_2] = calculate_total_se_tru(i_rbg, rbg_ue_map_lss_ann1{i_rbg}, rbg_ue_map_lss_ann2{i_rbg}, ...
                      nof_ue, nof_ue_g1, nof_rru, nof_rru_r1, H_f_comp, noise_var_zk(i_rbg,:), P_RBG_TX_W, nof_ant_per_ue, nof_ant_per_rru);    
        tp_annealing_record(i_trial) = tp_annealing_record(i_trial) + se_1 + se_2;
    end

    % 近似系统和谱效保存
    tp_annealing_apprecord(i_trial) = sse_max;

   
end



%% 分布式迭代绘图(50+1  ucdu1\ucdu2\整个系统的SSE随调度迭代的变化)
figure;
plot([tp_initial_1 tp_record_1(1:i)'],'r','linewidth',1.5);
hold on;
plot([tp_initial_2 tp_record_2(1:i)'],'b','linewidth',1.5);
hold on;
plot([tp_initial_1 tp_record_1(1:i)'] + [tp_initial_2 tp_record_2(1:i)'],'g','linewidth',1.5);
xlim([1 i+1]);
xlabel('迭代次数');
ylabel('SSE');
legend({'ucdu1', 'ucdu2', 'sum'}, 'Location', 'best');

%% 算法比较：(真实和谱效)集中式zfs算法，分布式与集中式模拟退火吞吐量cdf图
% error1 = mean(tp_dstb_record./tp_zfsTurns_record)  
%                 M=64 96% M=16 95%   M=8 95%   M=4 97%      
% 1.5倍惩罚系数时 M=64 98% M=16 96.7% M=8 97.6% M=4 98% 
% error2 = mean(tp_dstb_record./tp_zfsMax_record)     
%                 M=64 99%   M=16 98%   M=8 98%   M=4 100%     
% 1.5倍惩罚系数时 M=64 99.6% M=16 98.9% M=8 99.7% M=4 100%

%% 算法比较：(真实和谱效)穷举：优化
% error1 = mean(tp_dstb_record./tp_research_record)
% 
% figure;
% hold on;
% 
% h1 = cdfplot(tp_annealing_record);
% h2 = cdfplot(tp_dstb_record);
% % h3 = cdfplot(tp_zfsTurns_record);
% % h4 = cdfplot(tp_zfsMax_record);
% h5 = cdfplot(tp_research_record);
% 
% set(h1,'LineStyle', '-.', 'Color', 'b','LineWidth', 2)
% set(h2,'LineStyle', '-.', 'Color', 'k','LineWidth', 2)
% % set(h3,'LineStyle', '-.', 'Color', 'r','LineWidth', 2)
% % set(h4,'LineStyle', '-', 'Color', 'r','LineWidth', 2)
% set(h5,'LineStyle', '-.', 'Color', 'r','LineWidth', 2)
% 
% title('');
% ylabel('CDF');
% xlabel('SSE [bps/Hz]');
% legend({'annealing', 'dstb','research all'}, 'Location', 'best');
% set(gca, 'fontname', 'times new roman', 'fontsize', 12);
% grid on; box on;

%% 平均运行时间比较
% mean(time_dstb_record)
% mean(time_research_record)
% mean(time_annealing_record)
% 
% % 将三个向量合并为一个矩阵
% data = [time_dstb_record, time_research_record, time_annealing_record];
% 
% % 定义标签
% labels = {'dstb', 'research all', 'annealing'};
% 
% % 绘制箱线图
% figure;
% boxplot(data, 'Labels', labels);
% 
% % 添加坐标标签
% ylabel('运行时间 (秒)');
% title('三种算法运行时间对比 (蒙特卡洛模拟)');
% grid on;
% set(gca, 'YScale', 'log');

%% 算法比较：(近似和谱效)集中式zfs算法，分布式与集中式模拟退火吞吐量cdf图

% error1 = mean(tp_dstb_apprecord./tp_zfsTurns_apprecord)  
% %                 M=64 96% M=16 95% M=8 95%   M=4 97%
% % 1.5倍惩罚系数时          M=16 96.6% 
% error2 = mean(tp_dstb_apprecord./tp_zfsMax_apprecord)     
% %                 M=64 99% M=16 98% M=8 98%   M=4 100%
% % 1.5倍惩罚系数时          M=16 98.7% 
% 
% figure;
% hold on;
% 
% h1 = cdfplot(tp_annealing_apprecord);
% h2 = cdfplot(tp_dstb_apprecord);
% h3 = cdfplot(tp_zfsTurns_apprecord);
% h4 = cdfplot(tp_zfsMax_apprecord);
% 
% set(h1,'LineStyle', '-.', 'Color', 'b','LineWidth', 2)
% set(h2,'LineStyle', '-.', 'Color', 'k','LineWidth', 2)
% set(h3,'LineStyle', '-.', 'Color', 'r','LineWidth', 2)
% set(h4,'LineStyle', '-', 'Color', 'r','LineWidth', 2)
% 
% title('');
% ylabel('CDF');
% xlabel('SSE [bps/Hz]');
% legend({'annealing', 'dstb','zfsInTurns','zfsMaxChoose'}, 'Location', 'best');
% set(gca, 'fontname', 'times new roman', 'fontsize', 12);
% grid on; box on;

%% 

