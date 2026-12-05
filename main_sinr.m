clear all;
clc;

%% 小区配置
nof_rru = 8;
nof_rru_r1 = 4;             % 每组rru的数量
nof_ant_per_rru = 32;

nof_ue = 32;
nof_ue_g1 = 16;             % 每组用户的数量
nof_ant_per_ue = 1;

cell_radius = 200;          % meter

nof_edu = 1;

%% schedule 

nof_max_ue_per_rbg = 8;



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
P_RBG_TX_W = 10^((P_RBG_TX_dBm-30) / 10);                        % 平均分配到每个 RBG 的发射功率 (W)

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
ntrials =10;

sinr_deviation_records = cell(ntrials, 1);


for i_trial = 1:ntrials
    i_trial
    % generate locations of each UE and each RRU
    [rru_pos, ue_pos] = set_bg(nof_rru, nof_ue, cell_radius);
    % scatter(ue_pos(:,1),ue_pos(:,2));
    % hold on
    % scatter(rru_pos(:,1),rru_pos(:,2));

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

    %% SNR
    % 初始化 SNR 矩阵 [RBG x UE x RRU]
    snr_rbg_linear = zeros(nof_rbg, nof_ue, nof_rru);
    
    for i_rbg = 1:nof_rbg
        for i_ue = 1:nof_ue
            % 该 UE 在该 RBG 上的噪声功率
            current_noise = noise_var_zk(i_rbg, i_ue); 
            
            for i_rru = 1:nof_rru
                % 信号功率 = 该 RBG 的发射功率 * 该 RBG 的平均信道增益(已平方)
                sig_pow = P_RBG_TX_W * H_freq_ls(i_rbg, i_ue, i_rru);
            
                % 计算 SNR
                snr_rbg_linear(i_rbg, i_ue, i_rru) = sig_pow / current_noise;
            end
        end
    end

    % 转换为 dB 形式进行观察
    snr_rbg_db = 10 * log10(snr_rbg_linear);
    
    % 统计输出
    fprintf('--- RBG 级 SNR 统计 (Trial %d) ---\n', i_trial);
    fprintf('RBG SNR 均值: %.2f dB\n', mean(snr_rbg_db(:)));
    fprintf('RBG SNR 范围: [%.2f, %.2f] dB\n', min(snr_rbg_db(:)), max(snr_rbg_db(:)));

    %% 分组策略
    
    % 用户[平分到两个组中]:  1：nof_ue_g1为ucdu1的用户； (nof_ue_g1+1):nof_ue为ucdu2的用户
    % RRU[平分到两个组中]:  1：nof_rru_r1为ucdu1的rru； (nof_rru_r1+1):nof_rru为ucdu2的rru(每个ucdu设置一个edu)
    
    %% 近似干扰与真实干扰对比
    errapp = zeros(nof_rbg, nof_ue);
    errtru = zeros(nof_rbg, nof_ue);

    % 归一化系数
    c_2_g1Tr1_true = zeros(nof_rbg, 1);
    c_2_g2Tr2_true = zeros(nof_rbg, 1);
    c_2_g1Tr1_app = zeros(nof_rbg, 1);
    c_2_g2Tr2_app = zeros(nof_rbg, 1);

    % 真实干扰信号
    for i_rbg = 1 : nof_rbg
        % 得到每个ucdu的有效信号矩阵和干扰信号矩阵
        % 并合并矩阵为(ant_ue x ue)K x (ant_rru x rru)LM
        H_temp = H_f_comp(:, :, :, :, i_rbg);                   
        H_temp_g1Tr1 = H_temp(:, 1:nof_ue_g1, :, 1:nof_rru_r1);    
        H_temp_g1Tr1 = reshape(H_temp_g1Tr1, [nof_ant_per_ue * nof_ue_g1, nof_ant_per_rru * nof_rru_r1]);
        H_temp_g1Tr2 = H_temp(:, 1:nof_ue_g1, :, (nof_rru_r1+1):nof_rru);    
        H_temp_g1Tr2 = reshape(H_temp_g1Tr2, [nof_ant_per_ue * nof_ue_g1, nof_ant_per_rru * nof_rru_r1]);
        H_temp_g2Tr1 = H_temp(:, (nof_ue_g1+1):nof_ue, :, 1:nof_rru_r1);
        H_temp_g2Tr1 = reshape(H_temp_g2Tr1, [nof_ant_per_ue * nof_ue_g1, nof_ant_per_rru * nof_rru_r1]);
        H_temp_g2Tr2 = H_temp(:, (nof_ue_g1+1):nof_ue, :, (nof_rru_r1+1):nof_rru);
        H_temp_g2Tr2 = reshape(H_temp_g2Tr2, [nof_ant_per_ue * nof_ue_g1, nof_ant_per_rru * nof_rru_r1]);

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
        c_2_g1Tr1_true(i_rbg) = min(c_2_g1Tr1_l);
        c_2_g2Tr2_true(i_rbg) = min(c_2_g2Tr2_l);
        W_g1Tr1_true = W_g1Tr1* sqrt(c_2_g1Tr1_true(i_rbg));
        W_g2Tr2_true = W_g2Tr2* sqrt(c_2_g2Tr2_true(i_rbg));

        % 计算干扰信号(组1的用户k被组2所有rru干扰)
        for i_ue = 1:nof_ue_g1
            signal_Intf_g1Tr2 = H_temp_g1Tr2(i_ue,:)* W_g2Tr2_true; 
            errtru(i_rbg, i_ue) = norm(signal_Intf_g1Tr2)^2;  % 二范数平方得到功率
        end
        % 组2的用户k被组1所有rru干扰
        for i_ue = 1:nof_ue_g1
            signal_Intf_g2Tr1 = H_temp_g2Tr1(i_ue,:)* W_g1Tr1_true; 
            errtru(i_rbg, i_ue+nof_ue_g1) = norm(signal_Intf_g2Tr1)^2;
        end

    end

    % 近似干扰
    for i_rbg = 1 : nof_rbg
        % 得到各组RRU和UE之间的大尺度系数矩阵
        H_ls_temp = squeeze(H_freq_ls(i_rbg, :, :));
        H_temp_g1Tr1 = H_ls_temp(1:nof_ue_g1, 1:nof_rru_r1);  
        H_temp_g1Tr2 = H_ls_temp(1:nof_ue_g1, (nof_rru_r1+1):nof_rru); 
        H_temp_g2Tr1 = H_ls_temp((nof_ue_g1+1):nof_ue, 1:nof_rru_r1); 
        H_temp_g2Tr2 = H_ls_temp((nof_ue_g1+1):nof_ue, (nof_rru_r1+1):nof_rru); 
        
        % 计算大尺归一化系数 beta/(sum beta)^2
        beta_g1Tr1 = zeros(nof_ue_g1, nof_rru_r1);
        beta_g2Tr2 = zeros(nof_ue_g1, nof_rru_r1);
        for i_ue = 1 : nof_ue_g1
            for i_rru = 1 : nof_rru_r1
                beta_g1Tr1(i_ue, i_rru) = H_temp_g1Tr1(i_ue, i_rru)/ (sum(H_temp_g1Tr1(i_ue,:)).^2);
                beta_g2Tr2(i_ue, i_rru) = H_temp_g2Tr2(i_ue, i_rru)/ (sum(H_temp_g2Tr2(i_ue,:)).^2);
            end
        end

        % 计算近似归一化系数c^2
        c_2_g1Tr1_app(i_rbg) = nof_ant_per_rru* min(P_RBG_TX_W./sum(beta_g1Tr1));
        c_2_g2Tr2_app(i_rbg) = nof_ant_per_rru* min(P_RBG_TX_W./sum(beta_g2Tr2));
        
        % 干扰计算(组1的用户k被组2所有rru干扰)
        for i_ue = 1:nof_ue_g1
            temp1 = H_temp_g2Tr2* H_temp_g1Tr2(i_ue,:)'; %K*1
            temp2 = nof_ant_per_rru.* (sum(H_temp_g2Tr2,2).^2); %K*1
            errapp(i_rbg, i_ue) = c_2_g2Tr2_app(i_rbg)* sum(temp1./temp2);
        end
        % 组2的用户k被组1所有rru干扰
        for i_ue = 1:nof_ue_g1
            temp1 = H_temp_g1Tr1* H_temp_g2Tr1(i_ue,:)'; %K*1
            temp2 = nof_ant_per_rru.* (sum(H_temp_g1Tr1,2).^2); %K*1
            errapp(i_rbg, i_ue+nof_ue_g1) = c_2_g1Tr1_app(i_rbg)* sum(temp1./temp2);
        end

    end

    
    %% 有效信号
    % 表达式中，有效信号都用归一化系数表示，可以直接用刚刚求出的真实和近似归一化系数
    sigapp = zeros(nof_rbg, nof_ue);
    sigtru = zeros(nof_rbg, nof_ue);

    for i_rbg = 1 : nof_rbg
        sigapp(i_rbg,1:nof_ue_g1) = ones(1,nof_ue_g1) * c_2_g1Tr1_app(i_rbg);
        sigapp(i_rbg,(nof_ue_g1+1):nof_ue) = ones(1,nof_ue_g1) * c_2_g2Tr2_app(i_rbg);
        sigtru(i_rbg,1:nof_ue_g1) = ones(1,nof_ue_g1) * c_2_g1Tr1_true(i_rbg);
        sigtru(i_rbg,(nof_ue_g1+1):nof_ue) = ones(1,nof_ue_g1) * c_2_g2Tr2_true(i_rbg);
    end

    %% 近似SINR 与 真实SINR 计算
    sinr_app = zeros(nof_rbg, nof_ue);
    sinr_tru = zeros(nof_rbg, nof_ue);

    sinr_app = sigapp./ (noise_var_zk + errapp);
    sinr_tru = sigtru./ (noise_var_zk + errtru);

    % 单位转为db
    sinr_app = 10*log10(sinr_app); 
    sinr_tru = 10*log10(sinr_tru);

    sinr_deviation_records{i_trial,1} = sinr_app - sinr_tru;

end

%% plot
sinr_deviation = []; 
for i_trial = 1:ntrials
    sinr_deviation = [sinr_deviation, sinr_deviation_records{i_trial,1}];
end
figure;
[pdf_values, error] = ksdensity(sinr_deviation(:));
plot(error, pdf_values, 'r-', 'LineWidth', 2);

title(['antperrru is : ', num2str(nof_ant_per_rru)]);
xlabel('SINR error (dB)');
ylabel('probability density function');
grid on;
box on;
set(gca, 'FontName', 'Times New Roman', 'FontSize', 14);