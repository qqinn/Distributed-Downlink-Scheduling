clear;
clc;

%% 小区配置
nof_rru = 4;
nof_ant_per_rru = 8;

nof_ue = 32;
nof_ue_g1 = 16;
nof_ant_per_ue = 1;

cell_radius = 200;          % meter


%% NR参数配置

fftSize = 4096;             % FFT大小
subcarrierSpacing = 30e3;   % 子载波间隔 (Hz)
sampleRate = fftSize * subcarrierSpacing; % 采样率

nof_rbg = 18;
nof_rb_per_rbg = 12;
nof_re_per_rb = 12;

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



%% Monte carlo

ntrials = 2;

layer_nums = 2:nof_ue;

errapp_records = cell(ntrials, 1);
errtru_records = cell(ntrials, 1);
noiapp_records = cell(ntrials, 1);
noitru_records = cell(ntrials, 1);
sinr_deviation_records = cell(ntrials, 1);

for i_trial = 1:ntrials

    % generate locations of each UE and each RRU
    [rru_pos, ue_pos] = set_bg(nof_rru, nof_ue, cell_radius);

    % compute distances between UEs and RRUs:    nof_ue  x   nof_rru
    d_ue_rru = sqrt((ue_pos(:,1)-rru_pos(:,1)').^2 + (ue_pos(:,2)-rru_pos(:,2)').^2);

    % a simple large-scale fading model
    pow_lsf_db = 28.0 + 22 * log10(d_ue_rru) + 20 * log10(centerFrequency/1e9) +...
        shadow_fading * randn(nof_ue, nof_rru);

    pow_lsf = 10 .^ ( -pow_lsf_db / 10);

    % different RRU has different IPN at each RBG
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
        H_freq_comp(i_rbg, :, :, :, :) = mean(H_freq((i_rbg-1) * nof_re_per_rbg + 1: ...
            i_rbg * nof_re_per_rbg, :, :, :, :), 1);

        for i_ue = 1:nof_ue
            for i_rru = 1:nof_rru
                temp = abs(H_freq_comp(i_rbg, :, :, i_ue, i_rru)).^2;
                H_freq_ls(i_rbg, i_ue, i_rru) = mean(temp(:));
            end
        end
    end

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
    pow_tx_g1 = pow_tx(1:nof_ue_g1);
    pow_tx_g2 = pow_tx(nof_ue_g1+1:nof_ue);

    % re-arrange channel matrix: ant_ue x ue x ant_rru x rru x rbg
    H_f_comp = permute(H_freq_comp, [2 4 3 5 1]);

  
    %% 近似干扰与真实干扰对比
    errapp = zeros(nof_rbg, nof_ue_g1);
    errtru = zeros(nof_rbg, nof_ue_g1);
    for i_rbg = 1:nof_rbg
        H_ls_temp = squeeze(H_freq_ls(i_rbg, :, :));                        % nof_ue x nof_rru
        H_ls_temp_g1 = H_ls_temp(1:nof_ue_g1, :);
        H_ls_temp_g2 = H_ls_temp((nof_ue_g1+1):nof_ue, :);

        tempp = zeros(nof_ue_g1,1);

        for k=1:nof_ue_g1
            temp = H_ls_temp_g1(k,:).* H_ls_temp_g2;
            temp = sum(pow_tx_g2.*sum(temp./(noise_var(i_rbg, :).^2), 2), 1);
            tempp(k) = temp;
        end

        errapp(i_rbg, :) = sum(H_ls_temp_g1./noise_var(i_rbg, :),2).^(-2).*tempp/nof_ant_per_rru;         



        % re-arrange channel matrix: (ant_ue x ue) x (ant_rru x rru)
        H_temp = H_f_comp(:, :, :, :, i_rbg);
        H_temp = reshape(H_temp, [nof_ant_per_ue * nof_ue , nof_ant_per_rru * nof_rru]);
        H_temp_g1 = H_temp(1:nof_ue_g1, :).';
        H_temp_g2 = H_temp((nof_ue_g1+1):nof_ue, :).';

%         W = (H_temp_g1' * (diag(repelem(noise_var(i_rbg, :), nof_ant_per_rru))\ H_temp_g1)) \ H_temp_g1' / diag(repelem(noise_var(i_rbg, :), nof_ant_per_rru));  
%         
%         errtru_temp = zeros(nof_ue-nof_ue_g1,1);
%         for k = 1:nof_ue_g1
%             for k_ = 1:(nof_ue-nof_ue_g1)
%             errtru_temp(k_) = pow_tx_g2(k_) * abs(W(k,:) * H_temp_g2(:,k_)).^2;      
%             end
%             errtru(i_rbg, k) = sum(iefftru_temp(k_),1);
%         end

        errtru_temp = (H_temp_g1' * (diag(repelem(noise_var(i_rbg, :), nof_ant_per_rru))\H_temp_g1))...
                       \ H_temp_g1' * (diag(repelem(noise_var(i_rbg, :), nof_ant_per_rru))\H_temp_g2)...
                       * diag(pow_tx_g2)...
                       * H_temp_g2' * (diag(repelem(noise_var(i_rbg, :), nof_ant_per_rru))'\H_temp_g1)...
                       / (H_temp_g1' * (diag(repelem(noise_var(i_rbg, :), nof_ant_per_rru))'\H_temp_g1));

        for k = 1:nof_ue_g1
            errtru(i_rbg, k) = abs(errtru_temp(k,k));
        end

    end

    errapp_records{i_trial,1} = errapp;
    errtru_records{i_trial,1} = errtru;
    

    %% 近似噪声与真实噪声对比
    noiapp = zeros(nof_rbg, nof_ue_g1);
    noitru = zeros(nof_rbg, nof_ue_g1);
    for i_rbg = 1:nof_rbg
        H_ls_temp = squeeze(H_freq_ls(i_rbg, :, :));                        % nof_ue x nof_rru
        H_ls_temp_g1 = H_ls_temp(1:nof_ue_g1, :);
        H_ls_temp_g2 = H_ls_temp((nof_ue_g1+1):nof_ue, :);


        noiapp(i_rbg, :) = sum(H_ls_temp_g1./noise_var(i_rbg, :),2).^(-1)/nof_ant_per_rru;         


        % re-arrange channel matrix: (ant_ue x ue) x (ant_rru x rru)
        H_temp = H_f_comp(:, :, :, :, i_rbg);
        H_temp = reshape(H_temp, [nof_ant_per_ue * nof_ue , nof_ant_per_rru * nof_rru]);
        H_temp_g1 = H_temp(1:nof_ue_g1, :).';
        H_temp_g2 = H_temp((nof_ue_g1+1):nof_ue, :).';


        noitru_temp = inv(H_temp_g1' * (diag(repelem(noise_var(i_rbg, :), nof_ant_per_rru))\ H_temp_g1));  

        for k = 1:nof_ue_g1
            noitru(i_rbg, k) = abs(noitru_temp(k,k));
        end

    end

    noiapp_records{i_trial,1} = noiapp;
    noitru_records{i_trial,1} = noitru;

    %% sinr计算(db)
    sinr_app = 10*log10(pow_tx_g1'./(errapp + noiapp)); 
    sinr_tru = 10*log10(pow_tx_g1'./(errtru + noitru));
    % sinr_app = 10*log10(errapp); 
    % sinr_tru = 10*log10(errtru);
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