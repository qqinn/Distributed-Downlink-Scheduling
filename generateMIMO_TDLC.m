function [H_freq, H_time] = generateMIMO_TDLC(fftSize, sampleRate, delaySpread, ...
                                     numTxAntennas, numRxAntennas, ...
                                     sqrt_R_tx, sqrt_R_rx, centerFrequency)
    % 生成MIMO TDL-C信道
    % 返回:
    %   H_freq: 频域信道矩阵 (numRx x numTx x fftSize)
    %   H_time: 时域信道矩阵 (numRx x numTx x maxDelay)
    
    % 3GPP TDL-C模型参数
    delays = [0, 0.1, 0.3, 0.5, 1.0, 1.5, 2.3, 3.7, 4.2, 4.9, 5.9] * 1e-9; % 秒
    powers = [-5.9, -7.9, -10.1, -10.9, -11.8, -13.2, -15.7, -17.1, -18.5, -19.8, -21.5]; % dB
    
    % 扩展延迟
    if delaySpread > 0
        scaleFactor = delaySpread / (delays(end) - delays(1));
        delays = delays * scaleFactor;
    end
    
    delaySamples = round(delays * sampleRate);
    maxDelay = max(delaySamples);
    
    % 生成空间相关的MIMO信道
    H_time = zeros(numRxAntennas, numTxAntennas, maxDelay+1);
    
    for tapIdx = 1:length(delays)
        % 转换为线性功率
        tapPower = 10^(powers(tapIdx)/10);
        
        
        % 生成相关MIMO信道矩阵 (Kronecker模型)
        H_tap = sqrt(tapPower) * (sqrt_R_rx * (randn(numRxAntennas, numTxAntennas) + ...
                1i*randn(numRxAntennas, numTxAntennas)) * sqrt_R_tx);
        
        % 放置到时延位置
        delayPos = delaySamples(tapIdx) + 1;
        if delayPos <= size(H_time,3)
            H_time(:,:,delayPos) = H_time(:,:,delayPos) + H_tap;
        end
    end
    
%     % 归一化信道能量
    channelEnergy = sum(abs(H_time(:)).^2);
    H_time = H_time / sqrt(channelEnergy);
    
    % 转换为频域
    H_freq = zeros(numRxAntennas, numTxAntennas, fftSize);
    for rx = 1:numRxAntennas
        for tx = 1:numTxAntennas
            H_freq(rx,tx,:) = fft(squeeze(H_time(rx,tx,:)), fftSize);
        end
    end


end


