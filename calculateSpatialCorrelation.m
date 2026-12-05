function [R_tx, R_rx] = calculateSpatialCorrelation(txArray, rxArray, wavelength)
    % 计算空间相关矩阵 (基于Jakes模型)
    
    % 发射端相关矩阵
    d_tx = txArray * wavelength;  % 转换为实际距离
    R_tx = zeros(length(txArray));
    for m = 1:length(txArray)
        for n = 1:length(txArray)
            R_tx(m,n) = besselj(0, 2*pi*abs(d_tx(m)-d_tx(n))/wavelength);
        end
    end
    
    % 接收端相关矩阵
    d_rx = rxArray * wavelength;
    R_rx = zeros(length(rxArray));
    for m = 1:length(rxArray)
        for n = 1:length(rxArray)
            R_rx(m,n) = besselj(0, 2*pi*abs(d_rx(m)-d_rx(n))/wavelength);
        end
    end
end