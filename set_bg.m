% generate random locations of each AP and UE
% ap_num: number of AP
% user_num: number of UE
% r: radius of a cell

function [ap_pos, user_pos] = set_bg(ap_num, user_num, r)
    % 初始化矩阵
    ap_pos = zeros(ap_num, 2);
    user_pos = zeros(user_num, 2);
    
    % 分割数量：前一半给左边，后一半给右边
    half_ap = floor(ap_num / 2);
    half_user = floor(user_num / 2);

    %% 1. 生成 RRU (ap_pos)
    % 生成左半边 (x < 0)
    i = 1;
    while i <= half_ap
        x_val = rand * r - r;      % x 范围 [-r, 0]
        y_val = rand * 2 * r - r;  % y 范围 [-r, r]
        pos = [x_val, y_val];
        if (norm(pos)^2 < r^2)
            ap_pos(i, :) = pos;
            i = i + 1;
        end
    end
    
    % 生成右半边 (x > 0)
    while i <= ap_num
        x_val = rand * r;          % x 范围 [0, r]
        y_val = rand * 2 * r - r;  % y 范围 [-r, r]
        pos = [x_val, y_val];
        if (norm(pos)^2 < r^2)
            ap_pos(i, :) = pos;
            i = i + 1;
        end
    end

    %% 2. 生成 UE (user_pos)
    % 生成左半边 (x < 0)
    i = 1;
    while i <= half_user
        x_val = rand * r - r;      % x 范围 [-r, 0]
        y_val = rand * 2 * r - r;  % y 范围 [-r, r]
        pos = [x_val, y_val];
        if (norm(pos)^2 < r^2)
            user_pos(i, :) = pos;
            i = i + 1;
        end
    end
    
    % 生成右半边 (x > 0)
    while i <= user_num
        x_val = rand * r;          % x 范围 [0, r]
        y_val = rand * 2 * r - r;  % y 范围 [-r, r]
        pos = [x_val, y_val];
        if (norm(pos)^2 < r^2)
            user_pos(i, :) = pos;
            i = i + 1;
        end
    end
end

% function [ap_pos, user_pos] = set_bg(ap_num, user_num, r)
% 
%     ap_pos = zeros(ap_num,2);
%     user_pos = zeros(user_num,2);
% 
%     i = 1;
%     while i<=ap_num
%         x = rand(1,2)*2*r - r;
%         if ( norm(x)^2 < r^2 )
%             ap_pos(i,:)=x;
%             i=i+1;
%         end
%     end
% 
%     i=1;
%     while i<=user_num
%         x = rand(1,2)*2*r - r;
%         if ( norm(x)^2 < r^2 )
%             user_pos(i,:)=x;
%             i=i+1;
%         end
%     end
% 
% end
