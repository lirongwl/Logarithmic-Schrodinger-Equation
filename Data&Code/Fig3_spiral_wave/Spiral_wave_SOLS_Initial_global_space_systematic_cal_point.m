
clear
clc


% 设置参数矩阵，每行代表一组参数 a, b, c, xc,yc, N, dx, dt, TplotN, tmax, trajectory, regime 前三个是模型参数，后两个是中心坐标
InputPara = [

1 + 1i*1.0, -1 + 1i*1.0, 1 - 1i*0.0436775,  0.0,    0.0, 201, 11/201,  0.0002, 5000, 150, 1, -3, 3;     %跟实验对比 
];

% 运行多组模拟
run_multiple_simulations(InputPara);


function run_multiple_simulations(InputPara)
    for i = 1:size(InputPara, 1)
        a = InputPara(i, 1);
        b = InputPara(i, 2);
        c = InputPara(i, 3);
        xc= InputPara(i, 4);
        yc= InputPara(i, 5);
         N= InputPara(i, 6);
        dx= InputPara(i, 7);
        dt= InputPara(i, 8);
        TplotN=InputPara(i, 9);
        tmax=InputPara(i, 10);
        trajectory=InputPara(i, 11);
        regime_lowwer=InputPara(i, 12);
        regime_upper=InputPara(i, 13);
        videoFilename = sprintf('Spiral_wave_Parameters_%d_%d_%d_%d_%d_%d_%d.avi', i, round(10*real(a)), round(10*imag(a)), round(10*real(b)), round(10*imag(b)), round(10*real(c)), round(10000000*imag(c)));
        run_SOLS_simulation(a, b, c, xc, yc, N, dx, dt, TplotN, tmax, trajectory, regime_lowwer, regime_upper, videoFilename);
    end
end

function run_SOLS_simulation(a, b, c, xc, yc, N, dx, dt, TplotN, tmax, trajectory, regime_lowwer, regime_upper,  videoFilename)
    tic;  % 开始计时

    % Spatial grid in x and y
    x = (-(N-1)/2:(N-1)/2) * dx;
    y = (-(N-1)/2:(N-1)/2) * dx;
    [X, Y] = meshgrid(x, y);

% 在函数run_SOLS_simulation的开始处添加
amplitude_data = []; % 存储振幅数据
phase_cosine_data = []; % 存储相位余弦数据
specific_point_x = -3; % 选择的特定点x坐标
specific_point_y = -3; % 选择的特定点y坐标
% 计算特定点在网格中的索引
specific_point_index_x = round((specific_point_x - x(1)) / dx) + 1;
specific_point_index_y = round((specific_point_y - y(1)) / dx) + 1;


    % Initial conditions with a topological defect
    theta = angle((X-xc) + 1i*(Y-yc));
    A = (0.2+0.7*exp(-10./sqrt((X-xc).^2+(Y-yc).^2))) .* exp(1i*theta);

    % Prepare the video writer
    videoWriter = VideoWriter(videoFilename);
    videoWriter.FrameRate = 15; % Set the frame rate
    open(videoWriter);
    fig = figure; set(fig, 'Color', 'white');


    % Initialize the spiral tip trajectory storage
spiral_tips_x = [];
spiral_tips_y = [];


% Time-stepping loop
for t = 0:dt:tmax
% no-flux boundary condition /  Neumann boundary condition   
    % Compute the Laplacian in real space with no-flux boundary conditions
    % Using matrix operations for interior points
    A_interior = A(2:end-1, 2:end-1);
    laplacian_A_interior = (...
        A(3:end, 2:end-1) + A(1:end-2, 2:end-1) + ...  % vertical neighbors
        A(2:end-1, 3:end) + A(2:end-1, 1:end-2) - ...  % horizontal neighbors
        4 * A_interior) / dx^2;
    
    % Initialize laplacian_A with interior values
    laplacian_A = zeros(size(A));
    laplacian_A(2:end-1, 2:end-1) = laplacian_A_interior;
    
    % No-flux boundaries using matrix indexing
    laplacian_A(1, :) = laplacian_A(2, :);      % Top boundary
    laplacian_A(end, :) = laplacian_A(end-1, :); % Bottom boundary
    laplacian_A(:, 1) = laplacian_A(:, 2);       % Left boundary
    laplacian_A(:, end) = laplacian_A(:, end-1); % Right boundary
    
    % Update the field A using the Euler method

    % 换成二阶项
    A = A+dt*(a*laplacian_A+b*log(abs(A).^2).*A+c*(log(abs(A).^2)).^2 .* A);

    % 更新完场A后，提取(-3, -3)点的振幅和相位
amp = abs(A(specific_point_index_y, specific_point_index_x)); % 提取振幅
phs_cos = cos(angle(A(specific_point_index_y, specific_point_index_x))); % 提取相位的余弦值
% 将数据存入数组
amplitude_data(end+1) = amp;
phase_cosine_data(end+1) = phs_cos;

    % Visualization
    if mod(t, TplotN*dt) == 0 % Update the plot every 0.002 time units
        % Magnitude plot with contour lines
        % Create a figure for the plots
        subplot(2,2,1);
        imagesc(x, y, abs(A));
        hold on; % Keep the image, add contours
        contour(x, y, abs(A), 8, 'LineColor', 'k'); % Add 8 contour lines with black color
        
        axis square; colorbar('Limits', [0, 1.3]); title('Magnitude of A');

        % Find the spiral tip by locating the maximum gradient in magnitude
        % Define the search range for x and y
        x_indices = x >= regime_lowwer & x <= regime_upper;
        y_indices = y >= regime_lowwer & y <= regime_upper;
        % Find the gradient in the entire region
        [grad_mag, ~] = gradient(abs(A));   
        % Set the gradient magnitude to zero outside the search range
        grad_mag(~y_indices, :) = 0;
        grad_mag(:, ~x_indices) = 0;
        % Find the maximum gradient within the limited region
        [~, max_idx] = max(grad_mag(:));    
        % Convert the index to x and y coordinates
        [tip_y, tip_x] = ind2sub(size(A), max_idx);
        % Store the tip positions for trajectory
        spiral_tips_x(end+1) = x(tip_x);
        spiral_tips_y(end+1) = y(tip_y);
%       if trajectory==1
        % Plot the current tip position
        plot(x(tip_x), y(tip_y), 'r.');
        % Plot the trajectory of the tip
        plot(spiral_tips_x, spiral_tips_y, 'r');
%         else
%         end
        hold off;

        % Determine the maximum magnitude for color scaling
        max_magnitude = max(abs(A), [], 'all');
        if ~isnan(max_magnitude) && max_magnitude > 0
            caxis([0, max_magnitude]); % Fix color axis for magnitude
        end
        title(['Magnitude of A at t = ', num2str(t)]);
        
        % Phase plot with contour lines
        subplot(2,2,3);
        imagesc(x, y, angle(A));
        hold on; % Keep the image, add contours
        contour(x, y, angle(A), 8, 'LineColor', 'w'); % Add 8 contour lines with white color
        hold off;
        axis square; colorbar('Limits', [-pi, pi]); title('Phase of A');
        title(['Phase of A at t = ', num2str(t)]);
 
        hold on 

% 在绘图部分添加两个新的子图
subplot(2,2,2); % 第三张子图
plot(0:TplotN*dt:t, amplitude_data(1:TplotN:t/dt+1), 'b.-'); % 动态绘制振幅变化
xlabel('Time');
ylabel('Amplitude');
title('Amplitude at (-3, -3)');

subplot(2,2,4); % 第四张子图
plot(0:dt:t, phase_cosine_data, 'r.-'); % 动态绘制相位余弦变化
xlabel('Time');
ylabel('Cosine of Phase');
title('Cosine of Phase at (-3, -3)');

drawnow; % 确保图形更新

            if ismember(t, [0, 20, 80, 100, 135])
                savefig(sprintf('Figure_at_t=%.1f.fig', t));
            end

        % 显示参数
        str = sprintf('a = %.2f + %.2fi, b = %.2f + %.2fi, c = %.2f + %.2fi', real(a), imag(a), real(b), imag(b), real(c), imag(c));
        text(10, 10, str, 'Color', 'white'); % 根据需要调整位置和颜色
        
        % Capture the frame for the video
        set(fig, 'Position', [100 100 980 735]); % 设置图形窗口的位置和大小
        frame = getframe(fig);
        % Write the frame to the video
        writeVideo(videoWriter, frame);
    end
end

% 在函数run_SOLS_simulation的末尾添加
% 模拟结束后，保存数据到Excel文件
excelFilename = [videoFilename(1:end-4), '.xlsx']; % 从视频文件名创建Excel文件名
% 创建表格并保存数据
T = table((0:dt:t)', amplitude_data', phase_cosine_data', 'VariableNames', {'Time', 'Amplitude', 'Cosine_Phase'});
writetable(T, excelFilename);
disp(['Data saved to Excel file ', excelFilename]);

    % Close the video file
    close(videoWriter);
    disp(['Simulation video saved as ', videoFilename]);

    toc;  % 结束计时并打印时间
end


