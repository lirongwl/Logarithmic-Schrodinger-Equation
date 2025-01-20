clear
clc

% 设置参数矩阵
InputPara = [
    1 + 1i*1.0, -1 + 1i*1.0, 1 - 1i*0.0436775,  0.0,    0.0, 201, 11/201,  0.0002, 5000, 150, 1, -3, 3; 
];

% 运行多组模拟
run_multiple_simulations(InputPara);

function run_multiple_simulations(InputPara)
    for i = 1:size(InputPara, 1)
        a = InputPara(i, 1);
        b = InputPara(i, 2);
        c = InputPara(i, 3);
        xc = InputPara(i, 4);
        yc = InputPara(i, 5);
        N = InputPara(i, 6);
        dx = InputPara(i, 7);
        dt = InputPara(i, 8);
        TplotN = InputPara(i, 9);
        tmax = InputPara(i, 10);
        trajectory = InputPara(i, 11);
        regime_lower = InputPara(i, 12);
        regime_upper = InputPara(i, 13);
        videoFilename = sprintf('Spiral_wave_Parameters_%d_%d_%d_%d_%d_%d_%d.avi', i, round(10*real(a)), round(10*imag(a)), round(10*real(b)), round(10*imag(b)), round(10*real(c)), round(10000000*imag(c)));
        run_SOLS_simulation(a, b, c, xc, yc, N, dx, dt, TplotN, tmax, trajectory, regime_lower, regime_upper, videoFilename);
    end
end

function run_SOLS_simulation(a, b, c, xc, yc, N, dx, dt, TplotN, tmax, trajectory, regime_lower, regime_upper, videoFilename)
    tic;

    x = (-(N-1)/2:(N-1)/2) * dx;
    y = (-(N-1)/2:(N-1)/2) * dx;
    [X, Y] = meshgrid(x, y);

    amplitude_data = [];
    phase_cosine_data = [];
    specific_point_x = -3;
    specific_point_y = -3;
    specific_point_index_x = round((specific_point_x - x(1)) / dx) + 1;
    specific_point_index_y = round((specific_point_y - y(1)) / dx) + 1;

    theta = angle((X-xc) + 1i*(Y-yc));
    A = (0.2+0.7*exp(-10./sqrt((X-xc).^2+(Y-yc).^2))) .* exp(1i*theta);

    videoWriter = VideoWriter(videoFilename);
    videoWriter.FrameRate = 15;
    open(videoWriter);
    fig = figure; set(fig, 'Color', 'white');

    spiral_tips_x = [];
    spiral_tips_y = [];

    % Time-stepping loop
    for t = 0:dt:tmax
        A_interior = A(2:end-1, 2:end-1);
        laplacian_A_interior = (...
            A(3:end, 2:end-1) + A(1:end-2, 2:end-1) + ...
            A(2:end-1, 3:end) + A(2:end-1, 1:end-2) - ...
            4 * A_interior) / dx^2;

        laplacian_A = zeros(size(A));
        laplacian_A(2:end-1, 2:end-1) = laplacian_A_interior;

        laplacian_A(1, :) = laplacian_A(2, :);
        laplacian_A(end, :) = laplacian_A(end-1, :);
        laplacian_A(:, 1) = laplacian_A(:, 2);
        laplacian_A(:, end) = laplacian_A(:, end-1);

        A = A + dt * (a * laplacian_A + b * log(abs(A).^2).*A + c * (log(abs(A).^2)).^2 .* A);

        amp = abs(A(specific_point_index_y, specific_point_index_x));
        phs_cos = cos(angle(A(specific_point_index_y, specific_point_index_x)));
        amplitude_data(end+1) = amp;
        phase_cosine_data(end+1) = phs_cos;

        if mod(t, TplotN*dt) == 0
            subplot(2,1,1);
            imagesc(x, y, abs(A), [0, 1.3]);
            hold on;
            contour(x, y, abs(A), 8, 'LineColor', 'k');
            hold off;
            axis square; colorbar('Limits', [0, 1.3]); title(['Magnitude of A at t = ', num2str(t)]);

            subplot(2,1,2);
            imagesc(x, y, angle(A), [-pi, pi]);
            hold on;
            contour(x, y, angle(A), 8, 'LineColor', 'w');
            hold off;
            axis square; colorbar('Limits', [-pi, pi]); title(['Phase of A at t = ', num2str(t)]);

            drawnow;

            if ismember(t, [0, 20, 80, 100, 135])
                savefig(sprintf('Figure_at_t=%.1f.fig', t));
            end

            frame = getframe(fig);
            writeVideo(videoWriter, frame);
        end
    end

    excelFilename = [videoFilename(1:end-4), '.xlsx'];
    T = table((0:dt:t)', amplitude_data', phase_cosine_data', 'VariableNames', {'Time', 'Amplitude', 'Cosine_Phase'});
    writetable(T, excelFilename);
    disp(['Data saved to Excel file ', excelFilename]);

    close(videoWriter);
    disp(['Simulation video saved as ', videoFilename]);

    toc; % End timing and print duration
end