%帮我撰写一个Matlab程序，用函数A exp⁡{[cos⁡(t/C)-1]/B^2}来自动拟合数据Ca2.CSV 的前两列，要求读取的时候数据转换为double形式（table2array），要求数据为红色圆圈，拟合曲线为蓝色，大家都是'LineWidth',2，fontsize, 16, x轴 Time(ps), y轴Calcium fluorescence signal

clc
clear

subplot(2,2,4)

% 导入数据
data = readtable('Ca2.CSV');
% 将前两列转换成double类型
time_data = table2array(data(:, 1));
ca2_data = table2array(data(:, 2));

% 定义模型函数
% A exp{[cos(t/C)-1]/B^2}
modelFun = @(p, t) p(1) * exp((cos((t-p(4))./p(3)) - 1) ./ (p(2)^2));

% 初始参数猜测，这里需要你根据数据的实际情况进行调整
initialGuess = [1, 0.1, 100, 200]; % A, B, C
lb=[0.97, 0.6, 93, 300];
ub=lb;

% lb=[0, 0, 0, 0];
% ub=[1000;1000;1000;1000;];

% 创建lsqcurvefit选项
opts = optimoptions('lsqcurvefit', 'Display', 'off');

% 执行拟合
[p_fit,~,~,~,output] = lsqcurvefit(modelFun, initialGuess, time_data, ca2_data, lb,ub, opts)

% 使用拟合参数计算拟合曲线
prex=0:1:8000;
fitted_curve = modelFun(p_fit, prex);

% 绘制数据和拟合曲线
hold on; % 保持图形，以便在同一图上绘制多个数据集
plot(time_data-1000, ca2_data/0.97, 'ro', 'LineWidth', 1); % 绘制原始数据
plot(prex, fitted_curve/0.97, 'k-', 'LineWidth', 1.5); % 绘制拟合曲线
hold off;

% 设置图形属性
legend('Ca$^{2+}$ fluorescence data','exp($0.6^{-2}$[cos$({t-300 \over 93})-1]$)','interpreter','latex','FontSize', 14)
legend('boxoff')
box on 
axis([0 5300 0 1.5])
xlabel('Time (ms)', 'FontSize', 16,'interpreter','latex');
ylabel('relative intensity', 'FontSize', 16,'interpreter','latex');
set(gca, 'FontSize', 16); % 设置坐标轴字体大小
%title('Calcium Signal Fit');
text(0.07*5300,1.35,'(d)','FontSize',16)

% 显示拟合参数
disp('Fitted parameters:');
disp(['A = ' num2str(p_fit(1))]);
disp(['B = ' num2str(p_fit(2))]);
disp(['C = ' num2str(p_fit(3))]);
disp(['D = ' num2str(p_fit(4))]);

