%帮我撰写一个Matlab程序，用函数A exp⁡{[cos⁡(t/C)-1]/B^2}来自动拟合数据Ca2.CSV 的前两列，要求读取的时候数据转换为double形式（table2array），要求数据为红色圆圈，拟合曲线为蓝色，大家都是'LineWidth',2，fontsize, 16, x轴 Time(ps), y轴Calcium fluorescence signal

clc
clear

subplot(2,2,3)

% 导入数据
data = readtable('2009.csv');
% 将前两列转换成double类型
time_data = table2array(data(:, 1));
He_data = table2array(data(:, 2));

% 定义模型函数
% A exp{[cos(t/C)-1]/B^2}
modelFun = @(p, t) p(1) * exp((cos((t-p(4))./p(3)) - 1) ./ (p(2)^2));

% 初始参数猜测，这里需要你根据数据的实际情况进行调整
initialGuess = [2, 0.1, 0.2, 0]; % A, B, C, D (time shift)
lb = [4, 0.70, 0.08, 0.18]; % 下界
ub = [4, 0.70, 0.08, 0.18]; % 上界

% 创建lsqcurvefit选项
opts = optimoptions('lsqcurvefit', 'Display', 'off');

% 执行拟合
[p_fit, ~, ~, ~, output] = lsqcurvefit(modelFun, initialGuess, time_data, He_data, lb, ub, opts);

% 使用拟合参数计算拟合曲线
prex=-10:0.0001:10;
fitted_curve = modelFun(p_fit, prex);

% 绘制数据和拟合曲线
hold on; % 保持图形，以便在同一图上绘制多个数据集
plot(time_data-4.5, He_data/p_fit(1), 'ro', 'LineWidth', 1); % 绘制原始数据
plot(prex-4.5, fitted_curve/p_fit(1), 'k-', 'LineWidth', 1.5); % 绘制拟合曲线
hold off;



% 设置图形属性

% 构建拟合公式字符串
fitFormulaStr = sprintf('\\exp\\left(%.2f^{-2}\\left[\\cos\\left(\\frac{t-%.2f}{%.2f}\\right)-1\\right]\\right)', p_fit(2), p_fit(4), p_fit(3));xlabel('Time (optical cycle)', 'FontSize', 16, 'Interpreter', 'latex');
ylabel('relative intensity', 'FontSize', 16, 'Interpreter', 'latex');
legend('attosecond pulse data', ['$' fitFormulaStr '$'], 'Interpreter', 'latex', 'FontSize', 14);
set(gca, 'FontSize', 16); % 设置坐标轴字体大小
axis tight;
axis([0 2.5 0 1.5])
box on 
legend('boxoff')
text(0.07*2.5,1.35,'(c)','FontSize',16)

% 显示拟合参数
disp('Fitted parameters:');
disp(['A = ' num2str(p_fit(1))]);
disp(['B = ' num2str(p_fit(2))]);
disp(['C = ' num2str(p_fit(3))]);
disp(['D = ' num2str(p_fit(4))]);