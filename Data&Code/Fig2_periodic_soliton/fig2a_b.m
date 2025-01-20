clc;
clf;
clear;

% 定义时间变量 t
t = linspace(-5, 15, 1000);

% 计算 (a) 中的过渡解
transitional_solution_1 = exp(1 - exp(-t));
transitional_solution_2 = exp(1 - exp(t));

% 计算 (b) 中的单脉冲孤立波
solitary_wave_symmetric = exp(1 - exp(-t) - exp(t));
solitary_wave_asymmetric = exp(1 - exp(-t) - 2*exp(t));


% 子图1: 过渡解
subplot(2,2,1);  % 两行一列的第二个位置
plot(t, transitional_solution_1, 'k-', 'LineWidth', 2); % 使用红色圆圈线型
hold on;
plot(t, transitional_solution_2, 'r-', 'LineWidth', 2); % 使用蓝色圆圈线型
hold off;
xlabel('$t-x/v$ (a.u.)', 'FontSize', 16, 'Interpreter', 'latex');
ylabel('$|\psi|$(a.u.)', 'FontSize', 16, 'Interpreter', 'latex');
legend({'$\exp(1-e^{-t})$', '$\exp(1-e^{t})$'}, 'FontSize', 14, 'Interpreter', 'latex', 'Location', 'northeast');
legend('boxoff')
set(gca, 'FontSize', 16);
axis tight;
text(-5+0.07*10,0.9*4,'(a)','FontSize',16)
axis([-5 5 0 4])

% 子图2: 对称与非对称孤立波
subplot(2,2,2);  % 两行一列的第一个位置
plot(t, solitary_wave_symmetric, 'k-', 'LineWidth', 2); % 使用红色圆圈线型
hold on;
plot(t, solitary_wave_asymmetric, 'r-', 'LineWidth', 2); % 使用蓝色圆圈线型
hold off;
xlabel('$t-x/v$(a.u.)', 'FontSize', 16, 'Interpreter', 'latex');
ylabel('$|\psi|$(a.u.)', 'FontSize', 16, 'Interpreter', 'latex');
legend({'$\exp(1-e^{-t}-e^{t}$)', '$\exp(1-e^{-t}-3e^{t})$'}, 'FontSize', 14, 'Interpreter', 'latex', 'Location', 'northeast');
legend('boxoff')
set(gca, 'FontSize', 16);
axis tight;
text(-3+0.07*10,0.9*0.4,'(b)','FontSize',16)
axis([-3 7 0 0.4])


