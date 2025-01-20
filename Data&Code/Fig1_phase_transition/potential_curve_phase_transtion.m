% MATLAB script for plotting potential curves and state transitions

clear
clc
clf

% Define parameters
Re_gamma = -1; % Set Reγ < 0
Re_gamma_positive = 1; % Set Reγ < 0
Re_beta_negative = -1; % Reβ < 0 scenario
Re_beta_positive = 1; % Reβ > 0 scenario

% Define S_A range
S_A = linspace(-5, 5, 400);

% Potential energy curves
F_negative = -Re_beta_negative * S_A.^2 / 2 - Re_gamma * S_A.^3 / 3;
F_positive = -Re_beta_positive * S_A.^2 / 2 - Re_gamma * S_A.^3 / 3;
F_gamma_positive = -Re_beta_negative * S_A.^2 / 2 - Re_gamma_positive * S_A.^3 / 3;

% Create figure for potential energy curves
subplot(2,2,1)
plot(S_A, F_negative, 'k-', 'LineWidth', 2); hold on;
plot(S_A, F_positive, 'r-', 'LineWidth', 2);
%plot(S_A, F_gamma_positive, 'b-', 'LineWidth', 2);
xlabel('$S_A$', 'Interpreter', 'latex', 'FontSize', 16);
ylabel('potential energy', 'Interpreter', 'latex', 'FontSize', 16);
%title('Potential Energy Curves', 'Interpreter', 'latex', 'FontSize', 16);
legend({'Re$\beta =-1$', 'Re$\beta =1$'}, 'Interpreter', 'latex', 'FontSize', 16);
set(gca, 'FontSize', 16);
axis([-3 3 -2 4])
legend('boxoff')
legend('Location', 'best')
text(-3+6*0.05,-2+6*0.87,'(a)','FontSize', 16)


% State transition simulation for a rapid change in Reβ over time
% Define parameters
N = 2; % Assumed value for N, needs to be defined or provided
c = 100; % Initial condition constant c, needs to be defined or provided

% Time settings
time = linspace(0, 10, 400); % Time from 0 to 10 arbitrary units
% Calculate S_A(t) and |ψ|^2 using the given equations
S_A_t = zeros(size(time));
psi_square_t = zeros(size(time));

for i = 1:length(time)
    S_A_t(i) = (-Re_gamma / Re_beta_positive + c * exp((1-N) * Re_beta_positive * time(i))).^(1/(1-N));
    psi_square_t(i) = exp(2 * S_A_t(i));
end

% Create figure for state transition
subplot(2,2,2)
plot(time, S_A_t, 'k-', 'LineWidth', 2); hold on;
plot(time, psi_square_t, 'r-', 'LineWidth', 2); % Plotting |ψ|^2
xlabel('$t$', 'Interpreter', 'latex', 'FontSize', 16);
ylabel('order parameter', 'Interpreter', 'latex', 'FontSize', 16);
%title('State Transition Over Time', 'Interpreter', 'latex', 'FontSize', 16);
legend({'$S_A$', '$|\psi|^2$'}, 'Interpreter', 'latex', 'FontSize', 16);
set(gca, 'FontSize', 16);
legend('boxoff')
legend('Location', 'best')
axis([0 10 0 8])
text(0+10*0.05,0+8*0.87,'(b)','FontSize', 16)



% MATLAB script for plotting potential curves and state transitions
% Define parameters
Re_gamma = -1; % Set Reγ < 0
Re_gamma_positive = 1; % Set Reγ < 0
Re_beta_negative = -1; % Reβ < 0 scenario
Re_beta_positive = 1; % Reβ > 0 scenario

% Define S_A range
S_A = linspace(-5, 5, 400);
% Potential energy curves
F_negative = -Re_beta_negative * S_A.^2 / 2 - Re_gamma * S_A.^3 / 3;
F_positive = -Re_beta_negative * S_A.^2 / 2 - Re_gamma_positive * S_A.^3 / 3;

% Create figure for potential energy curves
subplot(2,2,3)
plot(S_A, F_negative, 'k-', 'LineWidth', 2); hold on;
plot(S_A, F_positive, 'r-', 'LineWidth', 2);
xlabel('$S_A$', 'Interpreter', 'latex', 'FontSize', 16);
ylabel('potential energy', 'Interpreter', 'latex', 'FontSize', 16);
%title('Potential Energy Curves', 'Interpreter', 'latex', 'FontSize', 16);
legend({'Re$\gamma = -1$', 'Re$\gamma = 1$'}, 'Interpreter', 'latex', 'FontSize', 16);
set(gca, 'FontSize', 16);
axis([-3 3 -2 4])
legend('boxoff')
legend('Location', 'best')
text(-3+6*0.05,-2+6*0.87,'(c)','FontSize', 16)


% State transition simulation for a rapid change in Reβ over time
% Define parameters
N = 2; % Assumed value for N, needs to be defined or provided
c = -1.01; % Initial condition constant c, needs to be defined or provided

% Time settings
time = linspace(0, 10, 10000); % Time from 0 to 10 arbitrary units
% Calculate S_A(t) and |ψ|^2 using the given equations
S_A_t = zeros(size(time));
psi_square_t = zeros(size(time));

for i = 1:length(time)
    S_A_t(i) = (-Re_gamma / Re_beta_positive + c * exp((1-N) * Re_beta_negative * time(i))).^(1/(1-N));
    psi_square_t(i) = exp(2 * S_A_t(i));
end



% Create figure for state transition
subplot(2,2,4)
%semilogy(time, -S_A_t, 'k-', 'LineWidth', 2); hold on;
plot(time, psi_square_t, 'r-', 'LineWidth', 2); % Plotting |ψ|^2
xlabel('$t$', 'Interpreter', 'latex', 'FontSize', 16);
ylabel('$|\psi|^2$', 'Interpreter', 'latex', 'FontSize', 16);
%title('State Transition Over Time', 'Interpreter', 'latex', 'FontSize', 16);
%legend({'$|\psi|^2$'}, 'Interpreter', 'latex', 'FontSize', 16);
set(gca, 'FontSize', 16);
% legend('boxoff')
% legend('Location', 'best')
hold on 
axis([0 10 0 1])
text(0+10*0.05,0+1*0.87,'(d)','FontSize', 16)

% subplot(2,2,2)
% plot(time, psi_square_t, 'b-', 'LineWidth', 2); % Plotting |ψ|^2

% Define the axes for the inset plot
% insetAx = axes('Position',[0.6 0.6 0.25 0.25]); % Position as [left bottom width height]
% plot(insetAx, time, S_A_t, 'k-', 'LineWidth', 2);
% xlabel(insetAx, '$t$', 'Interpreter', 'latex', 'FontSize', 12);
% ylabel(insetAx, '$S_A$', 'Interpreter', 'latex', 'FontSize', 12);
% title(insetAx, 'Inset: $S_A(t)$', 'Interpreter', 'latex', 'FontSize', 12);
% set(insetAx, 'FontSize', 12);


% 波函数的时间导数
t2=zeros(length(time)-1);
dpsisquaredt=t2;
for i = 2:1:length(time)
   t2(i-1)=(time(i-1)+time(i))/2;
   dpsisquaredt(i-1)=(psi_square_t(i)-psi_square_t(i-1))./(time(i)-time(i-1));
end
insetAx = axes('Position',[0.7 0.2 0.2 0.2]); % Position as [left bottom width height]
plot(t2, dpsisquaredt, 'k-', 'LineWidth', 2)
xlabel(insetAx, '$t$', 'Interpreter', 'latex', 'FontSize', 12);
ylabel(insetAx, '$d|\psi|^2/dt$', 'Interpreter', 'latex', 'FontSize', 12);
% set(insetAx, 'FontSize', 12);
% 
% % Optionally, adjust axis limits and ticks
% xlim(insetAx, [0 6]);
% ylim(insetAx, [0 0.8]);
