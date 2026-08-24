% Figure 3B

clear; clc; close all;

%% -----------------------
theta_span = [0 50];   % non-dimensional time

%% -----------------------
% Initial activities
% -----------------------
A0 = [0.1 0.1 0.1];    % [A_Wnt, A_CDK, A_APC]

%% -----------------------
% Solve ODE system
% -----------------------
[theta, A] = ode45(@cell_cycle_B, theta_span, A0);

%% -----------------------
% Extract variables
% -----------------------
A_Wnt = A(:,1);
A_CDK = A(:,2);
A_APC = A(:,3);

%% =========================================
% Plot 3: A_CDK
% =========================================
figure;
plot(theta, A_CDK, 'r', 'LineWidth', 2);
xlabel('\theta');
ylabel('A_{CDK}');
xlim([10 12]); 
title('CDK Activity');
grid on;
hold on;

%% -----------------------
% Calculate period across two cycles (three troughs)
window_idx = (theta >= 10 & theta <= 17);
theta_window = theta(window_idx);
ACDK_window = A_CDK(window_idx);

% Find local minima using islocalmin 
min_indices = islocalmin(ACDK_window, 'MinProminence', 0.01);
trough_thetas = theta_window(min_indices);
trough_vals = ACDK_window(min_indices);

% Change the condition to look for at least 3 troughs
if length(trough_thetas) >= 3
    % 1. Plot vertical dotted lines at the first three troughs
    xline(trough_thetas(1), 'k:', 'LineWidth', 1.5);
    xline(trough_thetas(2), 'k:', 'LineWidth', 1.5); % Optional middle line
    xline(trough_thetas(3), 'k:', 'LineWidth', 1.5);
    
    % 2. Calculate the difference in theta across TWO periods (trough 1 to trough 3)
    delta_theta_two_cycles = trough_thetas(3) - trough_thetas(1);
    
    % 3. Add text to the plot showing the calculated difference
    % Position the text halfway between the first and third lines
    mid_x = (trough_thetas(1) + trough_thetas(3)) / 2;
    ylims = ylim;
    text_y = ylims(2) - 0.05 * (ylims(2) - ylims(1)); 
    
    label_str = sprintf('\\Delta\\theta = %.2f', delta_theta_two_cycles);
    text(mid_x, text_y, label_str, 'HorizontalAlignment', 'center', ...
        'FontSize', 12, 'FontWeight', 'bold', 'BackgroundColor', 'white', ...
        'EdgeColor', 'black');
else
    warning('Could not find three distinct troughs in the specified window.');
end

%% Helper Function
function dAdtheta = cell_cycle_B(theta, A)
dAdtheta = zeros(3,1);

%% -----------------------
% State variables
% -----------------------
A_Wnt = A(1);
A_CDK = A(2);
A_APC = A(3);

%% -----------------------
% Parameters
% -----------------------
T = 24;       
n = 2;        

k_Wnt  = 2*7.0;
k_dWnt = 2*1.0;
k_pWnt = 2*0.5;

k_CDK  = 2*6.0;
k_dCDK = 2*6.0;
k_pCDK = 2*0.0;

k_APC  = 2*1.0;
k_dAPC = 2*0.1;
k_pAPC = 2*0.0;

%% ----------------------------------------
% dA_Wnt / dθ
% ----------------------------------------
dAdtheta(1) = ...
    (k_Wnt  * T) * ( A_CDK^n / (1 + A_CDK^n) ) ...
  - (k_dWnt * T) * A_Wnt ...
  + (k_pWnt * T);

%% ----------------------------------------
% dA_CDK / dθ
% ----------------------------------------
dAdtheta(2) = ...
    (k_CDK  * T) * ( A_Wnt^n / (1 + A_Wnt^n + A_APC^n) ) ...
  - (k_dCDK * T) * A_CDK ...
  + (k_pCDK * T);

%% ----------------------------------------
% dA_APC / dθ
% ----------------------------------------
dAdtheta(3) = ...
    (k_APC  * T) * ( A_CDK^n / (1 + A_CDK^n) ) ...
  - (k_dAPC * T) * A_APC ...
  + (k_pAPC * T);

end
