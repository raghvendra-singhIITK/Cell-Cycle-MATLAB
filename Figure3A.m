% Figure 3A

clear; clc; close all,

%% -----------------------
theta_span = [0 50];   % non-dimensional time

%% -----------------------
% Initial activities
% -----------------------
A0 = [0.1 0.1 0.1];    % [A_Wnt, A_CDK, A_APC]

%% -----------------------
% Solve ODE system
% -----------------------
[theta, A] = ode45(@cell_cycle_A, theta_span, A0);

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
% Calculate period between one cycle (two trough)
window_idx = (theta >= 10 & theta <= 17);
theta_window = theta(window_idx);
ACDK_window = A_CDK(window_idx);

% Find local minima using islocalmin 
% 'MinProminence' is used to ignore tiny numerical integration artifacts from ode45
min_indices = islocalmin(ACDK_window, 'MinProminence', 0.01);
trough_thetas = theta_window(min_indices);
trough_vals = ACDK_window(min_indices);

if length(trough_thetas) >= 2
    % 1. Plot vertical dotted lines at the first two troughs
    % Using 'k:' for a black dotted line
    xline(trough_thetas(1), 'k:', 'LineWidth', 1.5);
    xline(trough_thetas(2), 'k:', 'LineWidth', 1.5);
    
    % 2. Calculate the difference in theta
    delta_theta = trough_thetas(2) - trough_thetas(1);
    
    % 3. Add text to the plot showing the calculated difference
    mid_x = (trough_thetas(1) + trough_thetas(2)) / 2;
    ylims = ylim;
    text_y = ylims(2) - 0.05 * (ylims(2) - ylims(1)); 
    
    label_str = sprintf('\\Delta\\theta = %.2f', delta_theta);
    text(mid_x, text_y, label_str, 'HorizontalAlignment', 'center', ...
        'FontSize', 12, 'FontWeight', 'bold', 'BackgroundColor', 'white', ...
        'EdgeColor', 'black');
else
    warning('Could not find two distinct troughs in the specified window.');
end

%% Helper Function
function dAdtheta = cell_cycle_A(theta, A)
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
k_Wnt  = 7.0;
k_dWnt = 1.0;
k_pWnt = 0.5;

k_CDK  = 6.0;
k_dCDK = 6.0;
k_pCDK = 0.0;

k_APC  = 1.0;
k_dAPC = 0.1;
k_pAPC = 0.0;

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