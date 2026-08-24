% Figure_4A
clear; clc; close all;

tspan = [0 20]; 
y0 = [0.1; 0.1; 0.1; 0.1; 0.1]; 
options = odeset('RelTol', 1e-6, 'AbsTol', 1e-8);

S1 = 0.1; 
S2 = 0.1; 
S3 = 0.1; 
GSK3b_conc = 50; 

[theta, A] = ode45(@(t,y) cell_cycle_model(t, y, S1, S2, S3), tspan, y0, options);

% Calculate dimensional concentrations (nM)
A_CDK_nM = A(:,1) .* GSK3b_conc;
A_Wnt_nM = A(:,2) .* GSK3b_conc;
A_APC_nM = A(:,3) .* GSK3b_conc;
A_p27_nM = A(:,4) .* GSK3b_conc;
A_E2F_nM = A(:,5) .* GSK3b_conc;

plot_idx = theta >= 15;
theta_lim = theta(plot_idx);

figure('Name', 'Figure 6A', 'Color', 'w', 'Position', [100, 100, 800, 500]);
plot(theta_lim, A_CDK_nM(plot_idx), 'k', 'LineWidth', 2); hold on;
plot(theta_lim, A_Wnt_nM(plot_idx), 'r', 'LineWidth', 2);
plot(theta_lim, A_APC_nM(plot_idx), 'b', 'LineWidth', 2);
plot(theta_lim, A_p27_nM(plot_idx), 'g', 'LineWidth', 2);
plot(theta_lim, A_E2F_nM(plot_idx), 'm', 'LineWidth', 2);

title('Core Cell Cycle Regulatory Proteins');
xlabel('Non-dimensional time (\theta)');
ylabel('Concentration (nM)');
legend('CDK', 'Wnt', 'APC/C', 'p27', 'E2F', 'Location', 'northeastoutside');
grid on;
% Create table of results
Results = table( ...
    theta, ...
    A_CDK_nM, ...
    A_Wnt_nM, ...
    A_APC_nM, ...
    A_p27_nM, ...
    A_E2F_nM, ...
    'VariableNames', {'Theta','CDK_nM','Wnt_nM','APC_nM','p27_nM','E2F_nM'});

function dAdtheta = cell_cycle_model(theta, A, S1, S2, S3)
    A_CDK = A(1); A_Wnt = A(2); A_APC = A(3); A_p27 = A(4); A_E2F = A(5);
    T = 24; n = 2;
    k_CDK = 6.0; k_dCDK = 6.0;
    k_Wnt = 6.0; k_dWnt = 1.0; k_pWnt = 0.5;
    k_APC = 1.0; k_dAPC = 0.1;

    x1 = (0.5 / (1 + S1 * A_E2F^n)) + (0.5 / (1 + S2 * A_Wnt^n));
    x2 = 1 / (1 + S3 * A_APC^n);

    Hill_CDK_Prod = (A_Wnt + A_E2F)^n / (1 + (A_Wnt + A_E2F)^n + (A_APC + A_p27)^n);
    Hill_Act      = A_CDK^n / (1 + A_CDK^n);

    dAdtheta = zeros(5,1);
    dAdtheta(1) = (k_CDK * Hill_CDK_Prod - k_dCDK * A_CDK) * T;
    dAdtheta(2) = (x1 * k_Wnt * Hill_Act - k_dWnt * A_Wnt + x1 * k_pWnt) * T;
    dAdtheta(3) = (x2 * k_APC * Hill_Act - k_dAPC * A_APC) * T;
    dAdtheta(4) =      ((1 - x2) * k_APC * T) * Hill_Act - k_dAPC * A_p27 * T;
    dAdtheta(5) = ((1 - x1) * k_Wnt * Hill_Act - k_dWnt * A_E2F + (1 - x1) * k_pWnt) * T;
end