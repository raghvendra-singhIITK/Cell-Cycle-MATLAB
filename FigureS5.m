%% Stochastic Analysis
clc; close all; clc

%% ========================================================================
%  CONFIGURATION
% ========================================================================
% Time settings
T_end = 50;           
dt = 0.001;
t_uniform = 0:dt:T_end;
num_timepoints = length(t_uniform);

% Simulation settings
numSims = 1000;        % Total simulations for statistics
numPlot = 5;          % Number of individual trajectories to plot
noise_strength = 0.02;% Sigma
rng(42);              % Seed for reproducibility

% Initial Conditions [CDK, Wnt, APC, p27, E2F]
X0 = [0.1; 0.1; 0.1; 0.1; 0.1];

%% ========================================================================
%  1. STOCHASTIC SIMULATIONS
% ========================================================================
fprintf('Running %d stochastic simulations with dt = %g...\n', numSims, dt);

all_X = zeros(5, num_timepoints, numSims);

for sim = 1:numSims
    % Initialize slightly randomly around X0
    X = max(X0 + 0.01 * randn(5,1), 0);
    X_traj = zeros(5, num_timepoints);
    X_traj(:,1) = X;
    
    for i = 2:num_timepoints
        dxdt = odes_E7(X);
        dW = sqrt(dt) * randn(5,1);
        X = X + dxdt * dt + noise_strength * dW;
        X = max(X, 0); % Reflecting boundary to prevent negative concentrations
        X_traj(:,i) = X;
    end
    all_X(:,:,sim) = X_traj;
end

% Calculate Mean for reference
mean_X = mean(all_X, 3);

%% ========================================================================
%  2. DETERMINISTIC REFERENCE
% ========================================================================
options = odeset('RelTol', 1e-6, 'AbsTol', 1e-8);
[t_ode, X_ode] = ode45(@(t,y) odes_E7(y), t_uniform, X0, options);
X_ode = X_ode'; 

%% ========================================================================
%  3. VISUALIZATION (5 Separate Figures)
% ========================================================================
var_names = {'CDK', 'Wnt', 'APC', 'p27', 'E2F'};

% Custom "Scientific" Color Palette (RGB)
custom_colors = [
    0.7686    0.2118    0.2980;  % Deep Raspberry (CDK)
    0.0000    0.5608    0.6275;  % Teal (Wnt)
    0.8039    0.5216    0.0000;  % Mustard Gold (APC)
    0.3412    0.2588    0.5412;  % Slate Purple (p27)
    0.1804    0.5451    0.3412   % Forest Green (E2F)
];

% deterministic color (Dark Grey)
det_color = [0.2 0.2 0.2];

for s = 1:5
    % Create a new figure for each variable
    figure('Name', ['Stochastic Analysis: ' var_names{s}], ...
           'Color', 'w', 'Position', [100+s*30, 100+s*30, 700, 500]);
    hold on;
    
    % Get the main color for this variable
    main_col = custom_colors(s,:);
    
    % 1. Plot Individual Stochastic Trajectories
    for k = 1:numPlot
        plot(t_uniform, all_X(s,:,k), '-', 'Color', [main_col, 0.35], ...
             'LineWidth', 1.2, 'HandleVisibility', 'off'); 
    end
    
    % Dummy plot for Legend
    plot(NaN, NaN, '-', 'Color', [main_col, 0.6], 'LineWidth', 1.2, ...
                   'DisplayName', 'Individual Stochastic Runs');
    
    % 2. Plot Stochastic Mean
    plot(t_uniform, mean_X(s,:), '-', 'Color', main_col, ...
         'LineWidth', 2.5, 'DisplayName', 'Stochastic Mean');
    
    % 3. Plot Deterministic Reference
    plot(t_uniform, X_ode(s,:), '--', 'Color', det_color, ...
         'LineWidth', 2.0, 'DisplayName', 'Deterministic ODE');

    % Styling
xlabel('Dimensionless Time (\theta)','FontSize',16);

ylabel(['A_{' var_names{s} '}'],'FontSize',16);

title(['Stochastic Dynamics of ' var_names{s} ''], 'FontSize',18);
    
    legend('Location', 'Best', 'FontSize', 12);
    grid off;
    set(gca, 'LineWidth', 1.5, 'FontSize', 12, 'Box', 'on');
    xlim([5 8]);

var_names = {'CDK','Wnt','APC','p27','E2F'};
end

%% ========================================================================
%  4. MODEL EQUATIONS
% ========================================================================
function dAdtheta = odes_E7(A)
    A_CDK = A(1); A_Wnt = A(2); A_APC = A(3); A_p27 = A(4); A_E2F = A(5);

    T = 24; n = 2;
    k_CDK = 6.0; k_dCDK = 6.0;
    k_Wnt = 6.0; k_dWnt = 1.0; k_pWnt = 0.5;
    k_APC = 1.0; k_dAPC = 0.1; S1 = 0.1; S2 = 0.1; S3 = 0.1;

    x1 = (0.5 / (1 + S1 * A_E2F^n)) + (0.5 / (1 + S2 * A_Wnt^n));
    x2 = 1 / (1 + S3 * A_APC^n);

    Hill_CDK_Prod = (A_Wnt + A_E2F)^n / (1 + (A_Wnt + A_E2F)^n + (A_APC + A_p27)^n);
    Hill_Act      = A_CDK^n / (1 + A_CDK^n);

    dAdtheta = zeros(5,1);
    dAdtheta(1) = (k_CDK * Hill_CDK_Prod - k_dCDK * A_CDK) * T;
    dAdtheta(2) = (x1 * k_Wnt * Hill_Act - k_dWnt * A_Wnt + x1 * k_pWnt) * T;
    dAdtheta(3) = (x2 * k_APC * Hill_Act - k_dAPC * A_APC) * T;
    dAdtheta(4) = ((1 - x2) * k_APC * T) * Hill_Act - k_dAPC * A_p27 * T;
    dAdtheta(5) = ((1 - x1) * k_Wnt * Hill_Act - k_dWnt * A_E2F + (1 - x1) * k_pWnt) * T;
end