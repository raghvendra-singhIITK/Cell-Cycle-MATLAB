% Sensitivity Analysis

clear; clc; close all;
% Set global font to Times New Roman
set(groot, 'defaultAxesFontName', 'Times New Roman');
set(groot, 'defaultTextFontName', 'Times New Roman');
%% ========================================================================
%  CONFIGURATION
% ========================================================================
perturbation = 0.01;   % 1% perturbation
sim_time = 200;        % Long simulation to ensure stable limit cycle
transient_time = 100;  % Time to discard
state_idx = 1;        

%% ========================================================================
%  1. DEFINE NOMINAL PARAMETERS
% ========================================================================
% Strengths
P.S1 = 0.1; 
P.S2 = 0.1; 
P.S3 = 0.1;

% Kinetic Parameters
P.k_CDK  = 6.0;   
P.k_dCDK = 6.0;

P.k_Wnt  = 6.0;  
P.k_dWnt = 1.0;
P.k_pWnt = 0.5;

P.k_APC  = 1.0;   
P.k_dAPC = 0.1;

% List of fields to iterate over
param_names = fieldnames(P);
n_params = length(param_names);

%% ========================================================================
%  2. CALCULATE BASELINE (NOMINAL) METRICS
% ========================================================================
fprintf('Calculating Baseline Metrics...\n');
[T_nom, Amp_nom] = get_metrics(P, sim_time, transient_time, state_idx);

if isnan(T_nom)
    error('Baseline model does not oscillate! Check nominal parameters.');
end

fprintf('Baseline Period: %.2f theta\n', T_nom);
fprintf('Baseline Amplitude: %.4f\n', Amp_nom);
fprintf('---------------------------------------------------\n');

%% ========================================================================
%  3. SENSITIVITY LOOP
% ========================================================================
sens_Period = zeros(n_params, 1);
sens_Amp    = zeros(n_params, 1);

fprintf('%-15s | %-10s | %-10s\n', 'Parameter', 'S_Period', 'S_Amp');
fprintf('---------------------------------------------------\n');

for i = 1:n_params
    p_name = param_names{i};
    p_val_nom = P.(p_name);
    
    % --- Attempt 1: Positive Perturbation (+1%) ---
    direction = 1;
    P_test = P;
    P_test.(p_name) = p_val_nom * (1 + perturbation);
    
    [T_new, Amp_new] = get_metrics(P_test, sim_time, transient_time, state_idx);
    
    % --- Attempt 2: Negative Perturbation (-1%) if Positive fails ---
    if isnan(T_new)
        direction = -1;
        P_test = P;
        P_test.(p_name) = p_val_nom * (1 - perturbation);
        [T_new, Amp_new] = get_metrics(P_test, sim_time, transient_time, state_idx);
    end
    
    % --- Calculate Sensitivity ---
    if isnan(T_new)
        % If both directions fail, the parameter is extremely fragile
        sens_Period(i) = 0; 
        sens_Amp(i)    = 0;
        warning('Oscillation lost for %s in both directions!', p_name);
    else
        % Formula: S = (dY/Y) / (dp/p)
        delta_T_frac = (T_new - T_nom) / T_nom;
        sens_Period(i) = delta_T_frac / (direction * perturbation);
        
        delta_Amp_frac = (Amp_new - Amp_nom) / Amp_nom;
        sens_Amp(i)    = delta_Amp_frac / (direction * perturbation);
    end
    
    fprintf('%-15s | %10.4f | %10.4f\n', p_name, sens_Period(i), sens_Amp(i));
end

%% ========================================================================
%  4. VISUALIZATION
% ========================================================================
% Create labels with LaTeX formatting for nicer plots
labels = strrep(param_names, '_', '\_');

% --- Plot 1: Period Sensitivity ---
figure('Name', 'Period Sensitivity', 'Color', 'w', 'Position', [100 100 600 400]);
b1 = barh(sens_Period);
b1.FaceColor = [0.2 0.6 0.8]; % Blue
yticks(1:n_params);
yticklabels(labels);
xlabel('Sensitivity Coefficient (S_{Period})');
title('Period Sensitivity Analysis');
grid on;
xline(0, 'k-', 'LineWidth', 1.5);
text(min(xlim), 0.5, ' (-) Shorter Period   (+) Longer Period', 'VerticalAlignment','bottom', 'FontSize', 8);

% --- Plot 2: Amplitude Sensitivity ---
figure('Name', 'Amplitude Sensitivity', 'Color', 'w', 'Position', [750 100 600 400]);
b2 = barh(sens_Amp);
b2.FaceColor = [0.8 0.4 0.4]; % Red
yticks(1:n_params);
yticklabels(labels);
xlabel('Sensitivity Coefficient (S_{Amp})');
title('Amplitude Sensitivity Analysis');
grid on;
xline(0, 'k-', 'LineWidth', 1.5);
text(min(xlim), 0.5, ' (-) Smaller Amp   (+) Larger Amp', 'VerticalAlignment','bottom', 'FontSize', 8);

%% ========================================================================
%  HELPER FUNCTIONS
% ========================================================================
function [Period, Amplitude] = get_metrics(P, t_end, t_transient, idx)
    % Define ODE handle with current parameters P
    ode_fun = @(t, A) derivative_E7(t, A, P);
    
    A0 = [0.1 0.1 0.1 0.1 0.1];
    options = odeset('RelTol', 1e-6, 'AbsTol', 1e-8);
    
    try
        [t, A] = ode45(ode_fun, [0 t_end], A0, options);
        
        % Extract steady state data
        mask = t > t_transient;
        t_ss = t(mask);
        y_ss = A(mask, idx); % Analyze CDK
        
        % Check if system crashed or is flat
        if isempty(y_ss) || (max(y_ss) - min(y_ss) < 0.001)
            Period = NaN;
            Amplitude = 0;
            return;
        end
        
        % Find Peaks
        [pks, locs] = findpeaks(y_ss, t_ss);
        [trs, ~]    = findpeaks(-y_ss, t_ss); trs = -trs;
        
        % Need at least 2 peaks to calculate a period
        if length(locs) < 2
            Period = NaN;
            Amplitude = 0;
            return;
        end
        
        % Calculate Metrics
        Period = mean(diff(locs));       
        Amplitude = mean(pks) - mean(trs); 
        
    catch
        Period = NaN;
        Amplitude = NaN;
    end
end

function dAdtheta = derivative_E7(~, A, P)
    % E7 Derivative Function 
    
    % Unpack State (Updated A_APC to A_APCC)
    A_CDK=A(1); A_Wnt=A(2); A_APCC=A(3); A_p27=A(4); A_E2F=A(5);
    
    T = 24; n = 2;
    
    % Unpack Parameters from Structure P
    S1 = P.S1; S2 = P.S2; S3 = P.S3;
    k_CDK = P.k_CDK; k_dCDK = P.k_dCDK;
    k_Wnt = P.k_Wnt; k_dWnt = P.k_dWnt; k_pWnt = P.k_pWnt;
    k_APC = P.k_APC; k_dAPC = P.k_dAPC;
    
    % Strength Factors 
    x1 = (0.5 / (1 + S1 * A_E2F^n)) + (0.5 / (1 + S2 * A_Wnt^n));
    one_minus_x1 = (0.5 * S1 * A_E2F^n / (1 + S1 * A_E2F^n)) + ...
                   (0.5 * S2 * A_Wnt^n / (1 + S2 * A_Wnt^n));
                   
    x2 = 1 / (1 + S3 * A_APCC^n);
    one_minus_x2 = (S3 * A_APCC^n) / (1 + S3 * A_APCC^n);
    
    % Hill Functions
    H_CDK = (A_Wnt + A_E2F)^n / (1 + (A_Wnt + A_E2F)^n + (A_APCC + A_p27)^n);
    H_Act = A_CDK^n / (1 + A_CDK^n);
    
    dAdtheta = zeros(5,1);
    
    % Equations
    dAdtheta(1) = (k_CDK * H_CDK - k_dCDK * A_CDK) * T;
    dAdtheta(2) = (x1 * k_Wnt * H_Act - k_dWnt * A_Wnt + x1 * k_pWnt) * T;
    dAdtheta(3) = (x2 * k_APC * H_Act - k_dAPC * A_APCC) * T;
    dAdtheta(4) = (one_minus_x2 * k_APC * H_Act - k_dAPC * A_p27) * T;
    dAdtheta(5) = (one_minus_x1 * k_Wnt * H_Act - k_dWnt * A_E2F + one_minus_x1 * k_pWnt) * T;
end