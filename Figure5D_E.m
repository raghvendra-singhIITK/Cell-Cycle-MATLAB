% Principal Component Analysis

%% 1. Simulation Parameters and Setup
theta_start = 0;
theta_end = 200; 
tspan = [theta_start, theta_end];

A0 = [0.1, 0.1, 0.1, 0.1, 0.1]; 

options = odeset('RelTol', 1e-9, 'AbsTol', 1e-12);

%% 2. Numerical Integration
[theta_out, A_out] = ode15s(@cell_cycle_redundant, tspan, A0, options);

%% 3. Data Preprocessing
% Remove the initial transient phase 
transient_fraction = 0.25;
transient_idx = round(length(theta_out) * transient_fraction);

A_steady = A_out(transient_idx:end, :);
theta_steady = theta_out(transient_idx:end);

% Z-score normalization
A_norm = zscore(A_steady);

%% 4. Principal Component Analysis (PCA)
% Perform PCA on the normalized, steady-state data
[coeff, score, latent, tsquared, explained, mu] = pca(A_norm);

% Variable names for labeling
var_names = {'CDK', 'Wnt', 'APC', 'p27', 'E2F'};

%% 5. Figures
% Set default figure properties for high-resolution export
set(groot, 'defaultLineLineWidth', 1.5);
set(groot, 'defaultAxesFontSize', 12);
set(groot, 'defaultTextFontSize', 12);

% --- Figure 11A: 3D Projection (PC1 vs PC2 vs PC3)---
% Visualizes how the original variables map onto the principal components
figure('Name', '3D PCA Projection', 'Color', 'w', 'Position', [250, 250, 700, 600]);
plot3(score(:,1), score(:,2), score(:,3), 'b-', 'LineWidth', 1.5);
xlabel(sprintf('PC1 (%.1f%%)', explained(1)));
ylabel(sprintf('PC2 (%.1f%%)', explained(2)));
zlabel(sprintf('PC3 (%.1f%%)', explained(3)));
title('3D Phase Space Projection');
grid on;
view(45, 30);
% --- Figure 11B: PCA Biplot (Loadings and Scores) ---
figure('Name', 'PCA Biplot', 'Color', 'w', 'Position', [200, 200, 600, 500]);
biplot(coeff(:,1:2), 'Scores', score(:,1:2), 'VarLabels', var_names);
xlabel(sprintf('PC1 (%.1f%%)', explained(1)));
ylabel(sprintf('PC2 (%.1f%%)', explained(2)));
title('Biplot of First Two Principal Components');



%% Helper Function

function dAdtheta = cell_cycle_redundant(theta, A)
dAdtheta = zeros(5,1);

A_CDK = A(1); A_Wnt = A(2); A_APC = A(3); A_p27 = A(4); A_E2F = A(5);

T = 24;
n = 2;
S1 = 0.1; S2 = 0.1; S3 = 0.1;
k_Wnt  = 6.0; k_dWnt = 1.0; k_pWnt = 0.5;
k_CDK  = 6.0; k_dCDK = 6.0; k_pCDK = 0.0;
k_APC  = 1.0; k_dAPC = 0.1; k_pAPC = 0.0;

% Strength Factors
% x1:
x1 = (0.5 / (1 + S1 * A_E2F^n)) + (0.5 / (1 + S2 * A_Wnt^n));

% 1-x1:
one_minus_x1 = (0.5 * S1 * A_E2F^n / (1 + S1 * A_E2F^n)) + ...
               (0.5 * S2 * A_Wnt^n / (1 + S2 * A_Wnt^n));

% x2:
x2 = 1 / (1 + S3 * A_APC^n);

% Hill Functions
Hill_CDK_Prod = (A_Wnt + A_E2F)^n / (1 + (A_Wnt + A_E2F)^n + (A_APC + A_p27)^n);
Hill_Act      = A_CDK^n / (1 + A_CDK^n);


% ODEs
dAdtheta(1) = ...
    (k_CDK * T) * Hill_CDK_Prod ...
  - (k_dCDK * T) * A_CDK + (k_pCDK * T);

dAdtheta(2) = ...
    (x1 * k_Wnt * T) * Hill_Act ...
  - (k_dWnt * T) * A_Wnt ...
  + (x1 * k_pWnt * T);

dAdtheta(3) = ...
    (x2 * k_APC * T) * Hill_Act ...
  - (k_dAPC * T) * A_APC + (k_pAPC * T);

dAdtheta(4) = ...
    ((1 - x2) * k_APC * T) * Hill_Act ...
  - (k_dAPC * T) * A_p27; 

dAdtheta(5) = ...
    (one_minus_x1 * k_Wnt * T) * Hill_Act ...
  - (k_dWnt * T) * A_E2F ...
  + (one_minus_x1 * k_pWnt * T);
end