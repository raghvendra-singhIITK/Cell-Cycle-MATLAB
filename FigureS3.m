function FigureS3
%% Figure S3
% Plot 1 : Mean A_Wnt vs S
% Plot 2 : A_CDK vs theta for S = 10 and S = 50

clc; close all;

S_scan = linspace(0.1,50,25);

A0 = [0.1 0.1 0.1 0.1 0.1];
opts = odeset('RelTol',1e-8,'AbsTol',1e-10);

%% Plot 1: Mean Wnt activity
Wmean = zeros(size(S_scan));

for i = 1:length(S_scan)
    S = S_scan(i);
    [th,A] = ode15s(@(t,y) rhs(t,y,S,S,S), [0 10], A0, opts);
    Wmean(i) = mean(A(th>=5,2));
end

figure('Color','w');
plot(S_scan,Wmean,'LineWidth',2);
xlabel('Strength, S');
ylabel('Mean A_{Wnt}');
box off;

%% Plot 2(a): CDK dynamics for S = 10
S = 10;
[th,A] = ode15s(@(t,y) rhs(t,y,S,S,S), [0 6], A0, opts);

figure('Color','w');
plot(th,A(:,1),'LineWidth',2);
xlabel('\theta');
ylabel('A_{CDK}');
title('S = 10');
xlim([0 6]);
box off;
%% Export data to CSV
T = table(th, A(:,1), ...
    'VariableNames', {'Theta','A_CDK'});
writetable(T,'S10_CDK_Data.csv');

%% Plot 2(b): CDK dynamics for S = 50
S = 50;
[th,A] = ode15s(@(t,y) rhs(t,y,S,S,S), [0 6], A0, opts);

figure('Color','w');
plot(th,A(:,1),'LineWidth',2);
xlabel('\theta');
ylabel('A_{CDK}');
title('S = 50');
xlim([0 6]);
box off;

end

%% ================= ODE System =================
function dAdtheta = rhs(~,A,S1,S2,S3)

dAdtheta = zeros(5,1);

A_CDK = A(1);
A_Wnt = A(2);
A_APC = A(3);
A_p27 = A(4);
A_E2F = A(5);

T = 24;
n = 2;

k_Wnt = 6.0;   k_dWnt = 1.0;  k_pWnt = 0.5;
k_CDK = 6.0;   k_dCDK = 6.0;  k_pCDK = 0.0;
k_APC = 1.0;   k_dAPC = 0.1;  k_pAPC = 0.0;

x1 = 0.5/(1+S1*A_E2F^n) + 0.5/(1+S2*A_Wnt^n);

one_minus_x1 = 0.5*S1*A_E2F^n/(1+S1*A_E2F^n) + ...
               0.5*S2*A_Wnt^n/(1+S2*A_Wnt^n);

x2 = 1/(1+S3*A_APC^n);

Hill_CDK_Prod = (A_Wnt+A_E2F)^n / (1+(A_Wnt+A_E2F)^n+(A_APC+A_p27)^n);
Hill_Act = A_CDK^n/(1+A_CDK^n);

dAdtheta(1) = (k_CDK*T)*Hill_CDK_Prod - (k_dCDK*T)*A_CDK;
dAdtheta(2) = (x1*k_Wnt*T)*Hill_Act - (k_dWnt*T)*A_Wnt + (x1*k_pWnt*T);
dAdtheta(3) = (x2*k_APC*T)*Hill_Act - (k_dAPC*T)*A_APC;
dAdtheta(4) = ((1-x2)*k_APC*T)*Hill_Act - (k_dAPC*T)*A_p27;
dAdtheta(5) = (one_minus_x1*k_Wnt*T)*Hill_Act - (k_dWnt*T)*A_E2F + (one_minus_x1*k_pWnt*T);

end