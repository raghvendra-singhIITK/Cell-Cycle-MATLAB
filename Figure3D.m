function Figure3D
clear; clc; close all;


    kp_max = 0.5;                 
    S1 = 0.5;  S2 = 0.5;
    A0 = 0.1 * ones(5,1);

    opts = odeset('RelTol',1e-8,'AbsTol',1e-10);
    [theta, A] = ode15s(@(t,a) rhs(t,a,S1,S2,kp_max), [0 10], A0, opts);

    A_Wnt = A(:,2);
    A_E2F = A(:,5);
    n = 2;

    x1 = 0.5./(1 + S1*A_E2F.^n) + 0.5./(1 + S2*A_Wnt.^n);
    kpWnt = x1 * kp_max;

    figure('Color','w');
    plot(theta, kpWnt, 'LineWidth', 2, 'Color', [0.85 0.33 0.10]); hold on

    xlabel('\theta');
    ylabel('Basal Wnt Production Rate (h^{-1})');
    title('At S_1 = S_2 = 0.5');
    ylim([0.3 0.5]);  xlim([5 10]);  box on
    set(gca,'FontSize',12,'LineWidth',1);
    fprintf('max k_pWnt = %.4f\n', max(kpWnt));
end


function dAdtheta = rhs(~, A, S1, S2, k_pWnt)
    dAdtheta = zeros(5,1);
    A_CDK = A(1); A_Wnt = A(2); A_APC = A(3); A_p27 = A(4); A_E2F = A(5);

    T = 24;  n = 2;  S3 = 0.5;
    k_Wnt = 6.0;  k_dWnt = 1.0;
    k_CDK = 6.0;  k_dCDK = 6.0;
    k_APC = 1.0;  k_dAPC = 0.1;

    x1  = 0.5/(1 + S1*A_E2F^n) + 0.5/(1 + S2*A_Wnt^n);
    om1 = 0.5*S1*A_E2F^n/(1 + S1*A_E2F^n) + 0.5*S2*A_Wnt^n/(1 + S2*A_Wnt^n);
    x2  = 1/(1 + S3*A_APC^n);

    Hp = (A_Wnt + A_E2F)^n / (1 + (A_Wnt + A_E2F)^n + (A_APC + A_p27)^n);
    Ha = A_CDK^n / (1 + A_CDK^n);

    dAdtheta(1) = (k_CDK*T)*Hp        - (k_dCDK*T)*A_CDK;
    dAdtheta(2) = (x1*k_Wnt*T)*Ha     - (k_dWnt*T)*A_Wnt + (x1*k_pWnt*T);
    dAdtheta(3) = (x2*k_APC*T)*Ha     - (k_dAPC*T)*A_APC;
    dAdtheta(4) = ((1-x2)*k_APC*T)*Ha - (k_dAPC*T)*A_p27;
    dAdtheta(5) = (om1*k_Wnt*T)*Ha    - (k_dWnt*T)*A_E2F + (om1*k_pWnt*T);
end