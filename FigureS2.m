%% Effect of k_{p,Wnt} on the DIMENSIONAL period of cell-cycle oscillations
% ------------------------------------------------------------------------
clear; clc; close all;

T = 24;                                      % cell-cycle time scale (h)

% --- parameter sweep ----------------------------------------------------
kpWnt_vec = linspace(0.38, 0.5, 60);         % k_{p,Wnt} values to scan
period_h  = nan(size(kpWnt_vec));            % dimensional period (h)
amp_CDK   = nan(size(kpWnt_vec));            % CDK amplitude (diagnostic)

% --- integration settings (in theta) ------------------------------------
theta_end  = 60;                             % 60 cell-cycle times in theta
Nout       = 12000;                          % output samples (~200/cycle)
theta_eval = linspace(0, theta_end, Nout);   % uniform output grid
A0   = [0.5; 0.5; 0.5; 0.5; 0.5];            % initial condition
opts = odeset('RelTol',1e-8,'AbsTol',1e-10);

% --- loop over k_{p,Wnt} -------------------------------------------------
for i = 1:numel(kpWnt_vec)
    kpWnt = kpWnt_vec(i);

    [theta, A] = ode15s(@(th,y) cell_cycle_model_mod(th,y,kpWnt), ...
                        theta_eval, A0, opts);

    % use the CDK trace; drop the first half of the run as transient
    x   = A(:,1);
    sel = theta > 0.5*theta_end;
    th  = theta(sel);
    xt  = x(sel);

    amp_CDK(i) = max(xt) - min(xt);

    if amp_CDK(i) > 1e-3                      % only measure if oscillating
        [P_theta, ok] = estimate_period(th, xt);
        if ok
            period_h(i) = P_theta * T;        % <-- theta-period  ->  hours
        end
    end
end

%% --- plot: period vs k_{p,Wnt} -----------------------------------------
figure('Color','w','Position',[100 100 760 480]);
plot(kpWnt_vec, period_h, '-o', 'LineWidth',1.6, 'MarkerSize',4, ...
     'Color',[0.10 0.35 0.65], 'MarkerFaceColor',[0.10 0.35 0.65]); hold on;
xlabel('k_{p,Wnt}');
ylabel('Period of oscillation,  T_{period}  (hours)');
title('Effect of k_{p,Wnt} on the dimensional cell-cycle period');
grid on; box on;

%% --- console report ----------------------------------------------------
fprintf('\n   k_pWnt       Period (h)     Amp(CDK)\n');
fprintf('   ------------------------------------------\n');
for i = 1:numel(kpWnt_vec)
    fprintf('   %8.5f    %9.3f     %9.4f\n', ...
            kpWnt_vec(i), period_h(i), amp_CDK(i));
end


%% ========================================================================
%  Oscillation model
%% ========================================================================
function dAdtheta = cell_cycle_model_mod(theta, A, k_pWnt)
    A_CDK = A(1);
    A_Wnt = A(2);
    A_APC = A(3);
    A_p27 = A(4);
    A_E2F = A(5);

    dAdtheta = zeros(5,1);

    T  = 24;
    n  = 2;
    S1 = 0.1; S2 = 0.1; S3 = 0.1;
    k_CDK  = 6.0; k_dCDK = 6.0;
    k_Wnt  = 6.0; k_dWnt = 1.0;
    k_APC  = 1.0; k_dAPC = 0.1;

    x1 = (0.5 / (1 + S1 * A_E2F^n)) + (0.5 / (1 + S2 * A_Wnt^n));
    one_minus_x1 = (0.5 * S1 * A_E2F^n / (1 + S1 * A_E2F^n)) + ...
                   (0.5 * S2 * A_Wnt^n / (1 + S2 * A_Wnt^n));
    x2 = 1 / (1 + S3 * A_APC^n);

    Hill_CDK_Prod = (A_Wnt + A_E2F)^n / ...
                    (1 + (A_Wnt + A_E2F)^n + (A_APC + A_p27)^n);
    Hill_Act = A_CDK^n / (1 + A_CDK^n);

    dAdtheta(1) = (k_CDK * T) * Hill_CDK_Prod - (k_dCDK * T) * A_CDK;
    dAdtheta(2) = (x1 * k_Wnt * T) * Hill_Act - (k_dWnt * T) * A_Wnt ...
                  + (x1 * k_pWnt * T);
    dAdtheta(3) = (x2 * k_APC * T) * Hill_Act - (k_dAPC * T) * A_APC;
    dAdtheta(4) = ((1 - x2) * k_APC * T) * Hill_Act - (k_dAPC * T) * A_p27;
    dAdtheta(5) = (one_minus_x1 * k_Wnt * T) * Hill_Act ...
                  - (k_dWnt * T) * A_E2F + (one_minus_x1 * k_pWnt * T);
end
%% ========================================================================
function [P, ok] = estimate_period(t, x)
    ok = false;  P = NaN;
    t = t(:);  x = x(:);

    if (max(x) - min(x)) < 1e-6,  return;  end   % flat -> no oscillation

    % mean-subtract so crossings sit on the DC level of the limit cycle
    xc = x - mean(x);

    % locate upward (negative -> non-negative) zero crossings
    s = sign(xc);  s(s == 0) = 1;
    k = find(s(1:end-1) < 0 & s(2:end) >= 0);
    if numel(k) < 3,  return;  end

    % refine each crossing time by linear interpolation between samples
    tc = t(k) - xc(k) .* (t(k+1) - t(k)) ./ (xc(k+1) - xc(k));

    dT = diff(tc);
    P  = mean(dT);

    % accept only a clean, consistent period (rules out chaos / drift)
    if std(dT)/mean(dT) < 0.08
        ok = true;
    end
end