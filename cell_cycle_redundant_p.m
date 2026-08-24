function dAdtheta = cell_cycle_redundant_p(theta, A, p)
dAdtheta = zeros(5,1);

A_CDK = A(1);
A_Wnt = A(2);
A_APC = A(3);
A_p27 = A(4);
A_E2F = A(5);

T = p.T;
n = p.n;

% Strength factors -------------------------------------------------------
% x1: average of E2F repression and Wnt autoregulation (redundant input)
x1 = (0.5 / (1 + p.S1 * A_E2F^n)) + (0.5 / (1 + p.S2 * A_Wnt^n));

% 1 - x1: complement of x1 (routes activity into the E2F arm)
one_minus_x1 = (0.5 * p.S1 * A_E2F^n / (1 + p.S1 * A_E2F^n)) ...
             + (0.5 * p.S2 * A_Wnt^n / (1 + p.S2 * A_Wnt^n));

% x2: APC autoregulation (splits negative feedback between APC and p27)
x2 = 1 / (1 + p.S3 * A_APC^n);

% Hill functions ---------------------------------------------------------
Hill_CDK_Prod = (A_Wnt + A_E2F)^n / ...
                (1 + (A_Wnt + A_E2F)^n + (A_APC + A_p27)^n);
Hill_Act      = A_CDK^n / (1 + A_CDK^n);

% Governing ODEs ----------------------------------------------------
% 1. CDK dynamics
dAdtheta(1) = (p.k_CDK * T) * Hill_CDK_Prod ...
            - (p.k_dCDK * T) * A_CDK + (p.k_pCDK * T);

% 2. Wnt dynamics (positive feedback loop 1)
dAdtheta(2) = (x1 * p.k_Wnt * T) * Hill_Act ...
            - (p.k_dWnt * T) * A_Wnt ...
            + (x1 * p.k_pWnt * T);

% 3. APC dynamics (negative feedback loop 1)
dAdtheta(3) = (x2 * p.k_APC * T) * Hill_Act ...
            - (p.k_dAPC * T) * A_APC + (p.k_pAPC * T);

% 4. p27 dynamics (negative feedback loop 2 - redundant with APC)
dAdtheta(4) = ((1 - x2) * p.k_APC * T) * Hill_Act ...
            - (p.k_dAPC * T) * A_p27;

% 5. E2F dynamics (positive feedback loop 2 - redundant with Wnt)
dAdtheta(5) = (one_minus_x1 * p.k_Wnt * T) * Hill_Act ...
            - (p.k_dWnt * T) * A_E2F ...
            + (one_minus_x1 * p.k_pWnt * T);
end
