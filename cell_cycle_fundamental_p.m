function dAdtheta = cell_cycle_fundamental_p(theta, A, p)

dAdtheta = zeros(3,1);

A_Wnt = A(1);
A_CDK = A(2);
A_APC = A(3);

T = p.T;
n = p.n;

% dA_Wnt / dtheta
dAdtheta(1) = (p.k_Wnt  * T) * ( A_CDK^n / (1 + A_CDK^n) ) ...
            - (p.k_dWnt * T) * A_Wnt ...
            + (p.k_pWnt * T);

% dA_CDK / dtheta
dAdtheta(2) = (p.k_CDK  * T) * ( A_Wnt^n / (1 + A_Wnt^n + A_APC^n) ) ...
            - (p.k_dCDK * T) * A_CDK ...
            + (p.k_pCDK * T);

% dA_APC / dtheta
dAdtheta(3) = (p.k_APC  * T) * ( A_CDK^n / (1 + A_CDK^n) ) ...
            - (p.k_dAPC * T) * A_APC ...
            + (p.k_pAPC * T);
end
