function dX = cell_cycle_yap_p(theta, X, p)
dX = zeros(6,1);
CDK=X(1); Wnt=X(2); APC=X(3); p27=X(4); E2F=X(5); YAP=X(6);
T=p.T; n=p.n;

x1   = 0.5/(1+p.S1*E2F^n)           + 0.5/(1+p.S2*Wnt^n);
omx1 = 0.5*p.S1*E2F^n/(1+p.S1*E2F^n) + 0.5*p.S2*Wnt^n/(1+p.S2*Wnt^n);
x2   = 1/(1+p.S3*APC^n);

% 1. CDK
dX(1) = (p.k_CDK*(Wnt+E2F)^n/(1+(Wnt+E2F)^n+(APC+p27)^n) - p.k_dCDK*CDK)*T;

% 2. Wnt  — YAP is a co-activator (PFL); KYAP weights YAP vs CDK
dX(2) = (x1*p.k_Wnt*(CDK^n + p.k_KYAP*YAP^n)/(1+CDK^n+YAP^n) ...
       - p.k_dWnt*Wnt + p.k_pWnt*x1)*T;

% 3. APC (NFL 1)
dX(3) = (x2*p.k_APC*CDK^n/(1+CDK^n) - p.k_dAPC*APC)*T;

% 4. p27 (NFL 2, redundant with APC)
dX(4) = ((1-x2)*p.k_APC*CDK^n/(1+CDK^n) - p.k_dAPC*p27)*T;

% 5. E2F (PFL 2, redundant with Wnt)
dX(5) = (omx1*p.k_Wnt*CDK^n/(1+CDK^n) - p.k_dWnt*E2F + p.k_pWnt*omx1)*T;

% 6. YAP (activated by Wnt, feeds back into Wnt production)
dX(6) = (p.k_YAP*Wnt^n/(1+Wnt^n) - p.k_dYAP*YAP)*T;
end
