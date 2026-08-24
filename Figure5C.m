function R = Figure5C()
% For running this code you must have following files downloaded in the
% same directory: cell_cycle_fundemental_p.m; cell_cycle_redundant_p.m;
% cell_cycle_yap_p.m; cell_cycle_shh_p.m; 
% =========================================================================

clc; close all;
rng(42);
warning('off','all');

%% ========================== CONFIGURATION ================================
cfg.t_end                  = 30;      % integration horizon in theta (~33 periods)
cfg.t_eval_points          = 1500;    % uniform time points for oscillation detection
cfg.min_peaks              = 3;       % minimum peaks required (in 2nd half of simulation)
cfg.min_amplitude_fraction = 0.05;    % peak prominence as fraction of mean signal
cfg.min_relative_amplitude = 0.10;    % (max-min)/max threshold to qualify
cfg.cv_threshold           = 0.30;    % max coefficient of variation of peak spacing
cfg.search_factor          = 1000;    % search range: [theta*/1000 , theta*x1000]
cfg.n_bisection_steps      = 25;      % log-bisection steps (~2^-25 precision)
cfg.N_mc                   = 1000;    % Monte Carlo samples per model

cfg.solver  = @ode15s;                % stiff solver; ode45 fallback built in
cfg.odeopts = odeset('RelTol',1e-6,'AbsTol',1e-8, ...
                     'InitialStep',1e-3,'MaxStep',1.0);

outdir = 'Robustness_results';
if ~exist(outdir,'dir'); mkdir(outdir); end

%% =================== NOMINAL PARAMETERS ==================================
% ----- Core kinetics (all models) -----
pf.T=24; pf.n=2;
pf.k_Wnt=6.0;  pf.k_dWnt=1.0;  pf.k_pWnt=0.5;
pf.k_CDK=6.0;  pf.k_dCDK=6.0;  pf.k_pCDK=0.0;
pf.k_APC=1.0;  pf.k_dAPC=0.1;  pf.k_pAPC=0.0;

% ----- Redundant (adds redundancy strengths S1, S2, S3) -----
pr = pf;
pr.S1=0.1; pr.S2=0.1; pr.S3=0.1;

% ----- Redundant + YAP PFL (adds k_KYAP, k_YAP, k_dYAP) -----
py = pr;
py.k_KYAP=1.0;    % YAP co-activation weight in Wnt production
py.k_YAP =0.5;    % YAP synthesis rate
py.k_dYAP=3.0;    % YAP degradation rate

% ----- Redundant + SHH NFL (adds k_KSHH, k_SHH, k_dSHH) -----
ps = pr;
ps.k_KSHH=1.0;    % SHH inhibition strength in Wnt denominator
ps.k_SHH =0.5;    % SHH synthesis rate
ps.k_dSHH=3.0;    % SHH degradation rate

%% =================== INITIAL CONDITIONS ==================================
y0f = [0.1; 0.1; 0.1];                  % [Wnt; CDK; APC]
y0r = [0.1; 0.1; 0.1; 0.1; 0.1];        % [CDK; Wnt; APC; p27; E2F]
y0y = [0.1; 0.1; 0.1; 0.1; 0.1; 0.1];   % [CDK; Wnt; APC; p27; E2F; YAP]
y0s = [0.1; 0.1; 0.1; 0.1; 0.1; 0.1];   % [CDK; Wnt; APC; p27; E2F; SHH]

%% =================== PARAMETER LISTS =====================================
% Shared kinetic params (same field names in all models)
pn_shared = {'k_Wnt','k_dWnt','k_pWnt','k_CDK','k_dCDK','k_APC','k_dAPC'};
pn_red    = {'S1','S2','S3'};
pn_yap    = {'k_KYAP','k_YAP','k_dYAP'};
pn_shh    = {'k_KSHH','k_SHH','k_dSHH'};

params_fund = pn_shared;                              % 7  params
params_red  = [pn_shared, pn_red];                    % 10 params
params_yap  = [pn_shared, pn_red, pn_yap];            % 13 params
params_shh  = [pn_shared, pn_red, pn_shh];            % 13 params

%% ========================== RUN ABRE =====================================
fprintf('============================================================\n');
fprintf('  ABRE FOUR-MODEL ROBUSTNESS ANALYSIS\n');
fprintf('============================================================\n');

fprintf('\n>>> MODEL 1 — FUNDAMENTAL (3 var, %d params)\n', numel(params_fund));
verify_nominal(@cell_cycle_fundamental_p, y0f, pf, cfg, 'Fundamental');
[res_f, RABRE_f, Rvol_f] = compute_abre(@cell_cycle_fundamental_p, y0f, pf, params_fund, cfg);
RMC_f = corrected_mc(@cell_cycle_fundamental_p, y0f, pf, res_f, params_fund, cfg);

fprintf('\n>>> MODEL 2 — REDUNDANT (5 var, %d params)\n', numel(params_red));
verify_nominal(@cell_cycle_redundant_p, y0r, pr, cfg, 'Redundant');
[res_r, RABRE_r, Rvol_r] = compute_abre(@cell_cycle_redundant_p, y0r, pr, params_red, cfg);
RMC_r = corrected_mc(@cell_cycle_redundant_p, y0r, pr, res_r, params_red, cfg);

fprintf('\n>>> MODEL 3 — REDUNDANT + YAP PFL (6 var, %d params)\n', numel(params_yap));
verify_nominal(@cell_cycle_yap_p, y0y, py, cfg, 'Redundant+YAP');
[res_y, RABRE_y, Rvol_y] = compute_abre(@cell_cycle_yap_p, y0y, py, params_yap, cfg);
RMC_y = corrected_mc(@cell_cycle_yap_p, y0y, py, res_y, params_yap, cfg);

fprintf('\n>>> MODEL 4 — REDUNDANT + SHH NFL (6 var, %d params)\n', numel(params_shh));
verify_nominal(@cell_cycle_shh_p, y0s, ps, cfg, 'Redundant+SHH');
[res_s, RABRE_s, Rvol_s] = compute_abre(@cell_cycle_shh_p, y0s, ps, params_shh, cfg);
RMC_s = corrected_mc(@cell_cycle_shh_p, y0s, ps, res_s, params_shh, cfg);

%% ========================== SUMMARY =====================================
models   = {'Fundamental','Redundant','Red+YAP','Red+SHH'};
RABRE_v  = [RABRE_f, RABRE_r, RABRE_y, RABRE_s];
Rvol_v   = [Rvol_f,  Rvol_r,  Rvol_y,  Rvol_s];
RMC_v    = [RMC_f,   RMC_r,   RMC_y,   RMC_s];
npar     = [numel(params_fund), numel(params_red), numel(params_yap), numel(params_shh)];
all_res  = {res_f, res_r, res_y, res_s};

fprintf('\n============================================================\n');
fprintf('  FOUR-MODEL COMPARISON SUMMARY\n');
fprintf('============================================================\n');
fprintf('  %-22s %12s %12s %12s %12s\n','Metric',models{:});
fprintf('  %s\n', repmat('-',1,76));
fprintf('  %-22s %12.4f %12.4f %12.4f %12.4f\n','R_ABRE', RABRE_v);
fprintf('  %-22s %12.4f %12.4f %12.4f %12.4f\n','R_vol',  Rvol_v);
fprintf('  %-22s %12.4f %12.4f %12.4f %12.4f\n','R_MC',   RMC_v);
fprintf('  %-22s %12d %12d %12d %12d\n','# params varied', npar);
fprintf('============================================================\n\n');

%% ========================= VISUALIZATION ================================
try
    plot_global_bar(models, RABRE_v, Rvol_v, RMC_v, outdir);
catch ME
    fprintf(2,'  [warn] fig1 skipped: %s\n', ME.message);
end

end

% =========================================================================
%                    OSCILLATION DETECTION
% =========================================================================
function tf = detect_oscillations(modelf, y0, p, cfg)
    t_eval = linspace(0, cfg.t_end, cfg.t_eval_points);
    Y = robust_integrate(modelf, y0, p, t_eval, cfg);
    if isempty(Y) || any(~isfinite(Y(:)))
        tf = false; return;
    end
    half = floor(size(Y,1)/2);
    for j = 1:size(Y,2)
        sig = Y(half:end,j);
        mx=max(sig); mn=min(sig);
        if mx<=1e-9, continue; end
        if (mx-mn)/(mx+1e-12) < cfg.min_relative_amplitude, continue; end
        pk = find_peaks_local(sig, cfg.min_amplitude_fraction*mean(sig));
        if numel(pk)>=cfg.min_peaks && numel(pk)>=2
            iv=diff(pk);
            if std(iv)/(mean(iv)+1e-12) < cfg.cv_threshold
                tf=true; return;
            end
        end
    end
    tf = false;
end

function idx = find_peaks_local(x, prom)
    idx=[]; n=numel(x);
    for i=2:n-1
        if x(i)>x(i-1) && x(i)>=x(i+1)
            lb=x(i); k=i;
            while k>1  && x(k)<=x(i), lb=min(lb,x(k)); k=k-1; end
            rb=x(i); k=i;
            while k<n  && x(k)<=x(i), rb=min(rb,x(k)); k=k+1; end
            if x(i)-max(lb,rb)>=prom, idx(end+1)=i; end
        end
    end
end
function Y = robust_integrate(modelf, y0, p, t_eval, cfg)
    combos = { cfg.solver, cfg.odeopts; ...
               @ode15s,    odeset('RelTol',1e-6,'AbsTol',1e-8,'MaxStep',1.0); ...
               @ode23s,    odeset('RelTol',1e-6,'AbsTol',1e-8,'MaxStep',1.0); ...
               @ode45,     odeset('RelTol',1e-6,'AbsTol',1e-8) };
    Y = [];
    for c = 1:size(combos,1)
        try
            [tt,YY] = combos{c,1}(@(t,y) modelf(t,y,p), t_eval, y0, combos{c,2});
        catch
            continue;
        end
        if numel(tt)==numel(t_eval) && all(isfinite(YY(:)))
            Y = YY; return;
        end
    end
end
% =========================================================================
%                       ABRE ALGORITHM
% =========================================================================
function verify_nominal(modelf, y0, p, cfg, name)
    if detect_oscillations(modelf,y0,p,cfg)
        fprintf('  [OK] %s nominal point oscillates.\n', name);
    else
        error('Nominal set for %s does NOT oscillate. Check p or y0.',name);
    end
end

function bval = find_boundary(modelf, y0, p0, pname, direction, cfg)
    ts = p0.(pname);
    if strcmp(direction,'upper'); extreme=ts*cfg.search_factor;
    else;                         extreme=ts/cfg.search_factor; end
    pt=p0; pt.(pname)=extreme;
    if detect_oscillations(modelf,y0,pt,cfg), bval=extreme; return; end
    viable=ts; non_viable=extreme;
    for s=1:cfg.n_bisection_steps
        mid=sqrt(viable*non_viable);
        pt=p0; pt.(pname)=mid;
        if detect_oscillations(modelf,y0,pt,cfg); viable=mid; else; non_viable=mid; end
    end
    bval=viable;
end

function [results, R_ABRE, R_vol] = compute_abre(modelf, y0, p0, pnames, cfg)
    results=struct(); Rs=[]; rhos=[];
    fprintf('  Searching %d parameter boundaries...\n', numel(pnames));
    for i=1:numel(pnames)
        pn=pnames{i}; ts=p0.(pn);
        tmin=find_boundary(modelf,y0,p0,pn,'lower',cfg);
        tmax=find_boundary(modelf,y0,p0,pn,'upper',cfg);
        Ri=(log10(tmax)-log10(tmin+1e-300));
        rhoi=(tmax-tmin)/ts;
        results.(pn)=struct('nominal',ts,'theta_min',tmin,'theta_max',tmax,'R_i',Ri,'rho_i',rhoi);
        Rs(end+1)=Ri; rhos(end+1)=rhoi;
        fprintf('    %-10s  nom=%.3e  [%.3e, %.3e]  R_i=%.4f\n',pn,ts,tmin,tmax,Ri);
    end
    R_ABRE=mean(Rs);
    R_vol =exp(mean(log(rhos+1e-300)));
    fprintf('    --> R_ABRE=%.4f   R_vol=%.4f\n',R_ABRE,R_vol);
end

function R_MC = corrected_mc(modelf, y0, p0, results, pnames, cfg)
    vc=0;
    fprintf('  Corrected Monte Carlo (%d samples)...\n',cfg.N_mc);
    for k=1:cfg.N_mc
        pt=p0;
        for i=1:numel(pnames)
            pn=pnames{i};
            lo=log10(results.(pn).theta_min+1e-300);
            hi=log10(results.(pn).theta_max+1e-300);
            pt.(pn)=10^(lo+(hi-lo)*rand());
        end
        if detect_oscillations(modelf,y0,pt,cfg), vc=vc+1; end
    end
    R_MC=vc/cfg.N_mc;
    fprintf('    --> R_MC=%.4f  (%d/%d viable)\n',R_MC,vc,cfg.N_mc);
end

% =========================================================================
%                          PLOTTING
% =========================================================================
function c = mcolors()
    c = {[0.27 0.51 0.71], [1.00 0.55 0.10], [0.17 0.63 0.17], [0.84 0.15 0.16]};
end

% Figure
function plot_global_bar(models, RABRE_v, Rvol_v, RMC_v, outdir)
    cols=mcolors(); M=numel(models);
    data=[RABRE_v; Rvol_v; RMC_v];   % 3×4
    xlabels={'R_{ABRE}','R_{vol}','R_{MC}'};
    x=1:3; w=0.18; offsets=linspace(-(M-1)/2*w,(M-1)/2*w,M);
    f=figure('Position',[100 100 800 460]);
    for m=1:M
        bar(x+offsets(m), data(:,m)', w, 'FaceColor',cols{m}, 'DisplayName',models{m});
        hold on;
    end
    set(gca,'XTick',x,'XTickLabel',xlabels,'FontSize',12);
    ylabel('Robustness score','FontSize',12);
    title('Robustness Analysis:Four Models','FontSize',13,'FontWeight','bold');
    legend('Location','northwest','FontSize',10); grid on; box on;
end
