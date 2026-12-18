%% ================================================================
%  LAYER 1 - ANALISI PARAMETRICA (nuova formulazione multi-VM)
%
%  Variabile di decisione: N_VM (VM attive nel pool), N_VM in [1, N_MAX].
%  Vincoli:  N_VM >= Nstab (stabilita' coda)  e  N_VM <= N_cap
%            (energy-neutrality aggregata sul pool).
%  Potenza:  Power_var   = N_VM*P_idle + dinamica (leva controllabile)
%            Power_fixed = S_pool*P_base (offset costante, solo report)
%  Forma chiusa: dP/dN_VM = P_idle (nessun termine r_vm*k_p*f^3).
%
%  Dipendenza esterna: scenario_data.mat (S_pool, P_avg da harvesting
%  reale). Se non lo si vuole usare, impostare USE_SCENARIO = false e
%  compilare i valori manuali.
%
%  Figure:
%
%  FIGURE 1      N_VM* vs Lambda, per alpha
%  FIGURE 2      Validazione forma chiusa (alpha di riferimento)
%  FIGURE 3a-3f  Validazione forma chiusa, per ogni alpha
%  FIGURE 4      Deviazione di profitto: forma chiusa vs esaustivo
%  FIGURE 5      Deviazione di potenza: forma chiusa vs esaustivo
%  FIGURE 6      Profitto netto mensile
%  FIGURE 7      Profitto netto mensile (scala log)
%  FIGURE 8      Potenza totale
%  FIGURE 9      Scomposizione del budget di potenza
%  FIGURE 10     Perdita di profitto (costo opportunita')
%  FIGURE 11-13  Heatmap: risparmio energetico (controllabile, totale)
%                e perdita di profitto percentuale
%
%  CRITERIO ASSI:
%  - gli estremi osservati devono essere contenuti nell'asse;
%  - i limiti dell'asse sono valori arrotondati ("nice");
%  - il passo dei tick e' uniforme;
%  - il primo e l'ultimo tick coincidono con i bordi del box;
%  - non viene aggiunto padding arbitrario.
%
%  Asse Lambda: gli estremi coincidono con quelli dello sweep.
%  Heatmap: l'asse alpha e' centrato sulle celle (tick = valori di alpha),
%  quindi i bordi del box cadono a meta' cella.
%% ================================================================

clear;
clc;
close all;


%% ================================================================
%  CONFIGURAZIONE
%% ================================================================

N_MAX        = 25;      % spazio di ricerca N_VM in [1, N_MAX]
USE_SCENARIO = true;

% Parametri del Block 2 (devono coincidere con il driver)
dt_step    = 60;        % [s]
p_base_val = 2.95;      % [Wh/slot] housekeeping per satellite
p_standby  = 1.333;     % [Wh/slot] consumo statico di una VM

% Valori manuali (usati solo se USE_SCENARIO = false)
S_pool_manual = 80;     % satelliti nel pool
P_avg_manual  = NaN;    % [W] potenza media raccolta per satellite


cfg_plot = struct();

cfg_plot.out_dir   = 'figs_L1';

cfg_plot.font      = 'Times New Roman';
cfg_plot.font_size = 11;

cfg_plot.save_pdf  = true;
cfg_plot.png_dpi   = 300;


%% ================================================================
%  IMPOSTAZIONI GRAFICHE
%% ================================================================

FN = cfg_plot.font;

set(groot, ...
    'defaultAxesFontName',     FN, ...
    'defaultTextFontName',     FN, ...
    'defaultLegendFontName',   FN, ...
    'defaultColorbarFontName', FN, ...
    'defaultAxesFontSize',     cfg_plot.font_size, ...
    'defaultLegendFontSize',   cfg_plot.font_size - 1);

if ~isfolder(cfg_plot.out_dir)
    mkdir(cfg_plot.out_dir);
end

fig_pos = [150 100 760 520];

% Colori coerenti per alpha (stessa palette parula dell'analisi Hp)
col_exh = [0.25 0.45 0.70];    % ricerca esaustiva
col_cf  = [0.75 0.55 0.30];    % forma chiusa
col_ovh = [0.55 0.25 0.25];    % overhead fisso


%% ================================================================
%  PARAMETRI
%% ================================================================

P = struct();

P.N_max = N_MAX;

% --- Scenario ---
if USE_SCENARIO

    if ~isfile('scenario_data.mat')

        error([ ...
            'scenario_data.mat assente nella cwd (%s). Eseguire dalla ' ...
            'cartella del progetto, oppure impostare USE_SCENARIO = false.'], ...
            pwd);

    end

    ds = load( ...
        'scenario_data.mat', ...
        'V', ...
        'H_profile_real', ...
        'S_pool', ...
        'root_idx', ...
        'dt_step');

    if ds.dt_step ~= dt_step

        error( ...
            'dt_step incoerente (scenario %g s, script %g s).', ...
            ds.dt_step, ...
            dt_step);

    end

    pool_rows = setdiff(1:size(ds.V, 1), ds.root_idx);

    H_pool = ds.H_profile_real(pool_rows, :);

    P.S_pool = ds.S_pool;
    P.P_avg  = mean(H_pool, 'all') * 3600 / dt_step;       % [W]

else

    assert(~isnan(P_avg_manual), 'Impostare P_avg_manual (W).');

    P.S_pool = S_pool_manual;
    P.P_avg  = P_avg_manual;

end

% --- Consumi (Wh/slot -> W) ---
P.P_base = p_base_val * 3600 / dt_step;
P.P_idle = p_standby  * 3600 / dt_step;

% --- Processing ---
P.r_vm    = 8;               % core PER VM
P.f_core  = 3.2*1e9;         % [Hz]

c_min     = 0.1*1e9;
c_max     = 0.3*1e9;
c_mean    = (c_min + c_max) / 2;
c_dev     = (c_max - c_min) / sqrt(12);

P.tau_p   = c_mean / P.f_core;
P.sigma_p = c_dev  / P.f_core;

% --- Economics ---
tot_users = 48000;

P.kappa0  = tot_users * 30 * 12 / (365*24*3600);   % [EUR/s] leasing fisso
P.kappa1  = 196 * 12 * 30 / (365*24*3600);         % [EUR/s] leasing PER VM (da ricalibrare)
P.p_task  = 0.003;                                 % [EUR/task]

% --- Consumo dinamico ---
P.k_p = 5*1e-28;

% --- Delay budget ---
Delay_max               = 0.15;
sat_communication_delay = 0.05;

P.Dqueue = Delay_max - P.tau_p - sat_communication_delay;

if P.Dqueue <= 0
    error('Delay budget negativo.');
end

% --- Sweep ---
LambdaVET = 200:1:1600;                % [tasks/s]
AlphaVET  = [0, 0.2, 0.4, 0.6, 0.8, 1];
alpha_ref = 0.5;


%% ================================================================
%  NORMALIZZAZIONE GLOBALE
%% ================================================================

Profit_all   = [];
PowerVar_all = [];

for Lambda = LambdaVET

    e = layer1_eval(Lambda, P);

    Profit_all   = [Profit_all;   e.Profit(e.feas)];     %#ok<AGROW>
    PowerVar_all = [PowerVar_all; e.Power_var(e.feas)];  %#ok<AGROW>

end

if isempty(Profit_all)

    error([ ...
        'Set ammissibile vuoto su tutto LambdaVET: stabilita'' e budget ' ...
        'energetico non si intersecano (P_avg=%.1f W, P_base=%.1f W, S_pool=%d).'], ...
        P.P_avg, P.P_base, P.S_pool);

end

P.P_min_global = min(Profit_all);
P.P_max_global = max(Profit_all);
P.E_min_global = min(PowerVar_all);
P.E_max_global = max(PowerVar_all);

fprintf('\n=== PARAMETRI ===\n');

fprintf( ...
    'S_pool = %d | N_max = %d | P_base = %.1f W | P_idle = %.1f W | P_avg = %.1f W\n', ...
    P.S_pool, P.N_max, P.P_base, P.P_idle, P.P_avg);

fprintf( ...
    'Budget VM = S_pool*(P_avg-P_base) = %.0f W | overhead fisso = %.0f W\n', ...
    P.S_pool * (P.P_avg - P.P_base), ...
    P.S_pool * P.P_base);

fprintf('\n=== NORMALIZZAZIONE GLOBALE ===\n');

fprintf('Profit range     : [%f , %f]\n', P.P_min_global, P.P_max_global);
fprintf('Power (var) range: [%f , %f]\n\n', P.E_min_global, P.E_max_global);


%% ================================================================
%  SIMULAZIONE
%% ================================================================

nA = numel(AlphaVET);
nL = numel(LambdaVET);

N_opt_matrix           = NaN(nA, nL);
Profit_opt_matrix      = NaN(nA, nL);
Power_var_opt_matrix   = NaN(nA, nL);
Power_total_opt_matrix = NaN(nA, nL);
Utility_opt_matrix     = NaN(nA, nL);
N_approx_matrix        = NaN(nA, nL);
Profit_cf_matrix       = NaN(nA, nL);
Power_var_cf_matrix    = NaN(nA, nL);
Power_total_cf_matrix  = NaN(nA, nL);
cap_active_matrix      = false(nA, nL);

[~, idx_alpha_ref] = min(abs(AlphaVET - alpha_ref));

for a = 1:nA

    for i = 1:nL

        res = layer1_opt(LambdaVET(i), AlphaVET(a), P);

        N_opt_matrix(a,i)           = res.N_opt;
        Profit_opt_matrix(a,i)      = res.Profit_opt;
        Power_var_opt_matrix(a,i)   = res.Power_var_opt;
        Power_total_opt_matrix(a,i) = res.Power_total_opt;
        Utility_opt_matrix(a,i)     = res.Utility_max;
        N_approx_matrix(a,i)        = res.N_approx;
        Profit_cf_matrix(a,i)       = res.Profit_cf;
        Power_var_cf_matrix(a,i)    = res.Power_var_cf;
        Power_total_cf_matrix(a,i)  = res.Power_total_cf;
        cap_active_matrix(a,i)      = res.cap_active;

    end

end

N_star_ref   = N_opt_matrix(idx_alpha_ref, :);
N_approx_ref = N_approx_matrix(idx_alpha_ref, :);

Profit_Loss_CF = Profit_opt_matrix - Profit_cf_matrix;
Power_Loss_CF  = Power_total_opt_matrix - Power_total_cf_matrix;  % delta identico var/total

fprintf( ...
    'Punti infeasible: %d su %d | punti con cap energetico attivo: %d\n', ...
    sum(isnan(N_opt_matrix(:))), ...
    numel(N_opt_matrix), ...
    sum(cap_active_matrix(:)));


%% ================================================================
%  ANALISI COSTO MARGINALE E PERCENTUALI
%% ================================================================

[~, idx_ref] = max(AlphaVET);   % riferimento: alpha = 1 (max profitto)

Energy_Saving_Pct_ctrl  = zeros(nA, nL);
Energy_Saving_Pct_total = zeros(nA, nL);
Profit_Loss_Pct         = zeros(nA, nL);

for a = 1:nA

    if a == idx_ref
        continue;
    end

    P_ref    = Profit_opt_matrix(idx_ref, :);
    Evar_ref = Power_var_opt_matrix(idx_ref, :);
    Etot_ref = Power_total_opt_matrix(idx_ref, :);

    Energy_Saving_Pct_ctrl(a,:) = ...
        max(0, (Evar_ref - Power_var_opt_matrix(a,:)) ./ Evar_ref * 100);

    Energy_Saving_Pct_total(a,:) = ...
        max(0, (Etot_ref - Power_total_opt_matrix(a,:)) ./ Etot_ref * 100);

    Profit_Loss_Pct(a,:) = ...
        max(0, (P_ref - Profit_opt_matrix(a,:)) ./ (abs(P_ref) + eps) * 100);

end


%% ================================================================
%  COLORI E ETICHETTE
%% ================================================================

col = parula(nA + 1);
col = col(1:nA, :);

leg_alpha = arrayfun( ...
    @(x) sprintf('\\alpha = %.1f', x), ...
    AlphaVET, ...
    'UniformOutput', false);

mese = 3600 * 24 * 30 / 1000;   % EUR/s -> kEUR/mese

xlab_L = '\Lambda [tasks/s]';


%% ================================================================
%  FIGURE 1
%  N_VM* vs LAMBDA
%% ================================================================

[fig, ax] = new_fig('Figure 1 — Optimal number of VMs', fig_pos);

for a = 1:nA

    plot( ...
        ax, ...
        LambdaVET, ...
        N_opt_matrix(a,:), ...
        '-', ...
        'LineWidth', 1.8, ...
        'Color', col(a,:));

end

grid(ax, 'on');
box(ax, 'on');

xlabel(ax, xlab_L);
ylabel(ax, 'N_{VM}^* [active VMs]');

set_sweep_xlim(ax, LambdaVET);
set_nice_ylim(ax, N_opt_matrix(:), 6);

legend(ax, leg_alpha, 'Location', 'northwest');

save_fig(fig, 'L1_1_N_opt_vs_lambda', cfg_plot);


%% ================================================================
%  FIGURE 2
%  VALIDAZIONE FORMA CHIUSA (alpha di riferimento)
%% ================================================================

[fig, ax] = new_fig('Figure 2 — Closed-form validation (reference alpha)', fig_pos);

h1 = plot( ...
    ax, ...
    LambdaVET, ...
    N_star_ref, ...
    '-', ...
    'LineWidth', 1.8, ...
    'Color', col_exh);

h2 = plot( ...
    ax, ...
    LambdaVET, ...
    N_approx_ref, ...
    '--', ...
    'LineWidth', 1.8, ...
    'Color', col_cf);

grid(ax, 'on');
box(ax, 'on');

xlabel(ax, xlab_L);
ylabel(ax, 'N_{VM}^* [active VMs]');

set_sweep_xlim(ax, LambdaVET);
set_nice_ylim(ax, [N_star_ref(:); N_approx_ref(:)], 6);

lgd = legend( ...
    ax, ...
    [h1 h2], ...
    {'Exhaustive search', 'Closed-form approximation'}, ...
    'Location', 'northwest');

lgd.Title.String = sprintf('\\alpha = %.1f', AlphaVET(idx_alpha_ref));

save_fig( ...
    fig, ...
    sprintf('L1_2_closed_form_validation_alpha_%s', ...
        strrep(sprintf('%.1f', AlphaVET(idx_alpha_ref)), '.', 'p')), ...
    cfg_plot);


%% ================================================================
%  FIGURE 3a-3f
%  VALIDAZIONE FORMA CHIUSA, PER OGNI alpha
%% ================================================================

for a = 1:nA

    [fig, ax] = new_fig( ...
        sprintf('Figure 3%c — Closed-form validation (alpha = %.1f)', ...
            char('a' + a - 1), AlphaVET(a)), ...
        fig_pos);

    h1 = plot( ...
        ax, ...
        LambdaVET, ...
        N_opt_matrix(a,:), ...
        '-', ...
        'LineWidth', 1.8, ...
        'Color', col_exh);

    h2 = plot( ...
        ax, ...
        LambdaVET, ...
        N_approx_matrix(a,:), ...
        '--', ...
        'LineWidth', 1.8, ...
        'Color', col_cf);

    grid(ax, 'on');
    box(ax, 'on');

    xlabel(ax, xlab_L);
    ylabel(ax, 'N_{VM}^* [active VMs]');

    set_sweep_xlim(ax, LambdaVET);
    set_nice_ylim(ax, [N_opt_matrix(a,:), N_approx_matrix(a,:)], 6);

    lgd = legend( ...
        ax, ...
        [h1 h2], ...
        {'Exhaustive search', 'Closed-form approximation'}, ...
        'Location', 'northwest');

    lgd.Title.String = leg_alpha{a};

    save_fig( ...
        fig, ...
        sprintf('L1_3%c_closed_form_alpha_%s', ...
            char('a' + a - 1), ...
            strrep(sprintf('%.1f', AlphaVET(a)), '.', 'p')), ...
        cfg_plot);

end


%% ================================================================
%  FIGURE 4
%  DEVIAZIONE DI PROFITTO: FORMA CHIUSA vs ESAUSTIVO
%% ================================================================

[fig, ax] = new_fig('Figure 4 — Profit deviation, closed form vs exhaustive', fig_pos);

for a = 1:nA

    plot( ...
        ax, ...
        LambdaVET, ...
        Profit_Loss_CF(a,:) * mese, ...
        '-', ...
        'LineWidth', 1.8, ...
        'Color', col(a,:));

end

grid(ax, 'on');
box(ax, 'on');

xlabel(ax, xlab_L);
ylabel(ax, 'Profit deviation [k€/month]');

set_sweep_xlim(ax, LambdaVET);
set_nice_ylim(ax, Profit_Loss_CF(:) * mese, 6);

legend(ax, leg_alpha, 'Location', 'best');

save_fig(fig, 'L1_4_profit_deviation_cf', cfg_plot);


%% ================================================================
%  FIGURE 5
%  DEVIAZIONE DI POTENZA: FORMA CHIUSA vs ESAUSTIVO
%% ================================================================

[fig, ax] = new_fig('Figure 5 — Power deviation, closed form vs exhaustive', fig_pos);

for a = 1:nA

    plot( ...
        ax, ...
        LambdaVET, ...
        Power_Loss_CF(a,:), ...
        '-', ...
        'LineWidth', 1.8, ...
        'Color', col(a,:));

end

grid(ax, 'on');
box(ax, 'on');

xlabel(ax, xlab_L);
ylabel(ax, 'Total power deviation [W]');

set_sweep_xlim(ax, LambdaVET);
set_nice_ylim(ax, Power_Loss_CF(:), 6);

legend(ax, leg_alpha, 'Location', 'best');

save_fig(fig, 'L1_5_power_deviation_cf', cfg_plot);


%% ================================================================
%  FIGURE 6
%  PROFITTO NETTO MENSILE
%% ================================================================

[fig, ax] = new_fig('Figure 6 — Monthly net profit', fig_pos);

for a = 1:nA

    plot( ...
        ax, ...
        LambdaVET, ...
        Profit_opt_matrix(a,:) * mese, ...
        '-', ...
        'LineWidth', 1.8, ...
        'Color', col(a,:));

end

grid(ax, 'on');
box(ax, 'on');

xlabel(ax, xlab_L);
ylabel(ax, 'Net profit \Pi [k€/month]');

set_sweep_xlim(ax, LambdaVET);
set_nice_ylim(ax, Profit_opt_matrix(:) * mese, 6);

legend(ax, leg_alpha, 'Location', 'northwest');

save_fig(fig, 'L1_6_monthly_profit', cfg_plot);


%% ================================================================
%  FIGURE 7
%  PROFITTO NETTO MENSILE (SCALA LOGARITMICA)
%
%  Sulla scala log sono rappresentabili solo valori positivi:
%  eventuali punti con profitto <= 0 non vengono disegnati.
%% ================================================================

[fig, ax] = new_fig('Figure 7 — Monthly net profit (log scale)', fig_pos);

Yp = Profit_opt_matrix * mese;

if any(Yp(isfinite(Yp)) <= 0)

    warning([ ...
        'Sono presenti valori di profitto <= 0: ' ...
        'la scala logaritmica non puo'' rappresentarli.']);

end

for a = 1:nA

    plot( ...
        ax, ...
        LambdaVET, ...
        Yp(a,:), ...
        '-', ...
        'LineWidth', 1.8, ...
        'Color', col(a,:));

end

set(ax, 'YScale', 'log');

grid(ax, 'on');
box(ax, 'on');

xlabel(ax, xlab_L);
ylabel(ax, 'Net profit \Pi [k€/month]');

set_sweep_xlim(ax, LambdaVET);
set_nice_log_ylim(ax, Yp(:));

legend(ax, leg_alpha, 'Location', 'southeast');

save_fig(fig, 'L1_7_monthly_profit_log', cfg_plot);


%% ================================================================
%  FIGURE 8
%  POTENZA TOTALE (OVERHEAD INCLUSO)
%% ================================================================

[fig, ax] = new_fig('Figure 8 — Total power consumption', fig_pos);

for a = 1:nA

    plot( ...
        ax, ...
        LambdaVET, ...
        Power_total_opt_matrix(a,:), ...
        '-', ...
        'LineWidth', 1.8, ...
        'Color', col(a,:));

end

grid(ax, 'on');
box(ax, 'on');

xlabel(ax, xlab_L);
ylabel(ax, 'Total power [W] (platform overhead included)');

set_sweep_xlim(ax, LambdaVET);
set_nice_ylim(ax, Power_total_opt_matrix(:), 6);

legend(ax, leg_alpha, 'Location', 'northwest');

save_fig(fig, 'L1_8_total_power', cfg_plot);


%% ================================================================
%  FIGURE 9
%  SCOMPOSIZIONE: PARTE CONTROLLABILE vs OVERHEAD FISSO
%% ================================================================

[fig, ax] = new_fig('Figure 9 — Power budget breakdown', fig_pos);

P_ovh = P.S_pool * P.P_base;

hc = plot( ...
    ax, ...
    LambdaVET, ...
    Power_var_opt_matrix(idx_alpha_ref,:), ...
    '-', ...
    'LineWidth', 1.8, ...
    'Color', col_exh);

ho = plot( ...
    ax, ...
    [min(LambdaVET) max(LambdaVET)], ...
    [P_ovh P_ovh], ...
    '--', ...
    'LineWidth', 1.8, ...
    'Color', col_ovh);

grid(ax, 'on');
box(ax, 'on');

xlabel(ax, xlab_L);
ylabel(ax, 'Power [W]');

set_sweep_xlim(ax, LambdaVET);

set_nice_ylim( ...
    ax, ...
    [Power_var_opt_matrix(idx_alpha_ref,:)'; P_ovh], ...
    6);

legend( ...
    ax, ...
    [hc ho], ...
    { ...
    sprintf('Controllable part, \\alpha = %.1f (N_{VM}P_{idle} + dynamic)', ...
        AlphaVET(idx_alpha_ref)), ...
    sprintf('Fixed overhead S_{pool}P_{base} = %.0f W', P_ovh)}, ...
    'Location', 'best');

save_fig(fig, 'L1_9_power_breakdown', cfg_plot);


%% ================================================================
%  FIGURE 10
%  PERDITA DI PROFITTO (COSTO OPPORTUNITA')
%% ================================================================

[fig, ax] = new_fig('Figure 10 — Profit loss of the energy-aware choice', fig_pos);

Profit_Benchmark = Profit_opt_matrix(idx_ref, :);

Yl = (Profit_Benchmark - Profit_opt_matrix) * mese;

for a = 1:nA

    plot( ...
        ax, ...
        LambdaVET, ...
        Yl(a,:), ...
        '-', ...
        'LineWidth', 1.8, ...
        'Color', col(a,:));

end

grid(ax, 'on');
box(ax, 'on');

xlabel(ax, xlab_L);

ylabel( ...
    ax, ...
    sprintf('Profit loss w.r.t. \\alpha = %.1f [k€/month]', AlphaVET(idx_ref)));

set_sweep_xlim(ax, LambdaVET);
set_nice_ylim(ax, Yl(:), 6);

legend(ax, leg_alpha, 'Location', 'northwest');

save_fig(fig, 'L1_10_profit_loss_sustainability', cfg_plot);


%% ================================================================
%  FIGURE 11-13
%  HEATMAP
%
%  La riga alpha = 1 e' il riferimento: NaN (non disegnata).
%% ================================================================

Energy_Saving_Pct_ctrl(idx_ref,:)  = NaN;
Energy_Saving_Pct_total(idx_ref,:) = NaN;
Profit_Loss_Pct(idx_ref,:)         = NaN;

plot_heatmap( ...
    LambdaVET, AlphaVET, Energy_Saving_Pct_ctrl, ...
    'Energy saving, controllable part [%]', [], ...
    'Figure 11 — Energy saving (controllable part)', ...
    'L1_11_heatmap_energy_saving_ctrl', ...
    fig_pos, cfg_plot);

plot_heatmap( ...
    LambdaVET, AlphaVET, Energy_Saving_Pct_total, ...
    'Energy saving, total power [%]', [], ...
    'Figure 12 — Energy saving (total power)', ...
    'L1_12_heatmap_energy_saving_total', ...
    fig_pos, cfg_plot);

% La scala e' saturata al 50%: la dinamica utile sta entro il 50%,
% il resto sono outlier.
plot_heatmap( ...
    LambdaVET, AlphaVET, Profit_Loss_Pct, ...
    'Profit loss [%] (saturated at 50%)', [0 50], ...
    'Figure 13 — Profit loss percentage', ...
    'L1_13_heatmap_profit_loss', ...
    fig_pos, cfg_plot);


%% ================================================================
%  FINE
%% ================================================================

fprintf( ...
    '\nFigure salvate in "%s".\n', ...
    cfg_plot.out_dir);

fprintf( ...
    'Analisi Layer 1 completata.\n');


%% ================================================================
%  FUNZIONI LOCALI - MODELLO
%% ================================================================

function e = layer1_eval(Lambda, P)
% Profilo di profitto/potenza/feasibility su N_VM = 1..N_max per un dato Lambda.

N_VM  = (1:P.N_max).';
Nstab = floor(Lambda .* P.tau_p ./ P.r_vm) + 1;
rho   = (Lambda * P.tau_p) ./ (P.r_vm .* N_VM);

% Coda (Allen-Cunneen per E[Wq])
Ewq  = inf(size(N_VM));
Cs2  = (P.sigma_p / P.tau_p)^2;
expo = sqrt(2*(P.r_vm+1)) - 1;

idx_ok = (rho > 0) & (rho < 1);

Ewq(idx_ok) = ...
    ((1+Cs2)/2) .* (rho(idx_ok).^expo) ./ ...
    ((P.r_vm/P.tau_p) .* (1 - rho(idx_ok)));

% Profitto
P_ok = zeros(size(N_VM));

idx_p = isfinite(Ewq) & (Ewq > 0);

P_ok(idx_p) = 1 - exp(-P.Dqueue ./ Ewq(idx_p));
P_ok = min(1, max(0, P_ok));

Revenue = P.p_task .* (Lambda .* P_ok);
Cost    = P.kappa0 + P.kappa1 .* N_VM;       % kappa1: costo PER VM
Profit  = Revenue - Cost;

% Potenza
Power_dynamic = Lambda * P.tau_p * P.k_p * (P.f_core^3);   % indip. da N_VM
Power_var     = N_VM .* P.P_idle + Power_dynamic;          % parte controllabile
Power_total   = Power_var + P.S_pool * P.P_base;           % + overhead fisso

% Energy-neutrality aggregata sul pool: upper bound su N_VM
N_cap = floor((P.S_pool*(P.P_avg - P.P_base) - Power_dynamic) / P.P_idle);

e.N_VM = N_VM;
e.Nstab = Nstab;
e.N_cap = N_cap;
e.Profit = Profit;
e.Power_var = Power_var;
e.Power_total = Power_total;
e.feas = (N_VM >= Nstab) & (N_VM <= N_cap);
e.Cs2 = Cs2;
e.expo = expo;

end


%% ================================================================

function out = layer1_opt(Lambda, alpha, P)
% Ricerca esaustiva dell'ottimo + soluzione in forma chiusa.

e = layer1_eval(Lambda, P);

out = struct( ...
    'N_opt', NaN, ...
    'Profit_opt', NaN, ...
    'Power_var_opt', NaN, ...
    'Power_total_opt', NaN, ...
    'Utility_max', NaN, ...
    'N_approx', NaN, ...
    'Profit_cf', NaN, ...
    'Power_var_cf', NaN, ...
    'Power_total_cf', NaN, ...
    'cap_active', false, ...
    'feasible', false);

if ~any(e.feas)
    return;     % nessuna intersezione stabilita'/energia
end

out.feasible = true;

Profit_norm = zeros(size(e.N_VM));
Power_norm  = zeros(size(e.N_VM));

Profit_norm(e.feas) = ...
    (e.Profit(e.feas) - P.P_min_global) ./ ...
    (P.P_max_global - P.P_min_global);

Power_norm(e.feas) = ...
    (e.Power_var(e.feas) - P.E_min_global) ./ ...
    (P.E_max_global - P.E_min_global);

Utility = alpha .* Profit_norm - (1 - alpha) .* Power_norm;

Utility(~e.feas) = -inf;

[Umax, idx] = max(Utility);

out.N_opt           = e.N_VM(idx);
out.Profit_opt      = e.Profit(idx);
out.Power_var_opt   = e.Power_var(idx);
out.Power_total_opt = e.Power_total(idx);
out.Utility_max     = Umax;
out.cap_active      = (out.N_opt == e.N_cap);

% --- Forma chiusa: dP/dN_VM = P_idle (Power_dynamic non dipende da N) ---
rho_fixed = 0.55;

a0 = (1 - e.expo) * rho_fixed^e.expo;
a1 = e.expo * rho_fixed^(e.expo - 1);

profit_weight = alpha / (P.P_max_global - P.P_min_global);
energy_weight = (1 - alpha) / (P.E_max_global - P.E_min_global);

N_approx = (Lambda * P.tau_p / P.r_vm) + ...
    (((1+e.Cs2) * (a0+a1) * Lambda * P.tau_p^2) / ...
     (2 * P.r_vm^2 * P.Dqueue)) * ...
    log((2 * profit_weight * P.p_task * P.r_vm^2 * P.Dqueue) / ...
        ((profit_weight * P.kappa1 + energy_weight * P.P_idle) * ...
         (1+e.Cs2) * (a0+a1) * P.tau_p^2));

N_approx = ceil(min(P.N_max, max(e.Nstab, N_approx)));

out.N_approx       = N_approx;
out.Profit_cf      = e.Profit(N_approx);
out.Power_var_cf   = e.Power_var(N_approx);
out.Power_total_cf = e.Power_total(N_approx);

end


%% ================================================================
%  FUNZIONI LOCALI - GRAFICA
%% ================================================================

function [fig, ax] = new_fig(name, pos)

fig = figure( ...
    'Color', 'w', ...
    'Position', pos, ...
    'Name', name, ...
    'NumberTitle', 'off');

ax = axes(fig);

hold(ax, 'on');

end


%% ================================================================

function plot_heatmap(Lx, Ay, Z, cbar_label, clim_v, name, base, pos, cfg_plot)

[fig, ax] = new_fig(name, pos);

imagesc(ax, Lx, Ay, Z);

set(ax, 'YDir', 'normal');

colormap(ax, parula);

if ~isempty(clim_v)
    clim(ax, clim_v);
end

cb = colorbar(ax);
cb.Label.String = cbar_label;

box(ax, 'on');

xlabel(ax, '\Lambda [tasks/s]');
ylabel(ax, '\alpha');

set_sweep_xlim(ax, Lx);

% Asse alpha centrato sulle celle: tick = valori di alpha
dA = mean(diff(Ay));

ylim(ax, [Ay(1) - dA/2, Ay(end) + dA/2]);
yticks(ax, Ay);

save_fig(fig, base, cfg_plot);

end


%% ================================================================
%  SWEEP X-AXIS
%% ================================================================

function set_sweep_xlim(ax, x)

% Asse x con estremi coincidenti con quelli dello sweep e passo "nice".

x = double(x(:));

x = x(isfinite(x));

if isempty(x)
    return;
end

lo = min(x);
hi = max(x);

step = nice_step((hi - lo) / 7);

ticks = lo:step:hi;

if abs(ticks(end) - hi) > 1e-9 * max(1, abs(hi))
    ticks(end+1) = hi;
end

xlim(ax, [lo hi]);
xticks(ax, ticks);

end


%% ================================================================
%  NICE LINEAR Y-AXIS
%% ================================================================

function set_nice_ylim(ax, y, n_intervals)

% Imposta un asse lineare leggibile: passo "nice", limiti arrotondati
% verso l'esterno, tick multipli dello stesso passo, tick estremi
% coincidenti con i bordi del box.

if nargin < 3
    n_intervals = 6;
end

y = double(y(:));

y = y(isfinite(y));

if isempty(y)
    return;
end

ymin_data = min(y);
ymax_data = max(y);

% Caso costante
if ymin_data == ymax_data

    if ymin_data == 0

        ymin = -1;
        ymax = 1;
        step = 1;

    else

        step = nice_step( ...
            abs(ymin_data) / n_intervals);

        if step <= 0 || ~isfinite(step)
            step = 1;
        end

        ymin = floor(ymin_data / step) * step;
        ymax = ceil(ymax_data / step) * step;

        if ymin == ymax
            ymin = ymin - step;
            ymax = ymax + step;
        end

    end

else

    raw_range = ymax_data - ymin_data;

    step = nice_step( ...
        raw_range / n_intervals);

    ymin = floor(ymin_data / step) * step;
    ymax = ceil(ymax_data / step) * step;

end

ymin = clean_number(ymin, step);
ymax = clean_number(ymax, step);

ticks = ymin:step:ymax;

ticks(end) = ymax;

ylim(ax, [ymin ymax]);
yticks(ax, ticks);

end


%% ================================================================
%  NICE LOGARITHMIC Y-AXIS
%% ================================================================

function set_nice_log_ylim(ax, y)

% Asse logaritmico con estremi leggibili: dati sempre contenuti,
% limiti su griglia 1-2-5, nessun padding arbitrario.

y = double(y(:));

y = y(isfinite(y) & y > 0);

if isempty(y)
    return;
end

ymin_data = min(y);
ymax_data = max(y);

e_min = floor(log10(ymin_data));
e_max = ceil(log10(ymax_data));

ticks = [];

for e = e_min:e_max

    base = 10^e;

    ticks = [ ...
        ticks, ...
        1*base, ...
        2*base, ...
        5*base]; %#ok<AGROW>

end

ticks = unique(ticks);
ticks = ticks(ticks > 0);

idx_low = find(ticks <= ymin_data, 1, 'last');

if isempty(idx_low)
    ymin = ticks(1);
else
    ymin = ticks(idx_low);
end

idx_high = find(ticks >= ymax_data, 1, 'first');

if isempty(idx_high)
    ymax = ticks(end);
else
    ymax = ticks(idx_high);
end

if ymin == ymax

    e = floor(log10(ymin));

    local_ticks = ...
        [1 2 5] * 10^e;

    lower = local_ticks( ...
        local_ticks <= ymin);

    upper = local_ticks( ...
        local_ticks >= ymax);

    if ~isempty(lower)
        ymin = lower(end);
    end

    if ~isempty(upper)
        ymax = upper(1);
    end

    if ymin == ymax

        ymin = ymin / 2;
        ymax = ymax * 2;

    end

end

ticks = [];

for e = floor(log10(ymin)):ceil(log10(ymax))

    base = 10^e;

    ticks = [ ...
        ticks, ...
        1*base, ...
        2*base, ...
        5*base]; %#ok<AGROW>

end

ticks = unique(ticks);

ticks = ticks( ...
    ticks >= ymin & ...
    ticks <= ymax);

ticks = unique([ymin, ticks, ymax]);

ylim(ax, [ymin ymax]);
yticks(ax, ticks);

end


%% ================================================================
%  NICE STEP
%% ================================================================

function step = nice_step(raw_step)

% Passi preferiti: 1, 2, 2.5, 5, 10 (moltiplicati per 10^n)

if raw_step <= 0 || ~isfinite(raw_step)

    step = 1;

    return;

end

p = 10^floor(log10(raw_step));

r = raw_step / p;

if r <= 1

    m = 1;

elseif r <= 2

    m = 2;

elseif r <= 2.5

    m = 2.5;

elseif r <= 5

    m = 5;

else

    m = 10;

end

step = m * p;

end


%% ================================================================
%  CLEAN NUMBER
%% ================================================================

function x = clean_number(x, step)

% Riduce piccoli errori floating point (0.30000000000000004 -> 0.3)

if step == 0
    return;
end

x = round(x / step) * step;

end


%% ================================================================
%  SAVE FIGURE
%% ================================================================

function save_fig(fig, base, cfg_plot)

set( ...
    findall(fig, '-property', 'FontName'), ...
    'FontName', ...
    cfg_plot.font);

exportgraphics( ...
    fig, ...
    fullfile(cfg_plot.out_dir, [base '.png']), ...
    'Resolution', ...
    cfg_plot.png_dpi);

if cfg_plot.save_pdf

    exportgraphics( ...
        fig, ...
        fullfile(cfg_plot.out_dir, [base '.pdf']), ...
        'ContentType', ...
        'vector');

end

end





% clear; clc; close all;
% %% ================================================================
% %  LAYER 1 - ANALISI PARAMETRICA (script unico, nuova formulazione multi-VM)
% % ------------------------------------------------------------------
% %  Variabile di decisione: N_VM (VM attive nel pool), N_VM in [1, N_MAX].
% %  Vincoli:  N_VM >= Nstab (stabilita' coda)  e  N_VM <= N_cap
% %            (energy-neutrality aggregata sul pool).
% %  Potenza:  Power_var = N_VM*P_idle + dinamica (leva controllabile)
% %            Power_fixed = S_pool*P_base (offset costante, solo report)
% %  Forma chiusa: dP/dN_VM = P_idle (nessun termine r_vm*k_p*f^3).
% %
% %  Dipendenza esterna: scenario_data.mat (S_pool, P_avg da harvesting
% %  reale). Se non lo vuoi usare, imposta USE_SCENARIO = false e compila
% %  i valori manuali qui sotto.
% %% ================================================================
% 
% %% === CONFIGURAZIONE ===
% N_MAX        = 25;      % spazio di ricerca N_VM in [1, N_MAX]
% USE_SCENARIO = true;
% 
% % Parametri del Block 2 (devono coincidere con il driver)
% dt_step    = 60;        % [s]
% p_base_val = 2.95;      % [Wh/slot] housekeeping per satellite
% p_standby  = 1.333;     % [Wh/slot] consumo statico di una VM
% 
% % Valori manuali (usati solo se USE_SCENARIO = false)
% S_pool_manual = 80;     % satelliti nel pool
% P_avg_manual  = NaN;    % [W] potenza media raccolta per satellite
% 
% %% === PARAMETERS ===
% P = struct();
% P.N_max = N_MAX;
% 
% % --- Scenario ---
% if USE_SCENARIO
%     if ~isfile('scenario_data.mat')
%         error(['scenario_data.mat assente nella cwd (%s). Eseguire dalla cartella ' ...
%                'del progetto, oppure impostare USE_SCENARIO = false.'], pwd);
%     end
%     ds = load('scenario_data.mat', 'V', 'H_profile_real', 'S_pool', 'root_idx', 'dt_step');
%     if ds.dt_step ~= dt_step
%         error('dt_step incoerente (scenario %g s, script %g s).', ds.dt_step, dt_step);
%     end
%     pool_rows = setdiff(1:size(ds.V,1), ds.root_idx);
%     H_pool    = ds.H_profile_real(pool_rows, :);
%     P.S_pool  = ds.S_pool;
%     P.P_avg   = mean(H_pool, 'all') * 3600 / dt_step;       % [W]
% else
%     assert(~isnan(P_avg_manual), 'Impostare P_avg_manual (W).');
%     P.S_pool = S_pool_manual;
%     P.P_avg  = P_avg_manual;
% end
% 
% % --- Consumi (Wh/slot -> W) ---
% P.P_base = p_base_val * 3600 / dt_step;
% P.P_idle = p_standby  * 3600 / dt_step;
% 
% % --- Processing ---
% P.r_vm    = 8;               % core PER VM
% P.f_core  = 3.2*1e9;         % [Hz]
% c_min     = 0.1*1e9;
% c_max     = 0.3*1e9;
% c_mean    = (c_min+c_max)/2;
% c_dev     = (c_max-c_min)/sqrt(12);
% P.tau_p   = c_mean/P.f_core;
% P.sigma_p = c_dev/P.f_core;
% 
% % --- Economics ---
% tot_users = 48000;
% P.kappa0  = tot_users * 30 * 12 / (365*24*3600);   % [EUR/s] leasing fisso
% P.kappa1  = 196 * 12 * 30 / (365*24*3600);         % [EUR/s] leasing PER VM (da ricalibrare)
% P.p_task  = 0.003;                                 % [EUR/task]
% 
% % --- Consumo dinamico ---
% P.k_p = 5*1e-28;
% 
% % --- Delay budget ---
% Delay_max               = 0.15;
% sat_communication_delay = 0.05;
% P.Dqueue = Delay_max - P.tau_p - sat_communication_delay;
% if P.Dqueue <= 0, error('Delay budget negativo.'); end
% 
% % --- Sweep ---
% LambdaVET = 200:1:1600;                % [tasks/s]
% AlphaVET  = [0,0.2,0.4,0.6,0.8,1];
% alpha_ref = 0.5;
% 
% %% === GLOBAL NORMALIZATION PRECOMPUTATION ===
% Profit_all   = [];
% PowerVar_all = [];
% for Lambda = LambdaVET
%     e = layer1_eval(Lambda, P);
%     Profit_all   = [Profit_all;   e.Profit(e.feas)];     %#ok<AGROW>
%     PowerVar_all = [PowerVar_all; e.Power_var(e.feas)];  %#ok<AGROW>
% end
% if isempty(Profit_all)
%     error(['Set ammissibile vuoto su tutto LambdaVET: stabilita'' e budget ' ...
%            'energetico non si intersecano (P_avg=%.1f W, P_base=%.1f W, S_pool=%d).'], ...
%            P.P_avg, P.P_base, P.S_pool);
% end
% P.P_min_global = min(Profit_all);
% P.P_max_global = max(Profit_all);
% P.E_min_global = min(PowerVar_all);
% P.E_max_global = max(PowerVar_all);
% 
% fprintf('\n=== PARAMETRI ===\n');
% fprintf('S_pool = %d | N_max = %d | P_base = %.1f W | P_idle = %.1f W | P_avg = %.1f W\n', ...
%     P.S_pool, P.N_max, P.P_base, P.P_idle, P.P_avg);
% fprintf('Budget VM = S_pool*(P_avg-P_base) = %.0f W | overhead fisso = %.0f W\n', ...
%     P.S_pool*(P.P_avg-P.P_base), P.S_pool*P.P_base);
% fprintf('\n=== GLOBAL NORMALIZATION ===\n');
% fprintf('Profit range     : [%f , %f]\n', P.P_min_global, P.P_max_global);
% fprintf('Power (var) range: [%f , %f]\n\n', P.E_min_global, P.E_max_global);
% 
% %% === SIMULATION ===
% nA = numel(AlphaVET); nL = numel(LambdaVET);
% N_opt_matrix           = NaN(nA, nL);
% Profit_opt_matrix      = NaN(nA, nL);
% Power_var_opt_matrix   = NaN(nA, nL);
% Power_total_opt_matrix = NaN(nA, nL);
% Utility_opt_matrix     = NaN(nA, nL);
% N_approx_matrix        = NaN(nA, nL);
% Profit_cf_matrix       = NaN(nA, nL);
% Power_var_cf_matrix    = NaN(nA, nL);
% Power_total_cf_matrix  = NaN(nA, nL);
% cap_active_matrix      = false(nA, nL);
% 
% [~, idx_alpha_ref] = min(abs(AlphaVET - alpha_ref));
% 
% for a = 1:nA
%     for i = 1:nL
%         res = layer1_opt(LambdaVET(i), AlphaVET(a), P);
%         N_opt_matrix(a,i)           = res.N_opt;
%         Profit_opt_matrix(a,i)      = res.Profit_opt;
%         Power_var_opt_matrix(a,i)   = res.Power_var_opt;
%         Power_total_opt_matrix(a,i) = res.Power_total_opt;
%         Utility_opt_matrix(a,i)     = res.Utility_max;
%         N_approx_matrix(a,i)        = res.N_approx;
%         Profit_cf_matrix(a,i)       = res.Profit_cf;
%         Power_var_cf_matrix(a,i)    = res.Power_var_cf;
%         Power_total_cf_matrix(a,i)  = res.Power_total_cf;
%         cap_active_matrix(a,i)      = res.cap_active;
%     end
% end
% N_star_ref   = N_opt_matrix(idx_alpha_ref, :);
% N_approx_ref = N_approx_matrix(idx_alpha_ref, :);
% 
% Profit_Loss_CF = Profit_opt_matrix - Profit_cf_matrix;
% Power_Loss_CF  = Power_total_opt_matrix - Power_total_cf_matrix;  % delta identico var/total
% 
% fprintf('Punti infeasible: %d su %d | punti con cap energetico attivo: %d\n', ...
%     sum(isnan(N_opt_matrix(:))), numel(N_opt_matrix), sum(cap_active_matrix(:)));
% 
% %% === ANALISI COSTO MARGINALE E PERCENTUALI ===
% [~, idx_ref] = max(AlphaVET);   % riferimento: alpha = 1 (max profitto)
% 
% Energy_Saving_Pct_ctrl  = zeros(nA, nL);
% Energy_Saving_Pct_total = zeros(nA, nL);
% Profit_Loss_Pct         = zeros(nA, nL);
% 
% for a = 1:nA
%     if a == idx_ref, continue; end
%     P_ref    = Profit_opt_matrix(idx_ref, :);
%     Evar_ref = Power_var_opt_matrix(idx_ref, :);
%     Etot_ref = Power_total_opt_matrix(idx_ref, :);
% 
%     Energy_Saving_Pct_ctrl(a,:)  = max(0, (Evar_ref - Power_var_opt_matrix(a,:))   ./ Evar_ref * 100);
%     Energy_Saving_Pct_total(a,:) = max(0, (Etot_ref - Power_total_opt_matrix(a,:)) ./ Etot_ref * 100);
%     Profit_Loss_Pct(a,:)         = max(0, (P_ref - Profit_opt_matrix(a,:)) ./ (abs(P_ref) + eps) * 100);
% end
% 
% %% === PLOTTING ===
% colori = {'b', 'g', 'r', 'm', 'y', 'black'};
% leg_alpha = arrayfun(@(x) sprintf('\\alpha = %.1f', x), AlphaVET, 'UniformOutput', false);
% mese = 3600*24*30/1000;   % EUR/s -> kEUR/mese
% 
% % 1. N_VM ottimo vs Lambda
% figure('Name', 'Optimal VM (N_{VM}^*)');
% hold on; grid on;
% for a = 1:nA
%     plot(LambdaVET, N_opt_matrix(a,:), 'LineWidth', 2, 'Color', colori{mod(a-1,numel(colori))+1});
% end
% xlabel('\Lambda [tasks/s]', 'FontSize', 14);
% ylabel('N_{VM}^* [# VM attive]', 'FontSize', 14);
% legend(leg_alpha, 'Location', 'NorthWest', 'FontSize', 12);
% title('Tradeoff N_{VM}^* in base ad \alpha', 'FontSize', 14);
% ylim([1 P.N_max]);
% exportgraphics(gcf, 'fig_N_opt_vs_lambda.png', 'Resolution', 300);
% 
% % Closed form vs esaustivo (alpha = 0.5)
% figure('Name','Closed-form validation (alpha = 0.5)');
% hold on; grid on;
% plot(LambdaVET, N_star_ref,   'b-',  'LineWidth', 2);
% plot(LambdaVET, N_approx_ref, 'r--', 'LineWidth', 2);
% xlabel('\Lambda [tasks/s]'); ylabel('N_{VM}^*');
% legend('Optimal (exhaustive search)', 'Closed-form approximation');
% title('Validation of closed-form solution for \alpha = 0.5');
% exportgraphics(gcf, 'fig_closed_form_validation_alpha0.5.png', 'Resolution', 300);
% 
% % Closed-form validation per ogni alpha
% for a = 1:nA
%     figure('Color','w'); hold on; grid on;
%     plot(LambdaVET, N_opt_matrix(a,:),    'b-',  'LineWidth', 2);
%     plot(LambdaVET, N_approx_matrix(a,:), 'r--', 'LineWidth', 2);
%     xlabel('\Lambda [tasks/s]'); ylabel('N_{VM}^*');
%     title(sprintf('\\alpha = %.1f', AlphaVET(a)));
%     ylim([1 P.N_max]); xlim([200 1600]);
%     legend('Exhaustive', 'Closed-form', 'Location', 'best');
%     exportgraphics(gcf, sprintf('closed_form_alpha_%.1f.png', AlphaVET(a)), 'Resolution', 300);
% end
% 
% % Deviazione profitto closed form vs esaustivo
% figure; hold on; grid on;
% for a = 1:nA
%     plot(LambdaVET, Profit_Loss_CF(a,:) * mese, 'LineWidth', 2);
% end
% xlabel('\Lambda'); ylabel('Profit Deviation [k€/month]');
% title('Profit Deviation: Exhaustive vs Closed-form');
% legend(leg_alpha);
% exportgraphics(gcf, 'fig_profit_deviation_cf.png', 'Resolution', 300);
% 
% % Deviazione potenza closed form vs esaustivo
% figure; hold on; grid on;
% for a = 1:nA
%     plot(LambdaVET, Power_Loss_CF(a,:), 'LineWidth', 2);
% end
% xlabel('\Lambda'); ylabel('Power Deviation [W]');
% title('Power Deviation: Exhaustive vs Closed-form (totale, overhead incluso)');
% legend(leg_alpha);
% exportgraphics(gcf, 'fig_power_deviation_cf.png', 'Resolution', 300);
% 
% % 2. Profitto netto mensile
% figure('Name', 'Monthly Profit'); hold on; grid on;
% for a = 1:nA
%     plot(LambdaVET, Profit_opt_matrix(a,:) * mese, 'LineWidth', 2, 'Color', colori{mod(a-1,numel(colori))+1});
% end
% xlabel('\Lambda [tasks/s]', 'FontSize', 14);
% ylabel('Profitto Netto \Pi [k€/mese]', 'FontSize', 14);
% legend(leg_alpha, 'Location', 'NorthWest', 'FontSize', 12);
% exportgraphics(gcf, 'fig_monthly_profit.png', 'Resolution', 300);
% 
% figure('Name', 'Monthly Profit semilogy');
% for a = 1:nA
%     semilogy(LambdaVET, Profit_opt_matrix(a,:) * mese, 'LineWidth', 2, 'Color', colori{mod(a-1,numel(colori))+1});
%     hold on; grid on;
% end
% xlabel('\Lambda [tasks/s]', 'FontSize', 14);
% ylabel('Profitto Netto \Pi [k€/mese]', 'FontSize', 14);
% legend(leg_alpha, 'Location', 'SouthEast', 'FontSize', 12);
% title('Profitto Netto (Scala Logaritmica)', 'FontSize', 14);
% exportgraphics(gcf, 'fig_monthly_profit_semilogy.png', 'Resolution', 300);
% 
% % 3. Consumo totale (overhead incluso)
% figure('Name', 'Total Power Consumption'); hold on; grid on;
% for a = 1:nA
%     plot(LambdaVET, Power_total_opt_matrix(a,:), 'LineWidth', 2, 'Color', colori{mod(a-1,numel(colori))+1});
% end
% xlabel('\Lambda [tasks/s]', 'FontSize', 14);
% ylabel('Potenza Totale [W] (incl. overhead piattaforma)', 'FontSize', 14);
% legend(leg_alpha, 'Location', 'NorthWest', 'FontSize', 12);
% title('Consumo Energetico Totale (S_{pool}\cdotP_{base} + N_{VM}\cdotP_{idle} + dinamica)', 'FontSize', 12);
% exportgraphics(gcf, 'fig_total_power_consumption.png', 'Resolution', 300);
% 
% % 3bis. Scomposizione controllabile vs overhead fisso
% figure('Name', 'Power breakdown'); hold on; grid on;
% plot(LambdaVET, Power_var_opt_matrix(idx_alpha_ref,:), 'b-', 'LineWidth', 2, ...
%     'DisplayName', 'Parte controllabile (N_{VM}\cdotP_{idle}+dinamica)');
% yline(P.S_pool*P.P_base, 'r--', 'LineWidth', 2, ...
%     'DisplayName', sprintf('Overhead fisso S_{pool}\\cdotP_{base} = %.0f W', P.S_pool*P.P_base));
% xlabel('\Lambda [tasks/s]', 'FontSize', 14); ylabel('Potenza [W]', 'FontSize', 14);
% title(sprintf('Scomposizione del budget di potenza (\\alpha = %.1f)', AlphaVET(idx_alpha_ref)), 'FontSize', 14);
% legend('Location','best');
% exportgraphics(gcf, 'fig_power_breakdown.png', 'Resolution', 300);
% 
% % 4. Perdita di profitto (costo opportunita')
% Profit_Benchmark = Profit_opt_matrix(idx_ref, :);
% figure('Name', 'Profit Loss for Sustainability'); hold on; grid on;
% for a = 1:nA
%     plot(LambdaVET, (Profit_Benchmark - Profit_opt_matrix(a,:)) * mese, 'LineWidth', 2, ...
%         'Color', colori{mod(a-1,numel(colori))+1});
% end
% xlabel('\Lambda [tasks/s]', 'FontSize', 14);
% ylabel('Perdita di Profitto [k€/mese]', 'FontSize', 14);
% title('Costo Opportunità della scelta Energy-Aware', 'FontSize', 14);
% legend(leg_alpha);
% exportgraphics(gcf, 'fig_profit_loss_sustainability.png', 'Resolution', 300);
% 
% %% === HEATMAP ===
% Energy_Saving_Pct_ctrl(idx_ref,:)  = NaN;
% Energy_Saving_Pct_total(idx_ref,:) = NaN;
% Profit_Loss_Pct(idx_ref,:)         = NaN;
% 
% figure('Name','Energy Saving Percentage (controllable only)', 'Color','w');
% imagesc(LambdaVET, AlphaVET, Energy_Saving_Pct_ctrl);
% set(gca,'YDir','normal');
% xlabel('\Lambda [tasks/s]', 'FontSize',12); ylabel('\alpha', 'FontSize',12);
% title('Energy Saving % (solo leva controllabile: N_{VM}\cdotP_{idle}+dinamica)', 'FontSize',13);
% cb = colorbar; cb.Label.String = 'Energy Saving [%]'; colormap turbo;
% exportgraphics(gcf, 'fig_heatmap_energy_saving_ctrl.png', 'Resolution', 300);
% 
% figure('Name','Energy Saving Percentage (total, overhead included)', 'Color','w');
% imagesc(LambdaVET, AlphaVET, Energy_Saving_Pct_total);
% set(gca,'YDir','normal');
% xlabel('\Lambda [tasks/s]', 'FontSize',12); ylabel('\alpha', 'FontSize',12);
% title('Energy Saving % (budget totale, overhead P_{base} incluso)', 'FontSize',13);
% cb = colorbar; cb.Label.String = 'Energy Saving [%]'; colormap turbo;
% exportgraphics(gcf, 'fig_heatmap_energy_saving_total.png', 'Resolution', 300);
% 
% figure('Name','Profit Loss Percentage', 'Color','w');
% imagesc(LambdaVET, AlphaVET, Profit_Loss_Pct);
% clim([0 50])   % la dinamica utile sta entro il 50%: il resto sono outlier
% set(gca,'YDir','normal');
% xlabel('\Lambda [tasks/s]', 'FontSize',12); ylabel('\alpha', 'FontSize',12);
% title('Profit Loss Percentage', 'FontSize',14);
% cb = colorbar; cb.Label.String = 'Profit Loss [%]'; colormap turbo;
% exportgraphics(gcf, 'fig_heatmap_profit_loss.png', 'Resolution', 300);
% 
% 
% %% ================================================================
% %  FUNZIONI LOCALI
% %% ================================================================
% 
% function e = layer1_eval(Lambda, P)
% % Profilo di profitto/potenza/feasibility su N_VM = 1..N_max per un dato Lambda.
%     N_VM  = (1:P.N_max).';
%     Nstab = floor(Lambda .* P.tau_p ./ P.r_vm) + 1;
%     rho   = (Lambda * P.tau_p) ./ (P.r_vm .* N_VM);
% 
%     % Coda (Allen-Cunneen per E[Wq])
%     Ewq  = inf(size(N_VM));
%     Cs2  = (P.sigma_p / P.tau_p)^2;
%     expo = sqrt(2*(P.r_vm+1)) - 1;
%     idx_ok = (rho > 0) & (rho < 1);
%     Ewq(idx_ok) = ((1+Cs2)/2) .* (rho(idx_ok).^expo) ./ ((P.r_vm/P.tau_p) .* (1 - rho(idx_ok)));
% 
%     % Profitto
%     P_ok = zeros(size(N_VM));
%     idx_p = isfinite(Ewq) & (Ewq > 0);
%     P_ok(idx_p) = 1 - exp(-P.Dqueue ./ Ewq(idx_p));
%     P_ok = min(1, max(0, P_ok));
%     Revenue = P.p_task .* (Lambda .* P_ok);
%     Cost    = P.kappa0 + P.kappa1 .* N_VM;       % kappa1: costo PER VM
%     Profit  = Revenue - Cost;
% 
%     % Potenza
%     Power_dynamic = Lambda * P.tau_p * P.k_p * (P.f_core^3);   % indip. da N_VM
%     Power_var     = N_VM .* P.P_idle + Power_dynamic;          % parte controllabile
%     Power_total   = Power_var + P.S_pool * P.P_base;           % + overhead fisso
% 
%     % Energy-neutrality aggregata sul pool: upper bound su N_VM
%     N_cap = floor((P.S_pool*(P.P_avg - P.P_base) - Power_dynamic) / P.P_idle);
% 
%     e.N_VM = N_VM; e.Nstab = Nstab; e.N_cap = N_cap;
%     e.Profit = Profit; e.Power_var = Power_var; e.Power_total = Power_total;
%     e.feas = (N_VM >= Nstab) & (N_VM <= N_cap);
%     e.Cs2 = Cs2; e.expo = expo;
% end
% 
% function out = layer1_opt(Lambda, alpha, P)
% % Ricerca esaustiva dell'ottimo + soluzione in forma chiusa.
%     e = layer1_eval(Lambda, P);
% 
%     out = struct('N_opt',NaN,'Profit_opt',NaN,'Power_var_opt',NaN,'Power_total_opt',NaN, ...
%                  'Utility_max',NaN,'N_approx',NaN,'Profit_cf',NaN,'Power_var_cf',NaN, ...
%                  'Power_total_cf',NaN,'cap_active',false,'feasible',false);
%     if ~any(e.feas), return; end    % nessuna intersezione stabilita'/energia
%     out.feasible = true;
% 
%     Profit_norm = zeros(size(e.N_VM));
%     Power_norm  = zeros(size(e.N_VM));
%     Profit_norm(e.feas) = (e.Profit(e.feas)    - P.P_min_global) ./ (P.P_max_global - P.P_min_global);
%     Power_norm(e.feas)  = (e.Power_var(e.feas) - P.E_min_global) ./ (P.E_max_global - P.E_min_global);
% 
%     Utility = alpha .* Profit_norm - (1 - alpha) .* Power_norm;
%     Utility(~e.feas) = -inf;
%     [Umax, idx] = max(Utility);
% 
%     out.N_opt           = e.N_VM(idx);
%     out.Profit_opt      = e.Profit(idx);
%     out.Power_var_opt   = e.Power_var(idx);
%     out.Power_total_opt = e.Power_total(idx);
%     out.Utility_max     = Umax;
%     out.cap_active      = (out.N_opt == e.N_cap);
% 
%     % --- Forma chiusa: dP/dN_VM = P_idle (Power_dynamic non dipende da N) ---
%     rho_fixed = 0.55;
%     a0 = (1-e.expo)*rho_fixed^e.expo;
%     a1 = e.expo*rho_fixed^(e.expo-1);
%     profit_weight = alpha / (P.P_max_global - P.P_min_global);
%     energy_weight = (1-alpha) / (P.E_max_global - P.E_min_global);
% 
%     N_approx = (Lambda*P.tau_p/P.r_vm) + ...
%         (((1+e.Cs2)*(a0+a1)*Lambda*P.tau_p^2)/(2*P.r_vm^2*P.Dqueue)) * ...
%         log((2*profit_weight*P.p_task*P.r_vm^2*P.Dqueue) / ...
%             ((profit_weight*P.kappa1 + energy_weight*P.P_idle) * ...
%              (1+e.Cs2)*(a0+a1)*P.tau_p^2));
%     N_approx = ceil(min(P.N_max, max(e.Nstab, N_approx)));
% 
%     out.N_approx       = N_approx;
%     out.Profit_cf      = e.Profit(N_approx);
%     out.Power_var_cf   = e.Power_var(N_approx);
%     out.Power_total_cf = e.Power_total(N_approx);
% end