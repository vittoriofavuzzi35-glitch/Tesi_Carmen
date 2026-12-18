%% ================================================================
%  COMPARE_REDUCED_FULL - ottimizzazione ridotta ai satelliti visibili
%  vs estesa a tutta la costellazione (MPC, Hp fisso)
%
%  Input: D2_24h.mat con
%    cfg / out_red    configurazione ridotta (reduced_visibility = true)
%    cfg_full / out_full  configurazione completa (reduced_visibility = false)
%    env_slim         scenario comune
%
%  Figure:
%
%  FIGURE 1  D1 - Distribuzione del tempo per slot
%  FIGURE 2  D2 - Decomposizione del tempo mediano per slot
%  FIGURE 3  D3 - Tempo per slot nel corso della giornata (timeout)
%  FIGURE 4  D4 - Scaling: work units vs variabili binarie
%  FIGURE 5  D5 - Qualita': std(DoD) tra i visibili nel tempo
%
%  Tabelle (CSV):
%    tab_D2_size_time      dimensione del problema e costo computazionale
%    tab_D2_quality        metriche di qualita' (come analisi Hp)
%    tab_D2_timeout        timeout, superamento dello slot, gap
%    tab_D2_timeout_runs   sequenze di slot consecutivi in time limit
%    tab_D2_decisions      equivalenza delle decisioni e delle traiettorie
%
%  CRITERIO ASSI:
%  - gli estremi osservati devono essere contenuti nell'asse;
%  - i limiti dell'asse sono valori arrotondati ("nice");
%  - il passo dei tick e' uniforme;
%  - il primo e l'ultimo tick coincidono con i bordi del box;
%  - non viene aggiunto padding arbitrario.
%
%  NOTA: waste_Wh e la funzione obiettivo (J_log) NON sono confrontabili
%  fra le due configurazioni (insiemi di satelliti e normalizzazioni
%  diversi) e non vengono usate.
%% ================================================================

clear;
clc;
close all;


%% ================================================================
%  CONFIGURAZIONE
%% ================================================================

cfg_plot = struct();

cfg_plot.data_file   = 'D2_24h.mat';
cfg_plot.out_dir     = 'figs_D2';

cfg_plot.T_warmup    = 30;
cfg_plot.thr_factor  = 1.4;

cfg_plot.time_field  = 'walltime_log';
cfg_plot.win_after   = 10;      % slot successivi a un timeout inclusi nella "finestra di timeout"

cfg_plot.font        = 'Times New Roman';
cfg_plot.font_size   = 11;

cfg_plot.save_pdf    = true;
cfg_plot.png_dpi     = 300;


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

% Colori coerenti per le due formulazioni (stessi blu/arancio dell'analisi Hp)
col2 = [ ...
    0.25 0.45 0.70;     % ridotta
    0.75 0.55 0.30];    % completa

cfg_names = {'Reduced', 'Full'};

cfg_leg = { ...
    'Reduced (visible satellites)', ...
    'Full (whole constellation)'};

col_TL = [0.55 0.25 0.25];     % colore della linea T_L (come analisi Hp)

% Colori della decomposizione del tempo (come Figure 4a Hp)
cB = [ ...
    0.70 0.75 0.82;
    0.82 0.72 0.48;
    0.55 0.68 0.82];

cl_names = { ...
    'Model construction', ...
    'YALMIP', ...
    'Gurobi'};


%% ================================================================
%  1. CARICAMENTO
%% ================================================================

if ~isfile(cfg_plot.data_file)
    error('File "%s" non trovato (cwd: %s).', cfg_plot.data_file, pwd);
end

D = load( ...
    cfg_plot.data_file, ...
    'cfg', ...
    'cfg_full', ...
    'out_red', ...
    'out_full', ...
    'env_slim');

CF  = {D.cfg, D.cfg_full};
OUT = {D.out_red.mpc, D.out_full.mpc};

env = D.env_slim;

assert( ...
    logical(CF{1}.reduced_visibility) && ~logical(CF{2}.reduced_visibility), ...
    'cfg deve essere la ridotta e cfg_full la completa.');


%% ================================================================
%  2. COERENZA DELLE DUE CONFIGURAZIONI
%% ================================================================

chk = {'Hp', 'TimeLimit', 'MIPGap', 'Threads', 'dt_step', ...
       'T_sim', 'lambda_scale', 'n_max_s', 'seed'};

for k = 1:numel(chk)

    if ~isequal(CF{1}.(chk{k}), CF{2}.(chk{k}))

        warning( ...
            'Parametro "%s" diverso fra le due configurazioni.', ...
            chk{k});

    end

end

V_pool = env.V_pool;
E_min1 = env.E_min(1);
E_max1 = env.E_max(1);

dt       = double(CF{1}.dt_step);
TL       = double(CF{1}.TimeLimit);
slot_dur = dt;
Hp       = double(CF{1}.Hp);

fprintf( ...
    'Hp = %g, T_L = %g s, durata slot = %g s, S = %d\n', ...
    Hp, TL, slot_dur, size(V_pool, 1));


%% ================================================================
%  3. FINESTRA COMUNE
%% ================================================================

t_stop = zeros(1, 2);

for c = 1:2

    M = OUT{c};

    if isfield(M, 't_stop')
        t_stop(c) = double(M.t_stop);
    else
        t_stop(c) = double(CF{c}.T_sim);
    end

    if isfield(M, 'truncated') && logical(M.truncated)

        warning( ...
            'Run %s troncato allo slot %d.', ...
            cfg_names{c}, ...
            t_stop(c));

    end

end

T_eff = min(t_stop);

idx_dec = (cfg_plot.T_warmup + 1):T_eff;

if numel(idx_dec) < 10
    error('Finestra comune troppo corta (T_eff = %d).', T_eff);
end


%% ================================================================
%  4. METRICHE
%% ================================================================

Q = cell(1, 2);
K = cell(1, 2);
unmet = zeros(1, 2);

N_dem = double(env.N_demand(1:T_eff));
S_vis = sum(logical(V_pool(:, 1:T_eff)), 1);
lvis_t = N_dem ./ S_vis;

for c = 1:2

    M  = OUT{c};
    ts = t_stop(c);

    g = @(f) getv(M, f, ts);

    % ------------------------------------------------------------
    % Qualita' (stessa funzione dell'analisi Hp)
    % ------------------------------------------------------------

    Q{c} = qual_metrics( ...
        M.DoD_log, ...
        M.E_log, ...
        M.r_log, ...
        M.underflow_log, ...
        V_pool, ...
        E_min1, ...
        idx_dec, ...
        cfg_plot.thr_factor);

    um = g('unmet_log');
    unmet(c) = sum(um(idx_dec));

    % ------------------------------------------------------------
    % Costo computazionale
    % ------------------------------------------------------------

    k = struct();

    k.t_slot   = g(cfg_plot.time_field);

    k.build_t  = g('buildtime_log');
    k.yalmip_t = g('yalmiptime_log');
    k.solver_t = g('solvertime_log');

    k.total_t  = k.build_t + k.yalmip_t + k.solver_t;

    k.t_build_med  = median(k.build_t,  'omitnan');
    k.t_yalmip_med = median(k.yalmip_t, 'omitnan');
    k.t_solver_med = median(k.solver_t, 'omitnan');
    k.t_total_med  = median(k.total_t,  'omitnan');

    k.wall_tot = double(M.wall_total);

    k.q    = pct(k.t_slot, [0 5 25 50 75 95 100]);
    k.q(8) = mean(k.t_slot, 'omitnan');

    % Timeout
    k.cen      = g('censored_log') > 0;
    k.n_cen    = nnz(k.cen);
    k.n_over   = nnz(k.t_slot > slot_dur);

    gap = g('mipgap_log');

    k.gap_mean     = mean(gap, 'omitnan');
    k.gap_max      = max(gap);
    k.gap_cen_mean = mean(gap(k.cen), 'omitnan');
    k.gap_cen_max  = max([gap(k.cen), NaN]);

    % Dimensione del problema
    k.nbin_t = g('n_bin_log');
    k.work_t = g('work_log');

    k.n_bin = mean(k.nbin_t, 'omitnan');
    k.n_var = mean(g('n_var_log'), 'omitnan');
    k.n_con = mean(g('n_con_log'), 'omitnan');
    k.nnz   = mean(g('nnz_A_log'), 'omitnan');
    k.S_t   = mean(g('S_t_log'), 'omitnan');

    % Branch-and-bound
    k.nodes = mean(g('nodecount_log'), 'omitnan');
    k.iters = mean(g('itercount_log'), 'omitnan');

    k.work_tot = sum(k.work_t, 'omitnan');

    k.cpu_tot_h = ( ...
        sum(g('cpu_solve_log'), 'omitnan') + ...
        sum(g('cpu_build_log'), 'omitnan')) / 3600;

    % Dipendenza dal numero di satelliti visibili
    cc = corrcoef(k.solver_t(:), S_vis(1:ts)');
    k.corr_Svis = cc(1, 2);

    k.lvis_cen = mean(lvis_t(k.cen(1:T_eff)), 'omitnan');

    K{c} = k;

end

Qs = [Q{:}];
Ks = [K{:}];


%% ================================================================
%  5. ANALISI DEI TIMEOUT E FINESTRE DI TIMEOUT
%% ================================================================

% Sequenze di slot consecutivi in time limit (formulazione completa)
cen_f = K{2}.cen;

dcen   = diff([0, double(cen_f), 0]);
r_st   = find(dcen ==  1);
r_en   = find(dcen == -1) - 1;
r_len  = r_en - r_st + 1;

Tb_runs = table( ...
    r_st(:), ...
    r_len(:), ...
    r_st(:) * dt / 3600, ...
    'VariableNames', {'start_slot', 'n_slots', 'start_hour'});

% Finestra di timeout: slot in time limit + win_after slot successivi
near = false(1, T_eff);

for t = find(cen_f(1:T_eff))
    near(t:min(T_eff, t + cfg_plot.win_after)) = true;
end

cen_dec  = cen_f(idx_dec);
near_dec = near(idx_dec);

std_t_red  = Q{1}.std_t;
std_t_full = Q{2}.std_t;

std_in_cen  = [mean(std_t_red(cen_dec),   'omitnan'), mean(std_t_full(cen_dec),   'omitnan')];
std_in_win  = [mean(std_t_red(near_dec),  'omitnan'), mean(std_t_full(near_dec),  'omitnan')];
std_out_win = [mean(std_t_red(~near_dec), 'omitnan'), mean(std_t_full(~near_dec), 'omitnan')];


%% ================================================================
%  6. EQUIVALENZA DELLE DECISIONI
%% ================================================================

n_r = double(OUT{1}.n_log(:, 1:T_eff));
n_f = double(OUT{2}.n_log(:, 1:T_eff));

Vm = logical(V_pool(:, 1:T_eff));

E_r = double(OUT{1}.E_log(:, 2:T_eff + 1));
E_f = double(OUT{2}.E_log(:, 2:T_eff + 1));

dec_names = { ...
    'slot con allocazione identica [%]'; ...
    'VM servite (totale) - ridotta'; ...
    'VM servite (totale) - completa'; ...
    'VM su satelliti non visibili - ridotta'; ...
    'VM su satelliti non visibili - completa'; ...
    'differenze di allocazione per slot (media)'; ...
    'RMSE energia sui visibili [Wh]'; ...
    'RMSE energia sui visibili [% di E_max]'; ...
    'RMSE energia su tutti i satelliti [Wh]'; ...
    'massima differenza di energia [Wh]'};

dec_vals = [ ...
    100 * mean(all(n_r == n_f, 1)); ...
    sum(n_r, 'all'); ...
    sum(n_f, 'all'); ...
    sum(n_r .* ~Vm, 'all'); ...
    sum(n_f .* ~Vm, 'all'); ...
    mean(sum(abs(n_r - n_f), 1)); ...
    sqrt(mean((E_r(Vm) - E_f(Vm)).^2)); ...
    100 * sqrt(mean((E_r(Vm) - E_f(Vm)).^2)) / E_max1; ...
    sqrt(mean((E_r - E_f).^2, 'all')); ...
    max(abs(E_r - E_f), [], 'all')];

Tb_dec = table( ...
    dec_names, ...
    dec_vals, ...
    'VariableNames', {'metric', 'value'});


%% ================================================================
%  7. TABELLE
%% ================================================================

% --- dimensione e costo computazionale
nm = { ...
    'binary variables (mean)'; ...
    'total variables (mean)'; ...
    'constraints (mean)'; ...
    'nonzeros in A (mean)'; ...
    'S_t (mean)'; ...
    'wall total [min]'; ...
    'time per slot, mean [s]'; ...
    'time per slot, median [s]'; ...
    'time per slot, p95 [s]'; ...
    'time per slot, max [s]'; ...
    'median model construction [s]'; ...
    'median YALMIP [s]'; ...
    'median Gurobi [s]'; ...
    'B&B nodes (mean)'; ...
    'simplex iterations (mean)'; ...
    'Gurobi work units (total)'; ...
    'CPU time build+solve [h]'};

va = @(f) [Ks.(f)]';

Tb_size = cmp_table( nm, ...
    [Ks(1).n_bin; Ks(1).n_var; Ks(1).n_con; Ks(1).nnz; Ks(1).S_t; ...
     Ks(1).wall_tot/60; Ks(1).q(8); Ks(1).q(4); Ks(1).q(6); Ks(1).q(7); ...
     Ks(1).t_build_med; Ks(1).t_yalmip_med; Ks(1).t_solver_med; ...
     Ks(1).nodes; Ks(1).iters; Ks(1).work_tot; Ks(1).cpu_tot_h], ...
    [Ks(2).n_bin; Ks(2).n_var; Ks(2).n_con; Ks(2).nnz; Ks(2).S_t; ...
     Ks(2).wall_tot/60; Ks(2).q(8); Ks(2).q(4); Ks(2).q(6); Ks(2).q(7); ...
     Ks(2).t_build_med; Ks(2).t_yalmip_med; Ks(2).t_solver_med; ...
     Ks(2).nodes; Ks(2).iters; Ks(2).work_tot; Ks(2).cpu_tot_h]);

% --- qualita'
nmq = { ...
    'std(DoD) among visible'; ...
    'Jain index (visible)'; ...
    'DoD max (visible)'; ...
    sprintf('slots with E < %.1f E_min', cfg_plot.thr_factor); ...
    'boot count'; ...
    'energy below E_min'; ...
    'unmet demand'};

Tb_qual = cmp_table( nmq, ...
    [Qs(1).std_mean; Qs(1).jain_mean; Qs(1).dod_max; Qs(1).near_min; ...
     Qs(1).boot; Qs(1).underflow; unmet(1)], ...
    [Qs(2).std_mean; Qs(2).jain_mean; Qs(2).dod_max; Qs(2).near_min; ...
     Qs(2).boot; Qs(2).underflow; unmet(2)]);

% --- timeout
nmt = { ...
    'slots at time limit (censored)'; ...
    'slots at time limit [%]'; ...
    'slots with total time > slot duration'; ...
    'MIP gap, mean [%]'; ...
    'MIP gap, max [%]'; ...
    'MIP gap at censored slots, mean [%]'; ...
    'MIP gap at censored slots, max [%]'; ...
    'corr(Gurobi time, visible satellites)'; ...
    'mean l_vis(t) at censored slots'; ...
    'std(DoD) in censored slots'; ...
    sprintf('std(DoD) in timeout window (+%d slots)', cfg_plot.win_after); ...
    'std(DoD) outside timeout windows'};

Tb_to = cmp_table( nmt, ...
    [Ks(1).n_cen; 100*Ks(1).n_cen/numel(Ks(1).cen); Ks(1).n_over; ...
     100*Ks(1).gap_mean; 100*Ks(1).gap_max; 100*Ks(1).gap_cen_mean; ...
     100*Ks(1).gap_cen_max; Ks(1).corr_Svis; Ks(1).lvis_cen; ...
     std_in_cen(1); std_in_win(1); std_out_win(1)], ...
    [Ks(2).n_cen; 100*Ks(2).n_cen/numel(Ks(2).cen); Ks(2).n_over; ...
     100*Ks(2).gap_mean; 100*Ks(2).gap_max; 100*Ks(2).gap_cen_mean; ...
     100*Ks(2).gap_cen_max; Ks(2).corr_Svis; Ks(2).lvis_cen; ...
     std_in_cen(2); std_in_win(2); std_out_win(2)]);

disp(Tb_size);
disp(Tb_qual);
disp(Tb_to);
disp(Tb_runs);
disp(Tb_dec);

writetable(Tb_size, fullfile(cfg_plot.out_dir, 'tab_D2_size_time.csv'));
writetable(Tb_qual, fullfile(cfg_plot.out_dir, 'tab_D2_quality.csv'));
writetable(Tb_to,   fullfile(cfg_plot.out_dir, 'tab_D2_timeout.csv'));
writetable(Tb_runs, fullfile(cfg_plot.out_dir, 'tab_D2_timeout_runs.csv'));
writetable(Tb_dec,  fullfile(cfg_plot.out_dir, 'tab_D2_decisions.csv'));


%% ================================================================
%  FIGURE 1
%  D1 - DISTRIBUZIONE DEL TEMPO PER SLOT
%% ================================================================

fig = figure( ...
    'Color', 'w', ...
    'Position', [100 100 760 540], ...
    'Name', ...
    'Figure 1 — D1 — Per-slot computational-time distribution', ...
    'NumberTitle', 'off');

ax = axes(fig);
hold(ax, 'on');

allq = cell2mat( ...
    arrayfun( ...
    @(c) c.q(1:7), ...
    Ks(:), ...
    'UniformOutput', false));

allq = allq(isfinite(allq) & allq > 0);

Y1 = [allq(:); TL];

set(ax, 'YScale', 'log');

set_nice_log_ylim(ax, Y1);

xlim(ax, [0.4 2.6]);

for i = 1:2

    q = Ks(i).q;

    q(q <= 0) = NaN;

    draw_box( ...
        ax, ...
        i, ...
        q, ...
        0.45, ...
        col2(i,:));

end

hTL = plot( ...
    ax, ...
    [0.4 2.6], ...
    [TL TL], ...
    '--', ...
    'Color', col_TL, ...
    'LineWidth', 1.4);

xticks(ax, 1:2);
xticklabels(ax, cfg_names);

xlabel(ax, 'Formulation');

ylabel( ...
    ax, ...
    sprintf( ...
    'Computational time per slot [s] (%s)', ...
    strrep(cfg_plot.time_field, '_', '\_')));

grid(ax, 'on');
box(ax, 'on');

hLeg = box_legend(ax);

legend( ...
    ax, ...
    [hLeg(:); hTL], ...
    { ...
    'min-max', ...
    'P25-P75', ...
    'median', ...
    'P5', ...
    'P95', ...
    'mean', ...
    'T_L = \Delta t'}, ...
    'Location', 'northwest');

save_fig( ...
    fig, ...
    'D1_per_slot_time_distribution', ...
    cfg_plot);


%% ================================================================
%  FIGURE 2
%  D2 - DECOMPOSIZIONE DEL TEMPO MEDIANO PER SLOT
%
%  Il totale e' la mediana della somma slot-per-slot.
%% ================================================================

Ycomp_med = [ ...
    [Ks.t_build_med]', ...
    [Ks.t_yalmip_med]', ...
    [Ks.t_solver_med]'];

Tmed_total = [Ks.t_total_med]';

fig = figure( ...
    'Color', 'w', ...
    'Position', [120 120 760 540], ...
    'Name', ...
    'Figure 2 — D2 — Median computational time decomposition', ...
    'NumberTitle', 'off');

ax = axes(fig);
hold(ax, 'on');

b = bar( ...
    ax, ...
    Ycomp_med, ...
    'grouped');

for k = 1:3
    b(k).FaceColor = cB(k,:);
end

hT = plot( ...
    ax, ...
    1:2, ...
    Tmed_total, ...
    '-o', ...
    'LineWidth', 1.5, ...
    'Color', [0.15 0.15 0.15], ...
    'MarkerFaceColor', [0.15 0.15 0.15], ...
    'MarkerSize', 5);

set(ax, 'YScale', 'log');

grid(ax, 'on');
box(ax, 'on');

xticks(ax, 1:2);
xticklabels(ax, cfg_names);

xlabel(ax, 'Formulation');
ylabel(ax, 'Median time per slot [s]');

Y2 = [Ycomp_med(:); Tmed_total(:)];
Y2 = Y2(isfinite(Y2) & Y2 > 0);

set_nice_log_ylim(ax, Y2);

legend( ...
    ax, ...
    [b(:); hT], ...
    [cl_names, {'Total'}], ...
    'Location', 'northwest');

save_fig( ...
    fig, ...
    'D2_median_time_decomposition', ...
    cfg_plot);


%% ================================================================
%  FIGURE 3
%  D3 - TEMPO PER SLOT NEL CORSO DELLA GIORNATA
%% ================================================================

fig = figure( ...
    'Color', 'w', ...
    'Position', [140 140 900 520], ...
    'Name', ...
    'Figure 3 — D3 — Per-slot computational time over the day', ...
    'NumberTitle', 'off');

ax = axes(fig);
hold(ax, 'on');

h3 = gobjects(1, 2);

for c = [2 1]      % la completa sotto, la ridotta sopra

    ts = t_stop(c);
    xh = (1:ts) * dt / 3600;

    h3(c) = plot( ...
        ax, ...
        xh, ...
        max(Ks(c).t_slot, eps), ...
        '-', ...
        'LineWidth', 0.9, ...
        'Color', col2(c,:));

end

hTL = plot( ...
    ax, ...
    [0 ceil(T_eff * dt / 3600 / 4) * 4], ...
    [TL TL], ...
    '--', ...
    'Color', col_TL, ...
    'LineWidth', 1.4);

cenF = K{2}.cen(1:t_stop(2));

hC = plot( ...
    ax, ...
    find(cenF) * dt / 3600, ...
    Ks(2).t_slot(cenF), ...
    'v', ...
    'MarkerSize', 6, ...
    'MarkerFaceColor', col_TL, ...
    'MarkerEdgeColor', 'k', ...
    'LineWidth', 0.6);

set(ax, 'YScale', 'log');

grid(ax, 'on');
box(ax, 'on');

xmax_h = ceil(T_eff * dt / 3600 / 4) * 4;

xlim(ax, [0 xmax_h]);
xticks(ax, 0:4:xmax_h);

xlabel(ax, 'Time [h]');

ylabel( ...
    ax, ...
    sprintf( ...
    'Computational time per slot [s] (%s)', ...
    strrep(cfg_plot.time_field, '_', '\_')));

Y3 = [Ks(1).t_slot(:); Ks(2).t_slot(:); TL];
Y3 = Y3(isfinite(Y3) & Y3 > 0);

set_nice_log_ylim(ax, Y3);

legend( ...
    ax, ...
    [h3(1), h3(2), hC, hTL], ...
    [cfg_leg, {'Full: time limit reached', 'T_L = \Delta t'}], ...
    'Location', 'southeast');

save_fig( ...
    fig, ...
    'D3_per_slot_time_series', ...
    cfg_plot);


%% ================================================================
%  FIGURE 4
%  D4 - SCALING: WORK UNITS vs VARIABILI BINARIE
%% ================================================================

fig = figure( ...
    'Color', 'w', ...
    'Position', [160 160 820 560], ...
    'Name', ...
    'Figure 4 — D4 — Computational scaling', ...
    'NumberTitle', 'off');

ax = axes(fig);
hold(ax, 'on');

hs = gobjects(1, 2);

XX = [];
YY = [];

for c = 1:2

    x = Ks(c).nbin_t(:);
    y = Ks(c).work_t(:);

    ok = ...
        isfinite(x) & ...
        isfinite(y) & ...
        x > 0 & ...
        y > 0;

    hs(c) = scatter( ...
        ax, ...
        x(ok), ...
        y(ok), ...
        16, ...
        col2(c,:), ...
        'filled', ...
        'MarkerFaceAlpha', 0.35);

    XX = [XX; x(ok)]; %#ok<AGROW>
    YY = [YY; y(ok)]; %#ok<AGROW>

end

if numel(XX) >= 2 && numel(unique(XX)) >= 2

    p = polyfit( ...
        log10(XX), ...
        log10(YY), ...
        1);

    xf = logspace( ...
        log10(min(XX)), ...
        log10(max(XX)), ...
        100);

    hf = plot( ...
        ax, ...
        xf, ...
        10.^polyval(p, log10(xf)), ...
        'k-', ...
        'LineWidth', 1.6);

else

    p  = [NaN NaN];
    hf = gobjects(1);

end

set(ax, ...
    'XScale', 'log', ...
    'YScale', 'log');

grid(ax, 'on');
box(ax, 'on');

xlabel(ax, 'Binary variables per slot');
ylabel(ax, 'Work units per slot');

set_nice_log_ylim(ax, YY);
set_nice_log_xlim(ax, XX);

if isgraphics(hf)

    legend( ...
        ax, ...
        [hs(:); hf], ...
        [cfg_leg, {sprintf('Fit: work \\propto n_{bin}^{%.2f}', p(1))}], ...
        'Location', 'southeast');

else

    legend( ...
        ax, ...
        hs, ...
        cfg_leg, ...
        'Location', 'southeast');

end

save_fig( ...
    fig, ...
    'D4_computational_scaling', ...
    cfg_plot);


%% ================================================================
%  FIGURE 5
%  D5 - QUALITA': std(DoD) TRA I VISIBILI NEL TEMPO
%% ================================================================

fig = figure( ...
    'Color', 'w', ...
    'Position', [180 180 900 520], ...
    'Name', ...
    'Figure 5 — D5 — std(DoD) among visible satellites over the day', ...
    'NumberTitle', 'off');

ax = axes(fig);
hold(ax, 'on');

xd = idx_dec * dt / 3600;

h5 = gobjects(1, 2);

for c = [2 1]

    h5(c) = plot( ...
        ax, ...
        xd, ...
        Q{c}.std_t, ...
        '-', ...
        'LineWidth', 1.2, ...
        'Color', col2(c,:));

end

grid(ax, 'on');
box(ax, 'on');

xlim(ax, [0 xmax_h]);
xticks(ax, 0:4:xmax_h);

xlabel(ax, 'Time [h]');
ylabel(ax, 'std(DoD) among visible satellites');

Y5 = [Q{1}.std_t(:); Q{2}.std_t(:)];

set_nice_ylim(ax, Y5, 6);

% Slot in time limit della formulazione completa, sul bordo inferiore
yl = ylim(ax);

if any(cen_dec)

    hC5 = plot( ...
        ax, ...
        xd(cen_dec), ...
        yl(1) * ones(1, nnz(cen_dec)), ...
        'v', ...
        'MarkerSize', 6, ...
        'MarkerFaceColor', col_TL, ...
        'MarkerEdgeColor', 'k', ...
        'LineWidth', 0.6, ...
        'Clipping', 'off');

    legend( ...
        ax, ...
        [h5(1), h5(2), hC5], ...
        [cfg_leg, {'Full: time limit reached'}], ...
        'Location', 'northwest');

else

    legend( ...
        ax, ...
        h5, ...
        cfg_leg, ...
        'Location', 'northwest');

end

save_fig( ...
    fig, ...
    'D5_std_DoD_time_series', ...
    cfg_plot);


%% ================================================================
%  FINE
%% ================================================================

fprintf( ...
    '\nFigure e tabelle salvate in "%s".\n', ...
    cfg_plot.out_dir);

fprintf( ...
    'Confronto ridotta/completa completato.\n');


%% ================================================================
%  FUNZIONI LOCALI
%% ================================================================


function T = cmp_table(names, a, b)

a = a(:);
b = b(:);

ratio = b ./ a;
ratio(a == 0 | ~isfinite(ratio)) = NaN;

T = table( ...
    names(:), ...
    a, ...
    b, ...
    ratio, ...
    'VariableNames', { ...
    'metric', ...
    'reduced', ...
    'full', ...
    'full_over_reduced'});

end


%% ================================================================

function m = qual_metrics( ...
    DoD, ...
    E, ...
    r, ...
    underflow, ...
    V_pool, ...
    E_min1, ...
    idx_dec, ...
    thr_factor)

idx_reg = idx_dec + 1;

mask = logical(V_pool(:, idx_dec));

Dr = DoD(:, idx_reg);
Er = E(:, idx_reg);

ntt = numel(idx_dec);

sd = nan(1, ntt);
jn = nan(1, ntt);

for tt = 1:ntt

    iv = find(mask(:,tt));
    nv = numel(iv);

    if nv >= 2
        sd(tt) = std(Dr(iv,tt));
    end

    if nv >= 1

        ef = 1 - Dr(iv,tt);

        den = nv * sum(ef.^2);

        if den > 0
            jn(tt) = sum(ef)^2 / den;
        end

    end

end

Dm = Dr;
Dm(~mask) = NaN;

thr = thr_factor * E_min1;

m.std_t = sd;

m.std_mean = ...
    mean(sd, 'omitnan');

m.jain_mean = ...
    mean(jn, 'omitnan');

m.dod_max = ...
    max(Dm, [], 'all', 'omitnan');

m.sat_dod_max = ...
    max(Dr, [], 2);

m.near_min = ...
    sum((Er < thr) & mask, 'all');

m.boot = ...
    sum(max(0, diff(r(:,idx_dec),1,2)), 'all');

u = double(underflow(:))';

m.underflow = ...
    sum(u(idx_dec));

end


%% ================================================================

function x = getv(M, f, ts)

if ~isfield(M, f)

    error( ...
        'Il campo "%s" non esiste in out.mpc.', ...
        f);

end

x = double(M.(f)(:))';

if numel(x) < ts

    error( ...
        'Il campo "%s" contiene solo %d valori, ma ts = %d.', ...
        f, numel(x), ts);

end

x = x(1:ts);

end


%% ================================================================

function q = pct(x, p)

x = double(x(:));

x = x(isfinite(x));

if isempty(x)

    q = nan(1,numel(p));

    return;

end

x = sort(x);

n = numel(x);

q = zeros(1,numel(p));

for k = 1:numel(p)

    pos = ...
        1 + (n-1) * p(k) / 100;

    lo = floor(pos);
    hi = ceil(pos);

    if lo == hi

        q(k) = x(lo);

    else

        q(k) = ...
            x(lo) + ...
            (pos-lo) * ...
            (x(hi)-x(lo));

    end

end

end


%% ================================================================

function draw_box(ax, x, q, w, col)

% q =
% [min P5 P25 median P75 P95 max mean]

line(ax, [x x], [q(1) q(3)], 'Color', 'k', 'LineWidth', 1);
line(ax, [x x], [q(5) q(7)], 'Color', 'k', 'LineWidth', 1);

line(ax, x + [-1 1] * w/3, [q(1) q(1)], 'Color', 'k', 'LineWidth', 1);
line(ax, x + [-1 1] * w/3, [q(7) q(7)], 'Color', 'k', 'LineWidth', 1);

patch( ...
    ax, ...
    x + [-w w w -w]/2, ...
    [q(3) q(3) q(5) q(5)], ...
    col, ...
    'FaceAlpha', 0.55, ...
    'EdgeColor', 'k', ...
    'LineWidth', 1);

line(ax, x + [-w w]/2, [q(4) q(4)], 'Color', 'k', 'LineWidth', 2.2);

plot(ax, x, q(2), 'v', ...
    'MarkerSize', 5, ...
    'MarkerFaceColor', 'k', ...
    'MarkerEdgeColor', 'k');

plot(ax, x, q(6), '^', ...
    'MarkerSize', 5, ...
    'MarkerFaceColor', 'k', ...
    'MarkerEdgeColor', 'k');

plot(ax, x, q(8), 'd', ...
    'MarkerSize', 6, ...
    'MarkerFaceColor', 'w', ...
    'MarkerEdgeColor', 'k', ...
    'LineWidth', 1);

end


%% ================================================================

function h = box_legend(ax)

h(1) = plot(ax, nan, nan, '-', 'Color', 'k', 'LineWidth', 1);

h(2) = patch(ax, nan, nan, [0.7 0.7 0.7], ...
    'FaceAlpha', 0.55, ...
    'EdgeColor', 'k');

h(3) = plot(ax, nan, nan, '-', 'Color', 'k', 'LineWidth', 2.2);

h(4) = plot(ax, nan, nan, 'v', ...
    'MarkerFaceColor', 'k', ...
    'MarkerEdgeColor', 'k');

h(5) = plot(ax, nan, nan, '^', ...
    'MarkerFaceColor', 'k', ...
    'MarkerEdgeColor', 'k');

h(6) = plot(ax, nan, nan, 'd', ...
    'MarkerFaceColor', 'w', ...
    'MarkerEdgeColor', 'k');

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
%  NICE LOGARITHMIC X-AXIS
%% ================================================================

function set_nice_log_xlim(ax, x)

x = double(x(:));

x = x(isfinite(x) & x > 0);

if isempty(x)
    return;
end

xmin_data = min(x);
xmax_data = max(x);

e_min = floor(log10(xmin_data));
e_max = ceil(log10(xmax_data));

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

idx_low  = find(ticks <= xmin_data, 1, 'last');
idx_high = find(ticks >= xmax_data, 1, 'first');

if isempty(idx_low)
    xmin = ticks(1);
else
    xmin = ticks(idx_low);
end

if isempty(idx_high)
    xmax = ticks(end);
else
    xmax = ticks(idx_high);
end

ticks = [];

for e = floor(log10(xmin)):ceil(log10(xmax))

    base = 10^e;

    ticks = [ ...
        ticks, ...
        1*base, ...
        2*base, ...
        5*base]; %#ok<AGROW>

end

ticks = unique(ticks);

ticks = ticks( ...
    ticks >= xmin & ...
    ticks <= xmax);

ticks = unique([xmin, ticks, xmax]);

xlim(ax, [xmin xmax]);
xticks(ax, ticks);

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