%% ================================================================
%  LOAD_REGIME_ANALYSIS - analisi di regime di carico (MPC)
%
%  Figure (singole, senza titolo):
%
%  FIGURE 1  Rispetto del vincolo energetico
%            E < E_min / E_harvested [%] (scala log)  vs  l_vis
%
%  FIGURE 2  Bilanciamento energetico tra i satelliti visibili
%            std(DoD) e DoD medio, entrambi sui visibili  vs  l_vis
%
%  Due famiglie di esperimenti, distinte in legenda:
%    - Workload sweep : S = 80, lambda_scale = 0.6, 0.8   (cartella lambda/)
%    - Pool sweep     : lambda_scale = 1, S = 60, 40, 20  (cartella spool/)
%    - Baseline       : S = 80, lambda_scale = 1          (cartella hp/, unico file)
%
%  Grandezze (stessa finestra di decisione e stesse definizioni di
%  qual_metrics usate nell'analisi Hp):
%    l_vis    = mean(N) / mean(S_vis)
%    uf       = sum(underflow) / sum(H_harv) * 100
%    std(DoD) = std di DoD tra i satelliti visibili, per slot, poi media
%    DoD mean = media di DoD sulle coppie (satellite, slot) visibili
%
%  CRITERIO ASSI (come nell'analisi Hp):
%  - gli estremi osservati sono contenuti nell'asse;
%  - limiti "nice", passo dei tick uniforme (lineare) o griglia 1-2-5 (log);
%  - primo e ultimo tick coincidono con i bordi del box;
%  - nessun padding arbitrario.
%% ================================================================

clear;
clc;
close all;


%% ================================================================
%  CONFIGURAZIONE
%% ================================================================

cfg_plot = struct();

cfg_plot.data_dir      = '.';        % cartella che contiene lambda/, spool/, hp/
cfg_plot.lambda_dir    = 'lambda';
cfg_plot.spool_dir     = 'spool';
cfg_plot.baseline_dir  = 'hp';
cfg_plot.baseline_file = '';         % vuoto = unico .mat presente in baseline_dir
cfg_plot.out_dir       = 'figs_load';

cfg_plot.T_warmup      = 30;         % slot scartati (come analisi Hp)
cfg_plot.uf_floor      = 1e-2;       % livello a cui si disegnano le violazioni nulle (scala log)
cfg_plot.point_labels  = true;       % etichette S / lambda accanto ai punti

cfg_plot.font          = 'Times New Roman';
cfg_plot.font_size     = 11;
cfg_plot.save_pdf      = true;
cfg_plot.png_dpi       = 300;

FN = cfg_plot.font;

set(groot, ...
    'defaultAxesFontName',   FN, ...
    'defaultTextFontName',   FN, ...
    'defaultLegendFontName', FN, ...
    'defaultAxesFontSize',   cfg_plot.font_size, ...
    'defaultLegendFontSize', cfg_plot.font_size - 1);

if ~isfolder(cfg_plot.out_dir)
    mkdir(cfg_plot.out_dir);
end

% Colori per famiglia (stessi in entrambe le figure)
C = struct( ...
    'workload', [0.00 0.45 0.74], ...
    'pool',     [0.85 0.33 0.10], ...
    'baseline', [0.00 0.00 0.00]);


%% ================================================================
%  1. ELENCO DEI PUNTI
%% ================================================================

dd = cfg_plot.data_dir;

% Baseline: unico file nella cartella hp/ (nome non standard)
if isempty(cfg_plot.baseline_file)

    Lb = dir(fullfile(dd, cfg_plot.baseline_dir, '*.mat'));

    if numel(Lb) ~= 1
        error([ ...
            'Atteso un solo .mat in "%s", trovati %d. ' ...
            'Impostare cfg_plot.baseline_file.'], ...
            fullfile(dd, cfg_plot.baseline_dir), numel(Lb));
    end

    f_base = fullfile(Lb.folder, Lb.name);

else

    f_base = fullfile(dd, cfg_plot.baseline_dir, cfg_plot.baseline_file);

end

%        file                                              famiglia
P = { ...
    fullfile(dd, cfg_plot.lambda_dir, 'lambda_0.6x.mat'), 'workload'; ...
    fullfile(dd, cfg_plot.lambda_dir, 'lambda_0.8x.mat'), 'workload'; ...
    f_base,                                               'baseline'; ...
    fullfile(dd, cfg_plot.spool_dir,  'Spool_S60.mat'),   'pool'; ...
    fullfile(dd, cfg_plot.spool_dir,  'Spool_S40.mat'),   'pool'; ...
    fullfile(dd, cfg_plot.spool_dir,  'Spool_S20.mat'),   'pool'};

nP = size(P, 1);

for i = 1:nP
    if ~isfile(P{i,1})
        error('File non trovato: %s (cwd: %s)', P{i,1}, pwd);
    end
end


%% ================================================================
%  2. CARICAMENTO
%% ================================================================

D = cell(1, nP);

for i = 1:nP
    D{i} = load(P{i,1}, 'cfg', 'out', 'env_slim');
end

S_pool = zeros(1, nP);
lam    = zeros(1, nP);

for i = 1:nP
    S_pool(i) = size(D{i}.env_slim.V_pool, 1);
    lam(i)    = double(D{i}.cfg.lambda_scale);
end

% Controllo di coerenza della baseline
ib = find(strcmp(P(:,2), 'baseline'));

if S_pool(ib) ~= 80 || lam(ib) ~= 1
    warning( ...
        'Il file baseline ha S = %d e lambda_scale = %g (attesi 80 e 1).', ...
        S_pool(ib), lam(ib));
end


%% ================================================================
%  3. FINESTRA COMUNE (come analisi Hp)
%% ================================================================

t_stop = zeros(1, nP);

for i = 1:nP

    M = D{i}.out.mpc;

    if isfield(M, 't_stop')
        t_stop(i) = double(M.t_stop);
    else
        t_stop(i) = double(D{i}.cfg.T_sim);
    end

end

T_eff   = min(t_stop);
idx_dec = (cfg_plot.T_warmup + 1):T_eff;

if numel(idx_dec) < 10
    error('Finestra comune troppo corta (T_eff = %d).', T_eff);
end

fprintf('Finestra comune: slot %d-%d\n', idx_dec(1), idx_dec(end));


%% ================================================================
%  4. METRICHE
%% ================================================================

l_vis    = zeros(1, nP);
N_bar    = zeros(1, nP);
S_vis    = zeros(1, nP);
uf_pct   = zeros(1, nP);
dod_std  = zeros(1, nP);
dod_mean = zeros(1, nP);
dod_max  = zeros(1, nP);
unmet    = zeros(1, nP);

for i = 1:nP

    M   = D{i}.out.mpc;
    env = D{i}.env_slim;

    V   = logical(env.V_pool(:, idx_dec));
    H   = double(env.H_profile_pool(:, idx_dec));
    N   = double(env.N_demand(idx_dec));
    DoD = double(M.DoD_log(:, idx_dec + 1));   % colonna 1 = condizione iniziale

    % Carico per satellite visibile
    N_bar(i) = mean(N);
    S_vis(i) = mean(sum(V, 1));
    l_vis(i) = N_bar(i) / S_vis(i);

    % Energia sotto E_min / energia raccolta [%]
    u         = double(M.underflow_log(:))';
    uf_pct(i) = 100 * sum(u(idx_dec)) / sum(H(:));

    % std(DoD) tra i visibili, per slot, poi media sugli slot
    ntt = numel(idx_dec);
    sd  = nan(1, ntt);

    for tt = 1:ntt

        iv = V(:, tt);

        if nnz(iv) >= 2
            sd(tt) = std(DoD(iv, tt));
        end

    end

    dod_std(i) = mean(sd, 'omitnan');

    % DoD medio e massimo sulle coppie (satellite, slot) visibili
    Dm = DoD;
    Dm(~V) = NaN;

    dod_mean(i) = mean(Dm, 'all', 'omitnan');
    dod_max(i)  = max(Dm, [], 'all', 'omitnan');

    % Domanda non servita
    um       = double(M.unmet_log(:))';
    unmet(i) = sum(um(idx_dec));

end


%% ================================================================
%  5. TABELLA
%% ================================================================

regime = cell(nP, 1);

for i = 1:nP

    if unmet(i) > 0
        regime{i} = 'III capacity-limited';
    elseif uf_pct(i) > 0
        regime{i} = 'II energy-constrained';
    else
        regime{i} = 'I energy-feasible';
    end

end

Tb = table( ...
    P(:,2), ...
    S_pool(:), ...
    lam(:), ...
    N_bar(:), ...
    S_vis(:), ...
    l_vis(:), ...
    uf_pct(:), ...
    dod_std(:), ...
    dod_mean(:), ...
    dod_max(:), ...
    unmet(:), ...
    regime, ...
    'VariableNames', { ...
    'family', ...
    'S_pool', ...
    'lambda_scale', ...
    'N_bar', ...
    'S_vis', ...
    'l_vis', ...
    'uf_MPC_pct', ...
    'DoD_std_vis', ...
    'DoD_mean_vis', ...
    'DoD_max_vis', ...
    'unmet', ...
    'regime'});

Tb = sortrows(Tb, 'l_vis');

disp(Tb);

writetable(Tb, fullfile(cfg_plot.out_dir, 'tab_load_regime.csv'));


%% ================================================================
%  6. LEGENDE, ETICHETTE, ASSE X COMUNE
%% ================================================================

fam   = Tb.family;
isW   = strcmp(fam, 'workload');
isP   = strcmp(fam, 'pool');
isB   = strcmp(fam, 'baseline');

fmt   = @(v) strjoin(arrayfun(@(a) sprintf('%g', a), v(:)', ...
                      'UniformOutput', false), ', ');

leg_W = sprintf('Workload sweep (S = %d, \\lambda_{scale} = %s)', ...
                Tb.S_pool(find(isB,1)), fmt(sort(Tb.lambda_scale(isW))));

leg_P = sprintf('Pool sweep (\\lambda_{scale} = %g, S = %s)', ...
                Tb.lambda_scale(find(isB,1)), fmt(sort(Tb.S_pool(isP), 'descend')));

leg_B = sprintf('Baseline (S = %d, \\lambda_{scale} = %g)', ...
                Tb.S_pool(find(isB,1)), Tb.lambda_scale(find(isB,1)));

pt_lbl = cell(height(Tb), 1);

for j = 1:height(Tb)

    if isW(j)
        pt_lbl{j} = sprintf('\\lambda_{scale}=%g', Tb.lambda_scale(j));
    elseif isP(j)
        pt_lbl{j} = sprintf('S=%d', Tb.S_pool(j));
    else
        pt_lbl{j} = sprintf('S=%d, \\lambda_{scale}=%g', ...
                            Tb.S_pool(j), Tb.lambda_scale(j));
    end

end

xlab = 'Mean load per visible satellite, \ell_{vis}';
x    = Tb.l_vis;

fig_pos = [150 100 760 520];


%% ================================================================
%  FIGURE 1
%  RISPETTO DEL VINCOLO ENERGETICO
%% ================================================================

uf     = Tb.uf_MPC_pct;
isZero = uf < 1e-9;
ufPlot = max(uf, cfg_plot.uf_floor);

fig = figure( ...
    'Color', 'w', ...
    'Position', fig_pos, ...
    'Name', 'Figure 1 — Energy constraint satisfaction', ...
    'NumberTitle', 'off');

ax = axes(fig);
hold(ax, 'on');

set(ax, 'YScale', 'log');

h = plot_families(ax, Tb, ufPlot, '-', isZero, C);

hz = plot(ax, nan, nan, 'o', ...
    'MarkerSize', 8, ...
    'LineWidth', 1.2, ...
    'MarkerFaceColor', 'w', ...
    'MarkerEdgeColor', [0.3 0.3 0.3]);

grid(ax, 'on');
box(ax, 'on');

xlabel(ax, xlab);
ylabel(ax, 'Energy below E_{min} / harvested energy [%]');

set_nice_xlim(ax, x, 6);
set_nice_log_ylim(ax, ufPlot);

if cfg_plot.point_labels
    label_points(ax, x, ufPlot, pt_lbl, true);
end

legend(ax, [h(:); hz], ...
    {leg_W, leg_P, leg_B, ...
     sprintf('No violation (plotted at %g%%)', cfg_plot.uf_floor)}, ...
    'Location', 'northwest');

save_fig(fig, 'LR_1_energy_constraint', cfg_plot);


%% ================================================================
%  FIGURE 2
%  BILANCIAMENTO ENERGETICO TRA I SATELLITI VISIBILI
%
%  std(DoD) e DoD medio hanno la stessa unita' (adimensionale):
%  stesso asse y, nessun doppio asse.
%  Famiglia  -> colore e forma del marker (come in Figure 1)
%  Grandezza -> tipo di linea (continua = std, tratteggiata = media)
%% ================================================================

noHollow = false(height(Tb), 1);

fig = figure( ...
    'Color', 'w', ...
    'Position', fig_pos, ...
    'Name', 'Figure 2 — Energy balance among visible satellites', ...
    'NumberTitle', 'off');

ax = axes(fig);
hold(ax, 'on');

h = plot_families(ax, Tb, Tb.DoD_mean_vis, '--', noHollow, C);
    plot_families(ax, Tb, Tb.DoD_std_vis,  '-',  noHollow, C);

hS = plot(ax, nan, nan, '-',  'Color', [0.3 0.3 0.3], 'LineWidth', 1.6);
hM = plot(ax, nan, nan, '--', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.6);

grid(ax, 'on');
box(ax, 'on');

xlabel(ax, xlab);
ylabel(ax, 'DoD over visible satellites');

set_nice_xlim(ax, x, 6);
set_nice_ylim(ax, [Tb.DoD_std_vis; Tb.DoD_mean_vis], 6);

if cfg_plot.point_labels
    label_points(ax, x, Tb.DoD_mean_vis, pt_lbl, false);
end

legend(ax, [h(:); hS; hM], ...
    {leg_W, leg_P, leg_B, ...
     'std(DoD) (solid)', 'mean DoD (dashed)'}, ...
    'Location', 'northwest');

save_fig(fig, 'LR_2_energy_balance', cfg_plot);


%% ================================================================
%  FINE
%% ================================================================

fprintf('\nFigure salvate in "%s".\n', cfg_plot.out_dir);


%% ================================================================
%  FUNZIONI LOCALI
%% ================================================================

function h = plot_families(ax, Tb, y, ls, hollow, C)
% Disegna le due famiglie (collegate attraverso la baseline) e la baseline.
% Restituisce gli handle di legenda [workload pool baseline] (marker pieni).

fam = Tb.family;
x   = Tb.l_vis;
isB = strcmp(fam, 'baseline');

grp = {'workload', 'pool'};

% Linee di collegamento: famiglia + baseline
for g = 1:2

    m = strcmp(fam, grp{g}) | isB;

    [xs, o] = sort(x(m));
    ys = y(m);
    ys = ys(o);

    plot(ax, xs, ys, ls, ...
        'Color', C.(grp{g}), ...
        'LineWidth', 1.6, ...
        'Clipping', 'off', ...
        'HandleVisibility', 'off');

end

names = {'workload', 'pool', 'baseline'};
mk    = struct('workload', 'o', 'pool', 's', 'baseline', 'd');

h = gobjects(1, 3);

for g = 1:3

    col = C.(names{g});

    for j = find(strcmp(fam, names{g}))'

        if hollow(j)
            fc = 'w';
        else
            fc = col;
        end

        % Clipping off: i marker sui bordi del box non vengono tagliati
        plot(ax, x(j), y(j), mk.(names{g}), ...
            'MarkerSize', 8, ...
            'LineWidth', 1.2, ...
            'MarkerEdgeColor', col, ...
            'MarkerFaceColor', fc, ...
            'Clipping', 'off', ...
            'HandleVisibility', 'off');

    end

    h(g) = plot(ax, nan, nan, mk.(names{g}), ...
        'MarkerSize', 8, ...
        'LineWidth', 1.2, ...
        'MarkerEdgeColor', col, ...
        'MarkerFaceColor', col);

end

end


%% ================================================================

function label_points(ax, x, y, lbl, isLog)
% Etichette verticali accanto ai punti; verso il basso se il punto e' nella
% parte alta del box. Da chiamare DOPO aver fissato i limiti degli assi.

yl = ylim(ax);

for j = 1:numel(x)

    if isLog
        frac = (log10(y(j)) - log10(yl(1))) / (log10(yl(2)) - log10(yl(1)));
    else
        frac = (y(j) - yl(1)) / (yl(2) - yl(1));
    end

    if frac > 0.6

        text(ax, x(j), y(j), [lbl{j} '  '], ...
            'Rotation', 90, ...
            'HorizontalAlignment', 'right', ...
            'VerticalAlignment', 'middle', ...
            'FontSize', 9, ...
            'Clipping', 'off');

    else

        text(ax, x(j), y(j), ['  ' lbl{j}], ...
            'Rotation', 90, ...
            'HorizontalAlignment', 'left', ...
            'VerticalAlignment', 'middle', ...
            'FontSize', 9, ...
            'Clipping', 'off');

    end

end

end


%% ================================================================
%  NICE LINEAR AXES
%% ================================================================

function [lo, hi, step] = nice_lin_range(v, n_intervals)

v = double(v(:));
v = v(isfinite(v));

vmin = min(v);
vmax = max(v);

if vmin == vmax

    if vmin == 0

        lo = -1; hi = 1; step = 1;
        return;

    end

    step = nice_step(abs(vmin) / n_intervals);

    lo = floor(vmin / step) * step;
    hi = ceil(vmax / step) * step;

    if lo == hi
        lo = lo - step;
        hi = hi + step;
    end

else

    step = nice_step((vmax - vmin) / n_intervals);

    lo = floor(vmin / step) * step;
    hi = ceil(vmax / step) * step;

end

lo = clean_number(lo, step);
hi = clean_number(hi, step);

end


function set_nice_ylim(ax, y, n_intervals)

if nargin < 3, n_intervals = 6; end

y = double(y(:));
y = y(isfinite(y));

if isempty(y), return; end

[lo, hi, step] = nice_lin_range(y, n_intervals);

ticks = lo:step:hi;
ticks(end) = hi;

ylim(ax, [lo hi]);
yticks(ax, ticks);

end


function set_nice_xlim(ax, x, n_intervals)

if nargin < 3, n_intervals = 6; end

x = double(x(:));
x = x(isfinite(x));

if isempty(x), return; end

[lo, hi, step] = nice_lin_range(x, n_intervals);

ticks = lo:step:hi;
ticks(end) = hi;

xlim(ax, [lo hi]);
xticks(ax, ticks);

end


%% ================================================================
%  NICE LOGARITHMIC Y-AXIS  (griglia 1-2-5)
%% ================================================================

function set_nice_log_ylim(ax, y)

y = double(y(:));
y = y(isfinite(y) & y > 0);

if isempty(y), return; end

ymin_data = min(y);
ymax_data = max(y);

grid125 = [];

for e = floor(log10(ymin_data)) - 1 : ceil(log10(ymax_data)) + 1
    grid125 = [grid125, [1 2 5] * 10^e]; %#ok<AGROW>
end

grid125 = unique(grid125);

ymin = grid125(find(grid125 <= ymin_data * (1 + 1e-12), 1, 'last'));
ymax = grid125(find(grid125 >= ymax_data * (1 - 1e-12), 1, 'first'));

if ymin == ymax
    ymin = ymin / 2;
    ymax = ymax * 2;
end

ticks = grid125(grid125 >= ymin * (1 - 1e-12) & grid125 <= ymax * (1 + 1e-12));

ylim(ax, [ymin ymax]);
yticks(ax, ticks);

end


%% ================================================================
%  NICE STEP
%% ================================================================

function step = nice_step(raw_step)

% Passi preferiti: 1, 2, 2.5, 5, 10 (x 10^n)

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

% Riduce errori floating point (0.30000000000000004 -> 0.3)

if step == 0
    return;
end

x = round(x / step) * step;

end


%% ================================================================
%  SAVE FIGURE
%% ================================================================

function save_fig(fig, base, cfg_plot)

set(findall(fig, '-property', 'FontName'), 'FontName', cfg_plot.font);

exportgraphics( ...
    fig, ...
    fullfile(cfg_plot.out_dir, [base '.png']), ...
    'Resolution', cfg_plot.png_dpi);

if cfg_plot.save_pdf

    exportgraphics( ...
        fig, ...
        fullfile(cfg_plot.out_dir, [base '.pdf']), ...
        'ContentType', 'vector');

end

end









% %% LOAD_REGIME_ANALYSIS  -  estrazione MPC + figura a due pannelli
% %  Struttura attesa dei file (verificata sui .mat caricati):
% %     env_slim.N_demand        [1 x 1460]   domanda VM
% %     env_slim.V_pool          [S x 1440]   visibilita' (0/1)
% %     env_slim.H_profile_pool  [S x 1440]   potenza raccolta
% %     out.mpc.underflow_log    [1 x 1440]   energia sotto E_min (stessa unita' di H)
% %     out.mpc.DoD_log          [S x 1441]   profondita' di scarica
% %     out.mpc.unmet_log        [1 x 1440]   domanda non servita
% %
% %  Uso: posizionarsi nella cartella che contiene spool/ e lambda/ ed eseguire.
% 
% clear; clc; close all;
% 
% dataDir = '.';          % cartella che contiene spool/ e lambda/
% T       = 1440;         % slot simulati (N_demand ne ha 1460: l'orizzonte extra si scarta)
% 
% % {etichetta, file, famiglia}   (famiglia: 'lambda' = sweep carico, 'spool' = sweep S)
% pts = {
%     'lambda0.6', fullfile(dataDir,'lambda','lambda_0.6x.mat'), 'lambda'
%     'lambda0.8', fullfile(dataDir,'lambda','lambda_0.8x.mat'), 'lambda'
%     'S80',       fullfile(dataDir,'spool','Spool_S80.mat'),    'spool'   % non presente negli zip
%     'S60',       fullfile(dataDir,'spool','Spool_S60.mat'),    'spool'
%     'S40',       fullfile(dataDir,'spool','Spool_S40.mat'),    'spool'
%     'S20',       fullfile(dataDir,'spool','Spool_S20.mat'),    'spool'
% };
% 
% %% 1) Estrazione --------------------------------------------------------
% rows = struct([]);
% for k = 1:size(pts,1)
%     f = pts{k,2};
%     if ~isfile(f)
%         warning('File mancante, punto saltato: %s', f);
%         continue
%     end
%     D   = load(f, 'env_slim', 'out');
%     env = D.env_slim;
%     mpc = D.out.mpc;
% 
%     N   = env.N_demand(1:T);
%     V   = env.V_pool(:,1:T) > 0;
%     H   = env.H_profile_pool(:,1:T);
%     DoD = mpc.DoD_log(:,2:T+1);              % colonna 1 = condizione iniziale
% 
%     Sbar  = mean(sum(V,1));                  % satelliti visibili medi
%     Nbar  = mean(N);
%     l_vis = Nbar / Sbar;
% 
%     % (a) energia sotto E_min / energia raccolta [%]
%     uf_pct = 100 * sum(mpc.underflow_log(1:T)) / sum(H(:));
% 
%     % (b) dispersione del DoD tra satelliti visibili:
%     %     DoD medio di ciascun satellite nei soli slot in cui e' visibile,
%     %     poi deviazione standard tra i satelliti visibili almeno una volta
%     cnt    = sum(V,2);
%     isVis  = cnt > 0;
%     dodSat = sum(DoD .* V, 2) ./ max(cnt,1);
%     sigma  = std(dodSat(isVis));
% 
%     r.point    = pts{k,1};
%     r.family   = pts{k,3};
%     r.S_pool   = size(V,1);
%     r.N_bar    = Nbar;
%     r.S_vis    = Sbar;
%     r.l_vis    = l_vis;
%     r.uf_MPC   = uf_pct;
%     r.DoD_std  = sigma;
%     r.DoD_mean = mean(DoD(V));               % media sulle coppie (sat,slot) visibili
%     r.DoD_max  = max(DoD(:));
%     r.unmet    = sum(mpc.unmet_log(1:T));
% 
%     % regime dedotto dai dati (non da soglie imposte)
%     if r.unmet > 0
%         r.regime = 'III capacity-limited';
%     elseif r.uf_MPC > 0
%         r.regime = 'II energy-constrained';
%     else
%         r.regime = 'I energy-feasible';
%     end
% 
%     if isempty(rows), rows = r; else, rows(end+1) = r; end %#ok<SAGROW>
%     fprintf('%-10s l_vis = %.2f  uf = %.2f%%\n', r.point, r.l_vis, r.uf_MPC);
% end
% 
% tab = struct2table(rows);
% tab = sortrows(tab, 'l_vis');
% disp(tab(:, {'point','S_pool','N_bar','S_vis','l_vis','uf_MPC', ...
%              'DoD_std','DoD_mean','DoD_max','unmet','regime'}));
% writetable(tab, 'load_regime_table.csv');
% 
% %% 2) Figura a due pannelli ---------------------------------------------
% floorVal = 1e-2;                        % le violazioni nulle non esistono su scala log:
%                                         % si disegnano a questo livello con marker vuoto
% isZero   = tab.uf_MPC <= 0;
% ufPlot   = max(tab.uf_MPC, floorVal);
% x        = tab.l_vis;
% 
% fig = figure('Color','w','Position',[100 100 560 640]);
% tl  = tiledlayout(2,1,'TileSpacing','compact','Padding','compact');
% 
% % --- pannello (a)
% ax1 = nexttile; hold(ax1,'on'); box(ax1,'on'); grid(ax1,'on');
% plot(ax1, x, ufPlot, '-', 'Color',[.5 .5 .5], 'LineWidth',1);
% plot(ax1, x(~isZero), ufPlot(~isZero), 'o', 'MarkerFaceColor',[0.85 0.33 0.10], ...
%      'MarkerEdgeColor','k', 'MarkerSize',8);
% plot(ax1, x(isZero),  ufPlot(isZero),  'o', 'MarkerFaceColor','w', ...
%      'MarkerEdgeColor','k', 'MarkerSize',8);
% set(ax1,'YScale','log');
% ylim(ax1,[floorVal*0.5, 50]);
% ylabel(ax1,'E < E_{min} / E_{harv}  [%]');
% title(ax1,'(a) Rispetto del vincolo energetico (MPC)');
% for i = 1:height(tab)
%     text(ax1, x(i), ufPlot(i)*1.5, tab.point{i}, 'HorizontalAlignment','center', 'FontSize',8);
% end
% text(ax1, 0.02, 0.06, 'marker vuoti = nessuna violazione (0)', 'Units','normalized', 'FontSize',8);
% xline(ax1, 1.10, '--', 'Color',[.3 .3 .3]);
% 
% % --- pannello (b)
% ax2 = nexttile; hold(ax2,'on'); box(ax2,'on'); grid(ax2,'on');
% plot(ax2, x, tab.DoD_std, '-s', 'Color',[0 0.45 0.74], 'MarkerFaceColor',[0 0.45 0.74], ...
%      'MarkerSize',7, 'LineWidth',1.2);
% ylabel(ax2,'\sigma_{DoD}^{vis}');
% xlabel(ax2,'\ell_{vis} = N / S_{vis}');
% title(ax2,'(b) Bilanciamento energetico tra satelliti visibili');
% xline(ax2, 1.10, '--', 'Color',[.3 .3 .3]);
% 
% linkaxes([ax1 ax2],'x');
% xlim(ax1,[0, max(x)*1.08]);
% 
% exportgraphics(fig, 'fig_load_regime.pdf', 'ContentType','vector');
% exportgraphics(fig, 'fig_load_regime.png', 'Resolution',300);