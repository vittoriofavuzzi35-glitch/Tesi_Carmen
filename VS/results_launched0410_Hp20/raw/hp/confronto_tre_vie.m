%% ================================================================
%  ANALISI_TRE_VIE - confronto Round-robin / Greedy / MPC
%
%  Stile coerente con plot_Hp_sweep: Times New Roman 11, nessun titolo,
%  figure singole, assi "nice", salvataggio PNG + PDF vettoriale.
%
%  Figure (tutte singole):
%
%  FIGURE C1-C9   Analisi temporale
%     C1  std(DoD) globale (80 satelliti)
%     C2  std(DoD) visible-only
%     C3  Indice di Jain
%     C4  Energia minima tra i satelliti visibili
%     C5  Satelliti visibili sotto soglia critica (cumulato)
%     C6  Boot cumulati
%     C7  Energia sotto E_min cumulata
%     C8  Energia sprecata cumulata        (se il campo esiste)
%     C9  Satelliti visibili per slot
%
%  FIGURE H1-H3   Heatmap del DoD per satellite (una per schema)
%  FIGURE D1-D3   ECDF: DoD visibili, energia visibili, std(DoD) per slot
%  FIGURE P1-P5   Diagnostica per pool orbitale
%  FIGURE S1a-c   Mappa dei pool: visibilita' (x), harvesting (y), colore =
%                 allocazione per satellite visibile - una figura per schema
%  FIGURE S2a-c   Idem, colore = DoD medio dei satelliti visibili
%  FIGURE R1      Riepilogo normalizzato a regime
%
%  CRITERIO ASSI: identico a plot_Hp_sweep (estremi contenuti, limiti
%  arrotondati, passo uniforme, primo/ultimo tick = bordi del box).
%% ================================================================

clear;
clc;
close all;


%% ================================================================
%  CONFIGURAZIONE
%% ================================================================

cfg_plot = struct();

cfg_plot.mat_file    = 'Hp_20_TL60.mat';
cfg_plot.out_dir     = 'figs_tre_vie';

cfg_plot.T_warmup    = 30;      % come plot_Hp_sweep
cfg_plot.thr_factor  = 1.4;     % come plot_Hp_sweep: soglia = thr_factor * E_min
cfg_plot.rr_boot     = false;   % RR non ha concetto di residenza
cfg_plot.smooth_win  = 1;       % media mobile sulle curve temporali (1 = off)
cfg_plot.n_pool      = 16;      % usato solo se env_slim non contiene il pool

cfg_plot.font        = 'Times New Roman';
cfg_plot.font_size   = 11;

cfg_plot.save_pdf    = true;
cfg_plot.png_dpi     = 300;

% Schemi, nell'ordine delle colonne di tabella
schemes = {'rr', 'greedy', 'mpc'};

names.rr     = {'rr', 'RR', 'roundrobin', 'round_robin'};
names.greedy = {'greedy', 'Greedy', 'gr'};
names.mpc    = {'mpc', 'MPC'};

% Campi opzionali (se assenti la figura/metrica relativa viene saltata)
cand.waste = {'waste_log', 'wasted_log', 'overflow_log', 'spill_log', 'sat_log'};
cand.unmet = {'unmet_log', 'deficit_log', 'unserved_log'};
cand.n     = {'n_log', 'alloc_log', 'nalloc_log'};
cand.nmax  = {'n_max', 'nmax', 'n_max_s'};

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

% Colori: RR rosso, greedy verde, MPC blu (toni smorzati come nello sweep)
col3 = [0.75 0.30 0.30;
        0.30 0.58 0.38;
        0.20 0.40 0.70];

Hp_mpc = [];   % valorizzato dopo il caricamento


%% ================================================================
%  1. CARICAMENTO
%% ================================================================

Z = load(cfg_plot.mat_file, 'cfg', 'out', 'env_slim');

V_pool = Z.env_slim.V_pool;
H_pool = Z.env_slim.H_profile_pool;
E_min1 = Z.env_slim.E_min(1);

if isfield(Z.env_slim, 'E_max')
    E_max1 = Z.env_slim.E_max(1);
elseif isfield(Z.cfg, 'E_max')
    E_max1 = Z.cfg.E_max(1);
else
    E_max1 = 200;
    warning('E_max non trovato: assumo %g Wh.', E_max1);
end

N      = size(V_pool, 1);
T_sim  = Z.cfg.T_sim;
Hp_mpc = Z.cfg.Hp;

labels = {'Round-robin', 'Greedy (H_p = 1)', sprintf('MPC (H_p = %d)', Hp_mpc)};

fprintf('File %s: N = %d satelliti, T_sim = %d, Hp(MPC) = %d\n', ...
    cfg_plot.mat_file, N, T_sim, Hp_mpc);


%% ================================================================
%  2. FINESTRA COMUNE E POOL
%% ================================================================

if isfield(Z.out.mpc, 't_stop')
    T_eff = min(T_sim, double(Z.out.mpc.t_stop));
else
    T_eff = T_sim;
end

idx_all = 1:T_eff;
idx_dec = (cfg_plot.T_warmup + 1):T_eff;

if numel(idx_dec) < 10
    error('Finestra a regime troppo corta (T_eff = %d).', T_eff);
end

regmask = false(1, T_eff);
regmask(idx_dec) = true;

mask = logical(V_pool(:, idx_all));

pool = [];
for f = {'pool_id', 'pool', 'plane_id', 'plane'}
    if isfield(Z.env_slim, f{1}) && numel(Z.env_slim.(f{1})) == N
        pool = double(Z.env_slim.(f{1})(:));
        break;
    end
end

if isempty(pool)
    pool = ceil((1:N)' / (N / cfg_plot.n_pool));
    warning('Pool non trovato in env_slim: assumo satelliti ordinati per piano.');
end

if min(pool) == 0
    pool = pool + 1;
end

pool_ids = unique(pool);
P = numel(pool_ids);

% Shell di appartenenza di ciascun pool (marker diverso nelle mappe S1/S2)
shell_pool = [];
for f = {'shell_id', 'shell'}
    if isfield(Z.env_slim, f{1}) && numel(Z.env_slim.(f{1})) == N
        sh = double(Z.env_slim.(f{1})(:));
        shell_pool = nan(P, 1);
        for p = 1:P
            shell_pool(p) = mode(sh(pool == pool_ids(p)));
        end
        break;
    end
end

if isempty(shell_pool)
    shell_pool = ceil(pool_ids(:) / (P / 2));
    warning('Shell non trovata in env_slim: assumo meta'' dei pool per shell.');
end

[~, ~, shell_pool] = unique(shell_pool);

nmax = [];
for f = cand.nmax
    if isfield(Z.env_slim, f{1})
        nmax = double(Z.env_slim.(f{1})(:));
        break;
    end
end

Hh = double(H_pool);
if size(Hh, 1) ~= N && size(Hh, 2) == N
    Hh = Hh.';
end
harv_sat = [];
if size(Hh, 1) == N && size(Hh, 2) >= T_eff
    harv_sat = mean(Hh(:, idx_dec), 2);
end


%% ================================================================
%  3. METRICHE PER SCHEMA
%% ================================================================

R  = cell(1, 3);
M  = cell(1, 3);
PP = cell(1, 3);

for k = 1:3

    S = pick_scheme(Z.out, names.(schemes{k}));

    r_k.DoD = double(S.DoD_log);
    r_k.E   = double(S.E_log);
    r_k.r   = double(S.r_log);
    r_k.uf  = double(S.underflow_log(:))';
    r_k.waste = opt_series(S, cand.waste, T_eff);
    r_k.unmet = opt_series(S, cand.unmet, T_eff);
    r_k.n     = opt_matrix(S, cand.n, N, T_eff);

    if size(r_k.DoD, 2) < T_eff + 1 || size(r_k.E, 2) < T_eff + 1
        error('DoD_log/E_log di "%s" hanno meno di T_eff+1 colonne.', schemes{k});
    end

    R{k}  = r_k;
    M{k}  = scheme_metrics(r_k, mask, E_min1, E_max1, T_eff, idx_dec, ...
        cfg_plot.thr_factor);
    PP{k} = pool_metrics(r_k, M{k}, mask, pool, pool_ids, idx_dec, nmax);

end

Ms  = [M{:}];
PPs = [PP{:}];

red_ea   = 1 - Ms(2).std_mean / Ms(1).std_mean;
red_pred = 1 - Ms(3).std_mean / Ms(2).std_mean;
red_tot  = 1 - Ms(3).std_mean / Ms(1).std_mean;
red_glob = 1 - Ms(3).std_all  / Ms(1).std_all;

persist = mean( ...
    Ms(3).std_vis_t(idx_dec) < Ms(2).std_vis_t(idx_dec) & ...
    Ms(2).std_vis_t(idx_dec) < Ms(1).std_vis_t(idx_dec));


%% ================================================================
%  4. RIEPILOGO IN CONSOLE
%% ================================================================

fprintf('\n--- Riepilogo a regime (slot %d-%d, visible-only) ---\n', ...
    idx_dec(1), idx_dec(end));
fprintf('%-28s %14s %14s %14s\n', 'Metrica', labels{:});

print_row('std(DoD) medio',          [Ms.std_mean],  4);
print_row('std(DoD) globale',        [Ms.std_all],   4);
print_row('Indice di Jain',          [Ms.jain_mean], 4);
print_row('Boot (transizioni r)',    [Ms.boot],      0);
print_row('Slot sotto soglia',       [Ms.near_min],  0);
print_row('DoD di caso peggiore',    [Ms.dod_max],   4);
print_row('Energia sotto E_min [Wh]',[Ms.underflow], 1);
print_row('Energia sprecata [Wh]',   [Ms.waste],     0);
print_row('Slot con unmet',          [Ms.unmet],     0);
print_row('Cicli equivalenti',       [Ms.efc],       3);

fprintf(['\nRiduzione std(DoD): greedy vs RR %.1f%% | MPC vs greedy %.1f%% | ' ...
    'MPC vs RR %.1f%% | globale MPC vs RR %.1f%%\n'], ...
    100*red_ea, 100*red_pred, 100*red_tot, 100*red_glob);
fprintf('Ordinamento MPC < greedy < RR rispettato nel %.1f%% degli slot a regime\n', ...
    100*persist);
fprintf('Satelliti visibili per slot: media %.1f, min %d, max %d (riduzione variabili intere ~%.0f%%)\n', ...
    mean(Ms(3).nvis), min(Ms(3).nvis), max(Ms(3).nvis), ...
    100 * (1 - mean(Ms(3).nvis) / N));

fprintf('\n');


%% ================================================================
%  FIGURE C1-C9
%  ANALISI TEMPORALE
%% ================================================================

tt = 1:T_eff;

cum_mask = double(regmask);

boot_cum = zeros(3, T_eff);
uf_cum   = zeros(3, T_eff);
low_cum  = zeros(3, T_eff);
waste_cum = nan(3, T_eff);

for k = 1:3
    bt = Ms(k).boot_t;
    bt(1:cfg_plot.T_warmup + 1) = 0;
    boot_cum(k, :) = cumsum(bt);
    uf_cum(k, :)   = cumsum(R{k}.uf(1:T_eff) .* cum_mask);
    low_cum(k, :)  = cumsum(Ms(k).nlow_t .* cum_mask);
    if ~isempty(R{k}.waste)
        waste_cum(k, :) = cumsum(R{k}.waste .* cum_mask);
    end
end

if ~cfg_plot.rr_boot
    boot_cum(1, :) = NaN;
end

thr = cfg_plot.thr_factor * E_min1;

ts_def = { ...
    'C1_std_dod_globale', 'std(DoD) (80 satelliti)', ...
        vertcat(Ms.std_all_t), true, []; ...
    'C2_std_dod_visibili', 'std(DoD) tra i satelliti visibili', ...
        vertcat(Ms.std_vis_t), true, []; ...
    'C3_jain', 'Indice di Jain (visibili)', ...
        vertcat(Ms.jain_t), true, []; ...
    'C4_energia_minima_visibili', 'Energia minima tra i visibili [Wh]', ...
        vertcat(Ms.minE_t), true, thr; ...
    'C5_slot_sotto_soglia_cum', 'Satelliti visibili sotto soglia (cumulato)', ...
        low_cum, false, []; ...
    'C6_boot_cum', 'Boot cumulati', ...
        boot_cum, false, []; ...
    'C7_energia_sotto_Emin_cum', 'Energia sotto E_{min} cumulata [Wh]', ...
        uf_cum, false, []; ...
    'C8_energia_sprecata_cum', 'Energia sprecata cumulata [Wh]', ...
        waste_cum, false, []};

for j = 1:size(ts_def, 1)

    Y = ts_def{j, 3};

    if all(isnan(Y(:)))
        fprintf('Figura %s omessa (dato non disponibile).\n', ts_def{j, 1});
        continue;
    end

    [fig, ax] = new_fig(sprintf('Figure %s', ts_def{j, 1}));

    h = gobjects(1, 3);

    for k = 1:3

        y = Y(k, :);

        if all(isnan(y))
            continue;
        end

        if ts_def{j, 4} && cfg_plot.smooth_win > 1
            y = movmean(y, cfg_plot.smooth_win, 'omitnan');
        end

        h(k) = plot(ax, tt, y, '-', 'LineWidth', 1.5, 'Color', col3(k, :));

    end

    if ~isempty(ts_def{j, 5})
        yline(ax, ts_def{j, 5}, '--', 'Color', [0.45 0.45 0.45], ...
            'LineWidth', 1.1, 'HandleVisibility', 'off');
    end

    xline(ax, cfg_plot.T_warmup + 0.5, ':', 'Color', [0.35 0.35 0.35], ...
        'LineWidth', 1.1, 'HandleVisibility', 'off');

    xlabel(ax, 'Slot');
    ylabel(ax, ts_def{j, 2});

    ydat = Y(isfinite(Y));
    if ~isempty(ts_def{j, 5})
        ydat = [ydat(:); ts_def{j, 5}];
    end

    set_nice_lim(ax, 'y', ydat, 6);
    set_nice_lim(ax, 'x', [1 T_eff], 6);

    ok = isgraphics(h);
    legend(ax, h(ok), labels(ok), 'Location', 'best');

    save_fig(fig, ts_def{j, 1}, cfg_plot);

end


% ---- C9: satelliti visibili per slot (identico per i tre schemi)

[fig, ax] = new_fig('Figure C9_satelliti_visibili');

plot(ax, tt, Ms(3).nvis, '-', 'LineWidth', 1.5, 'Color', col3(3, :));

xline(ax, cfg_plot.T_warmup + 0.5, ':', 'Color', [0.35 0.35 0.35], ...
    'LineWidth', 1.1, 'HandleVisibility', 'off');

xlabel(ax, 'Slot');
ylabel(ax, 'Satelliti visibili');

set_nice_lim(ax, 'y', Ms(3).nvis, 6);
set_nice_lim(ax, 'x', [1 T_eff], 6);

save_fig(fig, 'C9_satelliti_visibili', cfg_plot);


%% ================================================================
%  FIGURE H1-H3
%  HEATMAP DoD PER SATELLITE (ordinati per pool)
%
%  Colori pieni = satellite visibile, sfumato = non visibile.
%% ================================================================

[~, ord] = sort(pool);

cnt = accumarray(findgroups(pool(ord)), 1);

for k = [3 2 1]

    [fig, ax] = new_fig(sprintf('Figure H%d - heatmap DoD - %s', 4 - k, labels{k}));

    grid(ax, 'off');

    Dk = R{k}.DoD(:, 2:T_eff + 1);

    imagesc(ax, 1:T_eff, 1:N, Dk(ord, :), ...
        'AlphaData', 0.30 + 0.70 * double(mask(ord, :)));

    caxis(ax, [0, 1 - E_min1 / E_max1]);
    colormap(ax, parula);

    set(ax, 'YDir', 'normal');

    yline(ax, cumsum(cnt(1:end-1)) + 0.5, '-', 'Color', [1 1 1], ...
        'LineWidth', 0.5, 'HandleVisibility', 'off');

    xline(ax, cfg_plot.T_warmup + 0.5, ':', 'Color', [1 1 1], ...
        'LineWidth', 1.1, 'HandleVisibility', 'off');

    set(ax, 'YTick', cumsum(cnt) - cnt/2, 'YTickLabel', pool_ids, ...
        'Layer', 'top');

    xlim(ax, [0.5 T_eff + 0.5]);
    ylim(ax, [0.5 N + 0.5]);

    xlabel(ax, 'Slot');
    ylabel(ax, 'Pool');

    cb = colorbar(ax);
    cb.Label.String = 'DoD';

    save_fig(fig, sprintf('H%d_heatmap_dod_%s', 4 - k, schemes{k}), cfg_plot, 'image');

end


%% ================================================================
%  FIGURE D1-D3
%  DISTRIBUZIONI (ECDF) A REGIME
%% ================================================================

mreg = mask(:, idx_dec);

d_def = { ...
    'D1_ecdf_dod_visibili',    'DoD (satelliti visibili)'; ...
    'D2_ecdf_energia_visibili','Energia dei satelliti visibili [Wh]'; ...
    'D3_ecdf_std_dod_slot',    'std(DoD) per slot'};

for j = 1:3

    [fig, ax] = new_fig(sprintf('Figure %s', d_def{j, 1}));

    h = gobjects(1, 3);
    allx = [];

    for k = 1:3

        switch j
            case 1
                v = R{k}.DoD(:, idx_dec + 1);
                v = v(mreg);
            case 2
                v = R{k}.E(:, idx_dec + 1);
                v = v(mreg);
            case 3
                v = Ms(k).std_vis_t(idx_dec);
        end

        [x, y] = ecdfm(v);

        h(k) = plot(ax, x, y, '-', 'LineWidth', 1.5, 'Color', col3(k, :));

        allx = [allx; x(:)]; %#ok<AGROW>

    end

    if j == 2
        xline(ax, thr, '--', 'Color', [0.45 0.45 0.45], ...
            'LineWidth', 1.1, 'HandleVisibility', 'off');
        allx = [allx; thr];
    end

    xlabel(ax, d_def{j, 2});
    ylabel(ax, 'F(x)');

    set_nice_lim(ax, 'x', allx, 6);
    ylim(ax, [0 1]);
    yticks(ax, 0:0.2:1);

    legend(ax, h, labels, 'Location', 'southeast');

    save_fig(fig, d_def{j, 1}, cfg_plot);

end


%% ================================================================
%  FIGURE P1-P5
%  DIAGNOSTICA PER POOL ORBITALE
%% ================================================================

p_def = { ...
    'P1_dod_medio_per_pool',      'DoD medio',                 'dod';
    'P2_cicli_equivalenti_pool',  'Cicli equivalenti pieni',   'efc';
    'P3_frazione_visibilita_pool','Frazione di visibilita''', 'visfrac';
    'P4_allocazione_media_pool',  'Allocazione media di VM',   'n';
    'P5_utilizzo_pool',           'Utilizzo medio [%]',        'util'};

for j = 1:size(p_def, 1)

    fld = p_def{j, 3};

    Y = nan(P, 3);
    for k = 1:3
        Y(:, k) = PPs(k).(fld)(:);
    end

    if all(isnan(Y(:)))
        fprintf('Figura %s omessa (dato non disponibile).\n', p_def{j, 1});
        continue;
    end

    [fig, ax] = new_fig(sprintf('Figure %s', p_def{j, 1}));

    b = bar(ax, 1:P, Y, 'grouped');

    for k = 1:3
        b(k).FaceColor = col3(k, :);
    end

    ydat = [Y(:); 0];

    if strcmp(fld, 'dod')

        drawnow;

        for k = 1:3
            errorbar(ax, b(k).XEndPoints, b(k).YData, PPs(k).dod_std(:)', ...
                'k.', 'LineWidth', 0.8, 'HandleVisibility', 'off');
        end

        Sd = [PPs(1).dod_std(:), PPs(2).dod_std(:), PPs(3).dod_std(:)];

        ydat = [ydat; reshape(Y + Sd, [], 1); reshape(Y - Sd, [], 1)];

    end

    xlim(ax, [0.3, P + 0.7]);
    xticks(ax, 1:P);
    xticklabels(ax, arrayfun(@num2str, pool_ids', 'UniformOutput', false));

    xlabel(ax, 'Pool');
    ylabel(ax, p_def{j, 2});

    set_nice_lim(ax, 'y', ydat, 6);

    legend(ax, b, labels, 'Location', 'best');

    save_fig(fig, p_def{j, 1}, cfg_plot);

end


%% ================================================================
%  FIGURE S1a-c, S2a-c
%  MAPPA DEI POOL: VISIBILITA' x HARVESTING x (ALLOCAZIONE | DoD)
%
%  X     = frazione di tempo in cui i satelliti del pool sono visibili
%  Y     = harvesting medio del pool [W]
%  Colore= S1: VM per satellite visibile (allocazione condizionata)
%          S2: DoD medio dei satelliti visibili
%  Marker= shell (cerchio / quadrato), etichetta = id del pool
%
%  Una figura per schema (a = MPC, b = greedy, c = RR). Scala colore e
%  assi sono identici fra i tre schemi: le figure sono confrontabili.
%% ================================================================

if isempty(harv_sat)

    fprintf('Figure S1/S2 omesse (harvesting non disponibile).\n');

else

    harv_pool = nan(P, 1);
    for p = 1:P
        harv_pool(p) = mean(harv_sat(pool == pool_ids(p)));
    end

    x_pool = PPs(1).visfrac(:);

    s_def = { ...
        'S1', 'n_vis',   'VM per satellite visibile'; ...
        'S2', 'dod_vis', 'DoD medio (satelliti visibili)'};

    mk_shell = {'o', 's', '^', 'd'};
    suffix   = {'a', 'b', 'c'};
    ord_s    = [3 2 1];

    for j = 1:2

        fld = s_def{j, 2};

        Call = [PPs(1).(fld); PPs(2).(fld); PPs(3).(fld)];
        Call = Call(isfinite(Call));

        if isempty(Call)
            fprintf('Figure %s omesse (dato non disponibile).\n', s_def{j, 1});
            continue;
        end

        % scala colore condivisa fra i tre schemi
        cstep = nice_step((max(Call) - min(Call)) / 5);
        clo   = floor(min(Call) / cstep + 1e-9) * cstep;
        chi   = ceil(max(Call)  / cstep - 1e-9) * cstep;
        if clo == chi, chi = clo + cstep; end

        for q = 1:3

            k = ord_s(q);
            c = PPs(k).(fld)(:);

            [fig, ax] = new_fig(sprintf('Figure %s%s - %s - %s', ...
                s_def{j, 1}, suffix{q}, s_def{j, 3}, labels{k}));

            set_nice_lim(ax, 'x', x_pool, 6);
            set_nice_lim(ax, 'y', harv_pool, 6);

            xl = xlim(ax);

            nsh = max(shell_pool);
            hs  = gobjects(1, nsh);

            for sh = 1:nsh

                ii = (shell_pool == sh) & isfinite(c);

                scatter(ax, x_pool(ii), harv_pool(ii), 90, c(ii), ...
                    mk_shell{sh}, 'filled', ...
                    'MarkerEdgeColor', 'k', 'LineWidth', 0.8);

                hs(sh) = plot(ax, nan, nan, mk_shell{sh}, ...
                    'MarkerSize', 8, 'MarkerFaceColor', [0.75 0.75 0.75], ...
                    'MarkerEdgeColor', 'k', 'LineWidth', 0.8);

            end

            % etichetta: id del pool, a destra del marker
            dx = 0.018 * diff(xl);

            for p = 1:P

                if ~isfinite(c(p))
                    continue;
                end

                text(ax, x_pool(p) + dx, harv_pool(p), ...
                    num2str(pool_ids(p)), ...
                    'FontSize', cfg_plot.font_size - 1, ...
                    'HorizontalAlignment', 'left', ...
                    'VerticalAlignment', 'middle');

            end

            colormap(ax, parula);
            caxis(ax, [clo chi]);

            cb = colorbar(ax);
            cb.Label.String = s_def{j, 3};
            cb.Ticks = clo:cstep:chi;

            xlabel(ax, 'Frazione di tempo in visibilita''');
            ylabel(ax, 'Harvesting medio del pool [W]');

            legend(ax, hs, arrayfun(@(v) sprintf('Shell %d', v), 1:nsh, ...
                'UniformOutput', false), 'Location', 'best');

            save_fig(fig, sprintf('%s%s_mappa_pool_%s_%s', s_def{j, 1}, ...
                suffix{q}, fld, schemes{k}), cfg_plot);

        end

    end

end


%% ================================================================
%  FIGURE R1
%  RIEPILOGO NORMALIZZATO (1 = schema peggiore)
%% ================================================================

V = [ ...
    [Ms.std_mean]; ...
    1 - [Ms.jain_mean]; ...
    [Ms.boot]; ...
    [Ms.near_min]; ...
    [Ms.underflow]];

lbl_R1 = {'std(DoD)', '1 - Jain', 'Boot', 'Slot < E_{crit}', 'E sotto E_{min}'};

keep = any(isfinite(V), 2) & max(V, [], 2, 'omitnan') > 0;

V  = V(keep, :);
Vn = V ./ max(V, [], 2, 'omitnan');

[fig, ax] = new_fig('Figure R1 - riepilogo normalizzato');

b = bar(ax, Vn, 'grouped');

for k = 1:3
    b(k).FaceColor = col3(k, :);
end

xticks(ax, 1:nnz(keep));
xticklabels(ax, lbl_R1(keep));

ylabel(ax, 'Valore normalizzato (1 = peggiore)');

ylim(ax, [0 1]);
yticks(ax, 0:0.2:1);

legend(ax, b, labels, 'Location', 'northeast');

save_fig(fig, 'R1_riepilogo_normalizzato', cfg_plot);


%% ================================================================
%  TABELLE
%% ================================================================

rows = { ...
    'std(DoD) medio $\downarrow$',              [Ms.std_mean],  4, 'min'; ...
    'Indice di Jain $\uparrow$',                [Ms.jain_mean], 4, 'max'; ...
    'Boot (transizioni $r$) $\downarrow$',      [Ms.boot],      0, 'min'; ...
    sprintf('Slot $< \\SI{%g}{\\Wh}$ $\\downarrow$', thr), [Ms.near_min],  0, 'min'; ...
    'DoD di caso peggiore $\downarrow$',        [Ms.dod_max],   4, 'min'; ...
    'Energia sprecata [\si{\Wh}] $\downarrow$', [Ms.waste],     0, 'min'};

fid = fopen(fullfile(cfg_plot.out_dir, 'tab_confronto_completo.tex'), 'w');

fprintf(fid, '%s\n', '\begin{tabular}{lccc}', '\toprule', ...
    sprintf(' Metrica & Round-robin & Greedy ($H_p{=}1$) & MPC ($H_p{=}%d$) \\\\', Hp_mpc), ...
    '\midrule');

for i = 1:size(rows, 1)

    v   = rows{i, 2};
    dec = rows{i, 3};
    vv  = v(~isnan(v));

    if isempty(vv)
        continue;
    end

    if strcmp(rows{i, 4}, 'min')
        bi = find(v == min(vv));
    else
        bi = find(v == max(vv));
    end

    if numel(bi) == numel(vv)
        bi = [];            % pari merito: nessun grassetto
    end

    cells = cell(1, 3);

    for k = 1:3
        cells{k} = fmtv(v(k), dec);
        if any(bi == k)
            cells{k} = ['\textbf{' cells{k} '}'];
        end
    end

    fprintf(fid, '%s\n', [rows{i, 1} ' & ' strjoin(cells, ' & ') ' \\']);

end

fprintf(fid, '%s\n', '\bottomrule', '\end{tabular}');
fclose(fid);

Tb = table( ...
    labels', ...
    [Ms.std_mean]', [Ms.std_all]', [Ms.jain_mean]', [Ms.boot]', ...
    [Ms.near_min]', [Ms.dod_max]', [Ms.underflow]', [Ms.waste]', ...
    [Ms.unmet]', [Ms.efc]', ...
    'VariableNames', { ...
    'Schema', 'std_DoD_vis', 'std_DoD_glob', 'Jain', 'boot', ...
    'slot_sotto_soglia', 'DoD_max', 'underflow_Wh', 'waste_Wh', ...
    'slot_unmet', 'cicli_eq'});

disp(Tb);

writetable(Tb, fullfile(cfg_plot.out_dir, 'tab_tre_vie.csv'));

save(fullfile(cfg_plot.out_dir, 'risultati_tre_vie.mat'), ...
    'Ms', 'PPs', 'cfg_plot', 'red_ea', 'red_pred', 'red_tot', ...
    'red_glob', 'persist');

fprintf('\nFigure salvate in "%s".\n', cfg_plot.out_dir);
fprintf('Analisi a tre vie completata.\n');


%% ================================================================
%  FUNZIONI LOCALI
%% ================================================================


function S = pick_scheme(out, cands)

for i = 1:numel(cands)
    if isfield(out, cands{i})
        S = out.(cands{i});
        return;
    end
end

error('Schema non trovato in out. Campi disponibili: %s', ...
    strjoin(fieldnames(out)', ', '));

end


%% ================================================================

function x = opt_series(S, cands, T)

x = [];

for i = 1:numel(cands)
    if isfield(S, cands{i})
        v = double(S.(cands{i}));
        if min(size(v)) > 1
            v = sum(v, 1);
        end
        v = v(:)';
        if numel(v) >= T
            x = v(1:T);
        end
        return;
    end
end

end


%% ================================================================

function X = opt_matrix(S, cands, N, T)

X = [];

for i = 1:numel(cands)
    if isfield(S, cands{i})
        v = double(S.(cands{i}));
        if size(v, 1) ~= N && size(v, 2) == N
            v = v.';
        end
        if size(v, 1) == N && size(v, 2) >= T
            X = v(:, 1:T);
        end
        return;
    end
end

end


%% ================================================================

function m = scheme_metrics(r, mask, E_min1, E_max1, T, idx_dec, thr_factor)

% Stesse definizioni di qual_metrics (plot_Hp_sweep), ma calcolate su
% TUTTI gli slot per le serie temporali; le medie usano solo il regime.
%
%   DoD_log(:, s+1) = stato a fine slot s     (s = 1..T)
%   V_pool(:, s)    = visibilita' nello slot s

Dall = r.DoD(:, 2:T+1);
Eall = r.E(:,   2:T+1);

thr = thr_factor * E_min1;

m.nvis      = sum(mask, 1);
m.std_all_t = std(Dall, 0, 1);

m.std_vis_t = nan(1, T);
m.jain_t    = nan(1, T);
m.minE_t    = nan(1, T);
m.nlow_t    = zeros(1, T);

for s = 1:T

    iv = find(mask(:, s));
    nv = numel(iv);

    if nv >= 2
        m.std_vis_t(s) = std(Dall(iv, s));
    end

    if nv >= 1

        ef  = 1 - Dall(iv, s);
        den = nv * sum(ef.^2);

        if den > 0
            m.jain_t(s) = sum(ef)^2 / den;
        end

        m.minE_t(s) = min(Eall(iv, s));
        m.nlow_t(s) = nnz(Eall(iv, s) < thr);

    end

end

if ~isempty(r.r)
    m.boot_t = [0, sum(max(0, diff(r.r(:, 1:T), 1, 2)), 1)];
else
    m.boot_t = nan(1, T);
end

Dm = Dall;
Dm(~mask) = NaN;

m.std_mean  = mean(m.std_vis_t(idx_dec), 'omitnan');
m.std_all   = mean(m.std_all_t(idx_dec), 'omitnan');
m.jain_mean = mean(m.jain_t(idx_dec),    'omitnan');
m.dod_max   = max(Dm(:, idx_dec), [], 'all', 'omitnan');
m.near_min  = sum(m.nlow_t(idx_dec));
m.boot      = sum(m.boot_t(idx_dec(2:end)));
m.underflow = sum(r.uf(idx_dec));

if isempty(r.waste), m.waste = NaN; else, m.waste = sum(r.waste(idx_dec)); end
if isempty(r.unmet), m.unmet = NaN; else, m.unmet = nnz(r.unmet(idx_dec) > 1e-9); end

dis = max(-diff(r.E(:, idx_dec(1):T+1), 1, 2), 0);

m.efc_sat = sum(dis, 2) / E_max1;
m.efc     = mean(m.efc_sat);

end


%% ================================================================

function pp = pool_metrics(r, m, mask, pool, pool_ids, idx_dec, nmax)

P = numel(pool_ids);

pp.dod = nan(P, 1);   pp.dod_std = nan(P, 1);
pp.efc = nan(P, 1);   pp.visfrac = nan(P, 1);
pp.n   = nan(P, 1);   pp.util    = nan(P, 1);
pp.dod_vis = nan(P, 1);   pp.n_vis = nan(P, 1);

Dreg = r.DoD(:, idx_dec + 1);

for p = 1:P

    idx = (pool == pool_ids(p));

    x = Dreg(idx, :);

    pp.dod(p)     = mean(x(:));
    pp.dod_std(p) = std(x(:));
    pp.efc(p)     = mean(m.efc_sat(idx));

    v = mask(idx, idx_dec);

    pp.visfrac(p) = mean(v(:));

    if any(v(:))
        pp.dod_vis(p) = mean(x(v));
    end

    if ~isempty(r.n)

        nn = r.n(idx, idx_dec);

        pp.n(p) = mean(nn(:));

        if any(v(:))
            pp.n_vis(p) = mean(nn(v));
        end

        if ~isempty(nmax)

            if numel(nmax) == numel(pool)
                nm = nmax(idx);
                u  = nn ./ nm;
            elseif isscalar(nmax)
                u = nn ./ nmax;
            else
                u = [];
            end

            if ~isempty(u)
                pp.util(p) = 100 * mean(u(:));
            end

        end

    end

end

end


%% ================================================================

function [x, y] = ecdfm(v)

v = sort(v(isfinite(v)));

x = v(:);
y = (1:numel(v))' / numel(v);

end


%% ================================================================

function print_row(name, v, dec)

fprintf('%-28s', name);

for k = 1:numel(v)

    if isnan(v(k))
        fprintf('%15s', '---');
    else
        fprintf(['%15.' num2str(dec) 'f'], v(k));
    end

end

fprintf('\n');

end


%% ================================================================

function s = fmtv(x, dec)

if isnan(x)
    s = '---';
elseif dec == 0
    s = sprintf('%d', round(x));
else
    s = strrep(sprintf(['%.' num2str(dec) 'f'], x), '.', ',');
end

end


%% ================================================================

function s = tern(c, a, b)

if c
    s = a;
else
    s = b;
end

end


%% ================================================================
%  NEW FIGURE
%% ================================================================

function [fig, ax] = new_fig(name)

persistent n

if isempty(n)
    n = 0;
end

n = mod(n, 10) + 1;

fig = figure( ...
    'Color', 'w', ...
    'Position', [150 + 30*n, 100 + 20*n, 760, 520], ...
    'Name', name, ...
    'NumberTitle', 'off');

ax = axes(fig);

hold(ax, 'on');
grid(ax, 'on');
box(ax, 'on');

end


%% ================================================================
%  NICE LINEAR AXIS (x oppure y)
%% ================================================================

function set_nice_lim(ax, which, v, n_intervals)

% Stesso criterio di set_nice_ylim in plot_Hp_sweep:
%   - dati contenuti nell'asse;
%   - passo "nice", limiti multipli del passo;
%   - primo e ultimo tick coincidono con i bordi del box.

if nargin < 4
    n_intervals = 6;
end

v = double(v(:));
v = v(isfinite(v));

if isempty(v)
    return;
end

vmin = min(v);
vmax = max(v);

if vmin == vmax

    if vmin == 0

        lo = -1;
        hi = 1;
        step = 1;

    else

        step = nice_step(abs(vmin) / n_intervals);

        lo = floor(vmin / step + 1e-9) * step;
        hi = ceil(vmax / step - 1e-9) * step;

        if lo == hi
            lo = lo - step;
            hi = hi + step;
        end

    end

else

    step = nice_step((vmax - vmin) / n_intervals);

    lo = floor(vmin / step + 1e-9) * step;
    hi = ceil(vmax / step - 1e-9) * step;

end

lo = clean_number(lo, step);
hi = clean_number(hi, step);

ticks = lo:step:hi;
ticks(end) = hi;

switch which

    case 'y'
        ylim(ax, [lo hi]);
        yticks(ax, ticks);

    case 'x'
        xlim(ax, [lo hi]);
        xticks(ax, ticks);

end

end


%% ================================================================
%  NICE STEP
%% ================================================================

function step = nice_step(raw_step)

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

if step == 0
    return;
end

x = round(x / step) * step;

end


%% ================================================================
%  SAVE FIGURE
%% ================================================================

function save_fig(fig, base, cfg_plot, pdf_content)

% pdf_content: 'vector' (default) oppure 'image' (per heatmap, molto piu' veloce)

if nargin < 4
    pdf_content = 'vector';
end

t0 = tic;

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
        pdf_content, ...
        'Resolution', ...
        cfg_plot.png_dpi);

end

fprintf('  salvata %-45s %5.1f s\n', base, toc(t0));

end





% 
% %% ================================================================
% %  ANALISI_TRE_VIE - confronto Round-robin / Greedy / MPC
% %
% %  Stile coerente con plot_Hp_sweep: Times New Roman 11, nessun titolo,
% %  figure singole, assi "nice", salvataggio PNG + PDF vettoriale.
% %
% %  Figure (tutte singole):
% %
% %  FIGURE C1-C9   Analisi temporale
% %     C1  std(DoD) globale (80 satelliti)
% %     C2  std(DoD) visible-only
% %     C3  Indice di Jain
% %     C4  Energia minima tra i satelliti visibili
% %     C5  Satelliti visibili sotto soglia critica (cumulato)
% %     C6  Boot cumulati
% %     C7  Energia sotto E_min cumulata
% %     C8  Energia sprecata cumulata        (se il campo esiste)
% %     C9  Satelliti visibili per slot
% %
% %  FIGURE H1-H3   Heatmap del DoD per satellite (una per schema)
% %  FIGURE D1-D3   ECDF: DoD visibili, energia visibili, std(DoD) per slot
% %  FIGURE P1-P5   Diagnostica per pool orbitale
% %  FIGURE S1a-c   Mappa dei pool: visibilita' (x), harvesting (y), colore =
% %                 allocazione per satellite visibile - una figura per schema
% %  FIGURE S2a-c   Idem, colore = DoD medio dei satelliti visibili
% %  FIGURE R1      Riepilogo normalizzato a regime
% %
% %  CRITERIO ASSI: identico a plot_Hp_sweep (estremi contenuti, limiti
% %  arrotondati, passo uniforme, primo/ultimo tick = bordi del box).
% %% ================================================================
% 
% clear;
% clc;
% close all;
% 
% 
% %% ================================================================
% %  CONFIGURAZIONE
% %% ================================================================
% 
% cfg_plot = struct();
% 
% cfg_plot.mat_file    = 'Hp_20_TL60.mat';
% cfg_plot.out_dir     = 'figs_tre_vie';
% 
% cfg_plot.T_warmup    = 30;      % come plot_Hp_sweep
% cfg_plot.thr_factor  = 1.4;     % come plot_Hp_sweep: soglia = thr_factor * E_min
% cfg_plot.rr_boot     = false;   % RR non ha concetto di residenza
% cfg_plot.smooth_win  = 1;       % media mobile sulle curve temporali (1 = off)
% cfg_plot.n_pool      = 16;      % usato solo se env_slim non contiene il pool
% 
% cfg_plot.font        = 'Times New Roman';
% cfg_plot.font_size   = 11;
% 
% cfg_plot.save_pdf    = true;
% cfg_plot.png_dpi     = 300;
% 
% % Schemi, nell'ordine delle colonne di tabella
% schemes = {'rr', 'greedy', 'mpc'};
% 
% names.rr     = {'rr', 'RR', 'roundrobin', 'round_robin'};
% names.greedy = {'greedy', 'Greedy', 'gr'};
% names.mpc    = {'mpc', 'MPC'};
% 
% % Campi opzionali (se assenti la figura/metrica relativa viene saltata)
% cand.waste = {'waste_log', 'wasted_log', 'overflow_log', 'spill_log', 'sat_log'};
% cand.unmet = {'unmet_log', 'deficit_log', 'unserved_log'};
% cand.n     = {'n_log', 'alloc_log', 'nalloc_log'};
% cand.nmax  = {'n_max', 'nmax', 'n_max_s'};
% 
% %% ================================================================
% %  IMPOSTAZIONI GRAFICHE
% %% ================================================================
% 
% FN = cfg_plot.font;
% 
% set(groot, ...
%     'defaultAxesFontName',     FN, ...
%     'defaultTextFontName',     FN, ...
%     'defaultLegendFontName',   FN, ...
%     'defaultColorbarFontName', FN, ...
%     'defaultAxesFontSize',     cfg_plot.font_size, ...
%     'defaultLegendFontSize',   cfg_plot.font_size - 1);
% 
% if ~isfolder(cfg_plot.out_dir)
%     mkdir(cfg_plot.out_dir);
% end
% 
% % Colori: RR rosso, greedy verde, MPC blu (toni smorzati come nello sweep)
% col3 = [0.75 0.30 0.30;
%         0.30 0.58 0.38;
%         0.20 0.40 0.70];
% 
% Hp_mpc = [];   % valorizzato dopo il caricamento
% 
% 
% %% ================================================================
% %  1. CARICAMENTO
% %% ================================================================
% 
% Z = load(cfg_plot.mat_file, 'cfg', 'out', 'env_slim');
% 
% V_pool = Z.env_slim.V_pool;
% H_pool = Z.env_slim.H_profile_pool;
% E_min1 = Z.env_slim.E_min(1);
% 
% if isfield(Z.env_slim, 'E_max')
%     E_max1 = Z.env_slim.E_max(1);
% elseif isfield(Z.cfg, 'E_max')
%     E_max1 = Z.cfg.E_max(1);
% else
%     E_max1 = 200;
%     warning('E_max non trovato: assumo %g Wh.', E_max1);
% end
% 
% N      = size(V_pool, 1);
% T_sim  = Z.cfg.T_sim;
% Hp_mpc = Z.cfg.Hp;
% 
% labels = {'Round-robin', 'Greedy (H_p = 1)', sprintf('MPC (H_p = %d)', Hp_mpc)};
% 
% fprintf('File %s: N = %d satelliti, T_sim = %d, Hp(MPC) = %d\n', ...
%     cfg_plot.mat_file, N, T_sim, Hp_mpc);
% 
% 
% %% ================================================================
% %  2. FINESTRA COMUNE E POOL
% %% ================================================================
% 
% if isfield(Z.out.mpc, 't_stop')
%     T_eff = min(T_sim, double(Z.out.mpc.t_stop));
% else
%     T_eff = T_sim;
% end
% 
% idx_all = 1:T_eff;
% idx_dec = (cfg_plot.T_warmup + 1):T_eff;
% 
% if numel(idx_dec) < 10
%     error('Finestra a regime troppo corta (T_eff = %d).', T_eff);
% end
% 
% regmask = false(1, T_eff);
% regmask(idx_dec) = true;
% 
% mask = logical(V_pool(:, idx_all));
% 
% pool = [];
% for f = {'pool_id', 'pool', 'plane_id', 'plane'}
%     if isfield(Z.env_slim, f{1}) && numel(Z.env_slim.(f{1})) == N
%         pool = double(Z.env_slim.(f{1})(:));
%         break;
%     end
% end
% 
% if isempty(pool)
%     pool = ceil((1:N)' / (N / cfg_plot.n_pool));
%     warning('Pool non trovato in env_slim: assumo satelliti ordinati per piano.');
% end
% 
% if min(pool) == 0
%     pool = pool + 1;
% end
% 
% pool_ids = unique(pool);
% P = numel(pool_ids);
% 
% % Shell di appartenenza di ciascun pool (marker diverso nelle mappe S1/S2)
% shell_pool = [];
% for f = {'shell_id', 'shell'}
%     if isfield(Z.env_slim, f{1}) && numel(Z.env_slim.(f{1})) == N
%         sh = double(Z.env_slim.(f{1})(:));
%         shell_pool = nan(P, 1);
%         for p = 1:P
%             shell_pool(p) = mode(sh(pool == pool_ids(p)));
%         end
%         break;
%     end
% end
% 
% if isempty(shell_pool)
%     shell_pool = ceil(pool_ids(:) / (P / 2));
%     warning('Shell non trovata in env_slim: assumo meta'' dei pool per shell.');
% end
% 
% [~, ~, shell_pool] = unique(shell_pool);
% 
% nmax = [];
% for f = cand.nmax
%     if isfield(Z.env_slim, f{1})
%         nmax = double(Z.env_slim.(f{1})(:));
%         break;
%     end
% end
% 
% Hh = double(H_pool);
% if size(Hh, 1) ~= N && size(Hh, 2) == N
%     Hh = Hh.';
% end
% harv_sat = [];
% if size(Hh, 1) == N && size(Hh, 2) >= T_eff
%     harv_sat = mean(Hh(:, idx_dec), 2);
% end
% 
% 
% %% ================================================================
% %  3. METRICHE PER SCHEMA
% %% ================================================================
% 
% R  = cell(1, 3);
% M  = cell(1, 3);
% PP = cell(1, 3);
% 
% for k = 1:3
% 
%     S = pick_scheme(Z.out, names.(schemes{k}));
% 
%     r_k.DoD = double(S.DoD_log);
%     r_k.E   = double(S.E_log);
%     r_k.r   = double(S.r_log);
%     r_k.uf  = double(S.underflow_log(:))';
%     r_k.waste = opt_series(S, cand.waste, T_eff);
%     r_k.unmet = opt_series(S, cand.unmet, T_eff);
%     r_k.n     = opt_matrix(S, cand.n, N, T_eff);
% 
%     if size(r_k.DoD, 2) < T_eff + 1 || size(r_k.E, 2) < T_eff + 1
%         error('DoD_log/E_log di "%s" hanno meno di T_eff+1 colonne.', schemes{k});
%     end
% 
%     R{k}  = r_k;
%     M{k}  = scheme_metrics(r_k, mask, E_min1, E_max1, T_eff, idx_dec, ...
%         cfg_plot.thr_factor);
%     PP{k} = pool_metrics(r_k, M{k}, mask, pool, pool_ids, idx_dec, nmax);
% 
% end
% 
% Ms  = [M{:}];
% PPs = [PP{:}];
% 
% red_ea   = 1 - Ms(2).std_mean / Ms(1).std_mean;
% red_pred = 1 - Ms(3).std_mean / Ms(2).std_mean;
% red_tot  = 1 - Ms(3).std_mean / Ms(1).std_mean;
% red_glob = 1 - Ms(3).std_all  / Ms(1).std_all;
% 
% persist = mean( ...
%     Ms(3).std_vis_t(idx_dec) < Ms(2).std_vis_t(idx_dec) & ...
%     Ms(2).std_vis_t(idx_dec) < Ms(1).std_vis_t(idx_dec));
% 
% 
% %% ================================================================
% %  4. RIEPILOGO IN CONSOLE
% %% ================================================================
% 
% fprintf('\n--- Riepilogo a regime (slot %d-%d, visible-only) ---\n', ...
%     idx_dec(1), idx_dec(end));
% fprintf('%-28s %14s %14s %14s\n', 'Metrica', labels{:});
% 
% print_row('std(DoD) medio',          [Ms.std_mean],  4);
% print_row('std(DoD) globale',        [Ms.std_all],   4);
% print_row('Indice di Jain',          [Ms.jain_mean], 4);
% print_row('Boot (transizioni r)',    [Ms.boot],      0);
% print_row('Slot sotto soglia',       [Ms.near_min],  0);
% print_row('DoD di caso peggiore',    [Ms.dod_max],   4);
% print_row('Energia sotto E_min [Wh]',[Ms.underflow], 1);
% print_row('Energia sprecata [Wh]',   [Ms.waste],     0);
% print_row('Slot con unmet',          [Ms.unmet],     0);
% print_row('Cicli equivalenti',       [Ms.efc],       3);
% 
% fprintf(['\nRiduzione std(DoD): greedy vs RR %.1f%% | MPC vs greedy %.1f%% | ' ...
%     'MPC vs RR %.1f%% | globale MPC vs RR %.1f%%\n'], ...
%     100*red_ea, 100*red_pred, 100*red_tot, 100*red_glob);
% fprintf('Ordinamento MPC < greedy < RR rispettato nel %.1f%% degli slot a regime\n', ...
%     100*persist);
% fprintf('Satelliti visibili per slot: media %.1f, min %d, max %d (riduzione variabili intere ~%.0f%%)\n', ...
%     mean(Ms(3).nvis), min(Ms(3).nvis), max(Ms(3).nvis), ...
%     100 * (1 - mean(Ms(3).nvis) / N));
% 
% fprintf('\n');
% 
% 
% %% ================================================================
% %  FIGURE C1-C9
% %  ANALISI TEMPORALE
% %% ================================================================
% 
% tt = 1:T_eff;
% 
% cum_mask = double(regmask);
% 
% boot_cum = zeros(3, T_eff);
% uf_cum   = zeros(3, T_eff);
% low_cum  = zeros(3, T_eff);
% waste_cum = nan(3, T_eff);
% 
% for k = 1:3
%     bt = Ms(k).boot_t;
%     bt(1:cfg_plot.T_warmup + 1) = 0;
%     boot_cum(k, :) = cumsum(bt);
%     uf_cum(k, :)   = cumsum(R{k}.uf(1:T_eff) .* cum_mask);
%     low_cum(k, :)  = cumsum(Ms(k).nlow_t .* cum_mask);
%     if ~isempty(R{k}.waste)
%         waste_cum(k, :) = cumsum(R{k}.waste .* cum_mask);
%     end
% end
% 
% if ~cfg_plot.rr_boot
%     boot_cum(1, :) = NaN;
% end
% 
% thr = cfg_plot.thr_factor * E_min1;
% 
% ts_def = { ...
%     'C1_std_dod_globale', 'std(DoD) (80 satelliti)', ...
%         vertcat(Ms.std_all_t), true, []; ...
%     'C2_std_dod_visibili', 'std(DoD) tra i satelliti visibili', ...
%         vertcat(Ms.std_vis_t), true, []; ...
%     'C3_jain', 'Indice di Jain (visibili)', ...
%         vertcat(Ms.jain_t), true, []; ...
%     'C4_energia_minima_visibili', 'Energia minima tra i visibili [Wh]', ...
%         vertcat(Ms.minE_t), true, thr; ...
%     'C5_slot_sotto_soglia_cum', 'Satelliti visibili sotto soglia (cumulato)', ...
%         low_cum, false, []; ...
%     'C6_boot_cum', 'Boot cumulati', ...
%         boot_cum, false, []; ...
%     'C7_energia_sotto_Emin_cum', 'Energia sotto E_{min} cumulata [Wh]', ...
%         uf_cum, false, []; ...
%     'C8_energia_sprecata_cum', 'Energia sprecata cumulata [Wh]', ...
%         waste_cum, false, []};
% 
% for j = 1:size(ts_def, 1)
% 
%     Y = ts_def{j, 3};
% 
%     if all(isnan(Y(:)))
%         fprintf('Figura %s omessa (dato non disponibile).\n', ts_def{j, 1});
%         continue;
%     end
% 
%     [fig, ax] = new_fig(sprintf('Figure %s', ts_def{j, 1}));
% 
%     h = gobjects(1, 3);
% 
%     for k = 1:3
% 
%         y = Y(k, :);
% 
%         if all(isnan(y))
%             continue;
%         end
% 
%         if ts_def{j, 4} && cfg_plot.smooth_win > 1
%             y = movmean(y, cfg_plot.smooth_win, 'omitnan');
%         end
% 
%         h(k) = plot(ax, tt, y, '-', 'LineWidth', 1.5, 'Color', col3(k, :));
% 
%     end
% 
%     if ~isempty(ts_def{j, 5})
%         yline(ax, ts_def{j, 5}, '--', 'Color', [0.45 0.45 0.45], ...
%             'LineWidth', 1.1, 'HandleVisibility', 'off');
%     end
% 
%     xline(ax, cfg_plot.T_warmup + 0.5, ':', 'Color', [0.35 0.35 0.35], ...
%         'LineWidth', 1.1, 'HandleVisibility', 'off');
% 
%     xlabel(ax, 'Slot');
%     ylabel(ax, ts_def{j, 2});
% 
%     ydat = Y(isfinite(Y));
%     if ~isempty(ts_def{j, 5})
%         ydat = [ydat(:); ts_def{j, 5}];
%     end
% 
%     set_nice_lim(ax, 'y', ydat, 6);
%     set_nice_lim(ax, 'x', [1 T_eff], 6);
% 
%     ok = isgraphics(h);
%     legend(ax, h(ok), labels(ok), 'Location', 'best');
% 
%     save_fig(fig, ts_def{j, 1}, cfg_plot);
% 
% end
% 
% 
% % ---- C9: satelliti visibili per slot (identico per i tre schemi)
% 
% [fig, ax] = new_fig('Figure C9_satelliti_visibili');
% 
% plot(ax, tt, Ms(3).nvis, '-', 'LineWidth', 1.5, 'Color', col3(3, :));
% 
% xline(ax, cfg_plot.T_warmup + 0.5, ':', 'Color', [0.35 0.35 0.35], ...
%     'LineWidth', 1.1, 'HandleVisibility', 'off');
% 
% xlabel(ax, 'Slot');
% ylabel(ax, 'Satelliti visibili');
% 
% set_nice_lim(ax, 'y', Ms(3).nvis, 6);
% set_nice_lim(ax, 'x', [1 T_eff], 6);
% 
% save_fig(fig, 'C9_satelliti_visibili', cfg_plot);
% 
% 
% %% ================================================================
% %  FIGURE H1-H3
% %  HEATMAP DoD PER SATELLITE (ordinati per pool)
% %
% %  Colori pieni = satellite visibile, sfumato = non visibile.
% %% ================================================================
% 
% [~, ord] = sort(pool);
% 
% cnt = accumarray(findgroups(pool(ord)), 1);
% 
% for k = [3 2 1]
% 
%     [fig, ax] = new_fig(sprintf('Figure H%d - heatmap DoD - %s', 4 - k, labels{k}));
% 
%     grid(ax, 'off');
% 
%     Dk = R{k}.DoD(:, 2:T_eff + 1);
% 
%     imagesc(ax, 1:T_eff, 1:N, Dk(ord, :), ...
%         'AlphaData', 0.30 + 0.70 * double(mask(ord, :)));
% 
%     caxis(ax, [0, 1 - E_min1 / E_max1]);
%     colormap(ax, parula);
% 
%     set(ax, 'YDir', 'normal');
% 
%     yline(ax, cumsum(cnt(1:end-1)) + 0.5, '-', 'Color', [1 1 1], ...
%         'LineWidth', 0.5, 'HandleVisibility', 'off');
% 
%     xline(ax, cfg_plot.T_warmup + 0.5, ':', 'Color', [1 1 1], ...
%         'LineWidth', 1.1, 'HandleVisibility', 'off');
% 
%     set(ax, 'YTick', cumsum(cnt) - cnt/2, 'YTickLabel', pool_ids, ...
%         'Layer', 'top');
% 
%     xlim(ax, [0.5 T_eff + 0.5]);
%     ylim(ax, [0.5 N + 0.5]);
% 
%     xlabel(ax, 'Slot');
%     ylabel(ax, 'Pool');
% 
%     cb = colorbar(ax);
%     cb.Label.String = 'DoD';
% 
%     save_fig(fig, sprintf('H%d_heatmap_dod_%s', 4 - k, schemes{k}), cfg_plot);
% 
% end
% 
% 
% %% ================================================================
% %  FIGURE D1-D3
% %  DISTRIBUZIONI (ECDF) A REGIME
% %% ================================================================
% 
% mreg = mask(:, idx_dec);
% 
% d_def = { ...
%     'D1_ecdf_dod_visibili',    'DoD (satelliti visibili)'; ...
%     'D2_ecdf_energia_visibili','Energia dei satelliti visibili [Wh]'; ...
%     'D3_ecdf_std_dod_slot',    'std(DoD) per slot'};
% 
% for j = 1:3
% 
%     [fig, ax] = new_fig(sprintf('Figure %s', d_def{j, 1}));
% 
%     h = gobjects(1, 3);
%     allx = [];
% 
%     for k = 1:3
% 
%         switch j
%             case 1
%                 v = R{k}.DoD(:, idx_dec + 1);
%                 v = v(mreg);
%             case 2
%                 v = R{k}.E(:, idx_dec + 1);
%                 v = v(mreg);
%             case 3
%                 v = Ms(k).std_vis_t(idx_dec);
%         end
% 
%         [x, y] = ecdfm(v);
% 
%         h(k) = plot(ax, x, y, '-', 'LineWidth', 1.5, 'Color', col3(k, :));
% 
%         allx = [allx; x(:)]; %#ok<AGROW>
% 
%     end
% 
%     if j == 2
%         xline(ax, thr, '--', 'Color', [0.45 0.45 0.45], ...
%             'LineWidth', 1.1, 'HandleVisibility', 'off');
%         allx = [allx; thr];
%     end
% 
%     xlabel(ax, d_def{j, 2});
%     ylabel(ax, 'F(x)');
% 
%     set_nice_lim(ax, 'x', allx, 6);
%     ylim(ax, [0 1]);
%     yticks(ax, 0:0.2:1);
% 
%     legend(ax, h, labels, 'Location', 'southeast');
% 
%     save_fig(fig, d_def{j, 1}, cfg_plot);
% 
% end
% 
% 
% %% ================================================================
% %  FIGURE P1-P5
% %  DIAGNOSTICA PER POOL ORBITALE
% %% ================================================================
% 
% p_def = { ...
%     'P1_dod_medio_per_pool',      'DoD medio',                 'dod';
%     'P2_cicli_equivalenti_pool',  'Cicli equivalenti pieni',   'efc';
%     'P3_frazione_visibilita_pool','Frazione di visibilita''', 'visfrac';
%     'P4_allocazione_media_pool',  'Allocazione media di VM',   'n';
%     'P5_utilizzo_pool',           'Utilizzo medio [%]',        'util'};
% 
% for j = 1:size(p_def, 1)
% 
%     fld = p_def{j, 3};
% 
%     Y = nan(P, 3);
%     for k = 1:3
%         Y(:, k) = PPs(k).(fld)(:);
%     end
% 
%     if all(isnan(Y(:)))
%         fprintf('Figura %s omessa (dato non disponibile).\n', p_def{j, 1});
%         continue;
%     end
% 
%     [fig, ax] = new_fig(sprintf('Figure %s', p_def{j, 1}));
% 
%     b = bar(ax, 1:P, Y, 'grouped');
% 
%     for k = 1:3
%         b(k).FaceColor = col3(k, :);
%     end
% 
%     ydat = [Y(:); 0];
% 
%     if strcmp(fld, 'dod')
% 
%         drawnow;
% 
%         for k = 1:3
%             errorbar(ax, b(k).XEndPoints, b(k).YData, PPs(k).dod_std(:)', ...
%                 'k.', 'LineWidth', 0.8, 'HandleVisibility', 'off');
%         end
% 
%         Sd = [PPs(1).dod_std(:), PPs(2).dod_std(:), PPs(3).dod_std(:)];
% 
%         ydat = [ydat; reshape(Y + Sd, [], 1); reshape(Y - Sd, [], 1)];
% 
%     end
% 
%     xlim(ax, [0.3, P + 0.7]);
%     xticks(ax, 1:P);
%     xticklabels(ax, arrayfun(@num2str, pool_ids', 'UniformOutput', false));
% 
%     xlabel(ax, 'Pool');
%     ylabel(ax, p_def{j, 2});
% 
%     set_nice_lim(ax, 'y', ydat, 6);
% 
%     legend(ax, b, labels, 'Location', 'best');
% 
%     save_fig(fig, p_def{j, 1}, cfg_plot);
% 
% end
% 
% 
% %% ================================================================
% %  FIGURE S1a-c, S2a-c
% %  MAPPA DEI POOL: VISIBILITA' x HARVESTING x (ALLOCAZIONE | DoD)
% %
% %  X     = frazione di tempo in cui i satelliti del pool sono visibili
% %  Y     = harvesting medio del pool [W]
% %  Colore= S1: VM per satellite visibile (allocazione condizionata)
% %          S2: DoD medio dei satelliti visibili
% %  Marker= shell (cerchio / quadrato), etichetta = id del pool
% %
% %  Una figura per schema (a = MPC, b = greedy, c = RR). Scala colore e
% %  assi sono identici fra i tre schemi: le figure sono confrontabili.
% %% ================================================================
% 
% if isempty(harv_sat)
% 
%     fprintf('Figure S1/S2 omesse (harvesting non disponibile).\n');
% 
% else
% 
%     harv_pool = nan(P, 1);
%     for p = 1:P
%         harv_pool(p) = mean(harv_sat(pool == pool_ids(p)));
%     end
% 
%     x_pool = PPs(1).visfrac(:);
% 
%     s_def = { ...
%         'S1', 'n_vis',   'VM per satellite visibile'; ...
%         'S2', 'dod_vis', 'DoD medio (satelliti visibili)'};
% 
%     mk_shell = {'o', 's', '^', 'd'};
%     suffix   = {'a', 'b', 'c'};
%     ord_s    = [3 2 1];
% 
%     for j = 1:2
% 
%         fld = s_def{j, 2};
% 
%         Call = [PPs(1).(fld); PPs(2).(fld); PPs(3).(fld)];
%         Call = Call(isfinite(Call));
% 
%         if isempty(Call)
%             fprintf('Figure %s omesse (dato non disponibile).\n', s_def{j, 1});
%             continue;
%         end
% 
%         % scala colore condivisa fra i tre schemi
%         cstep = nice_step((max(Call) - min(Call)) / 5);
%         clo   = floor(min(Call) / cstep + 1e-9) * cstep;
%         chi   = ceil(max(Call)  / cstep - 1e-9) * cstep;
%         if clo == chi, chi = clo + cstep; end
% 
%         for q = 1:3
% 
%             k = ord_s(q);
%             c = PPs(k).(fld)(:);
% 
%             [fig, ax] = new_fig(sprintf('Figure %s%s - %s - %s', ...
%                 s_def{j, 1}, suffix{q}, s_def{j, 3}, labels{k}));
% 
%             set_nice_lim(ax, 'x', x_pool, 6);
%             set_nice_lim(ax, 'y', harv_pool, 6);
% 
%             xl = xlim(ax);
% 
%             nsh = max(shell_pool);
%             hs  = gobjects(1, nsh);
% 
%             for sh = 1:nsh
% 
%                 ii = (shell_pool == sh) & isfinite(c);
% 
%                 scatter(ax, x_pool(ii), harv_pool(ii), 90, c(ii), ...
%                     mk_shell{sh}, 'filled', ...
%                     'MarkerEdgeColor', 'k', 'LineWidth', 0.8);
% 
%                 hs(sh) = plot(ax, nan, nan, mk_shell{sh}, ...
%                     'MarkerSize', 8, 'MarkerFaceColor', [0.75 0.75 0.75], ...
%                     'MarkerEdgeColor', 'k', 'LineWidth', 0.8);
% 
%             end
% 
%             % etichetta: id del pool, a destra del marker
%             dx = 0.018 * diff(xl);
% 
%             for p = 1:P
% 
%                 if ~isfinite(c(p))
%                     continue;
%                 end
% 
%                 text(ax, x_pool(p) + dx, harv_pool(p), ...
%                     num2str(pool_ids(p)), ...
%                     'FontSize', cfg_plot.font_size - 1, ...
%                     'HorizontalAlignment', 'left', ...
%                     'VerticalAlignment', 'middle');
% 
%             end
% 
%             colormap(ax, parula);
%             caxis(ax, [clo chi]);
% 
%             cb = colorbar(ax);
%             cb.Label.String = s_def{j, 3};
%             cb.Ticks = clo:cstep:chi;
% 
%             xlabel(ax, 'Frazione di tempo in visibilita''');
%             ylabel(ax, 'Harvesting medio del pool [W]');
% 
%             legend(ax, hs, arrayfun(@(v) sprintf('Shell %d', v), 1:nsh, ...
%                 'UniformOutput', false), 'Location', 'best');
% 
%             save_fig(fig, sprintf('%s%s_mappa_pool_%s_%s', s_def{j, 1}, ...
%                 suffix{q}, fld, schemes{k}), cfg_plot);
% 
%         end
% 
%     end
% 
% end
% 
% 
% %% ================================================================
% %  FIGURE R1
% %  RIEPILOGO NORMALIZZATO (1 = schema peggiore)
% %% ================================================================
% 
% V = [ ...
%     [Ms.std_mean]; ...
%     1 - [Ms.jain_mean]; ...
%     [Ms.boot]; ...
%     [Ms.near_min]; ...
%     [Ms.underflow]];
% 
% lbl_R1 = {'std(DoD)', '1 - Jain', 'Boot', 'Slot < E_{crit}', 'E sotto E_{min}'};
% 
% keep = any(isfinite(V), 2) & max(V, [], 2, 'omitnan') > 0;
% 
% V  = V(keep, :);
% Vn = V ./ max(V, [], 2, 'omitnan');
% 
% [fig, ax] = new_fig('Figure R1 - riepilogo normalizzato');
% 
% b = bar(ax, Vn, 'grouped');
% 
% for k = 1:3
%     b(k).FaceColor = col3(k, :);
% end
% 
% xticks(ax, 1:nnz(keep));
% xticklabels(ax, lbl_R1(keep));
% 
% ylabel(ax, 'Valore normalizzato (1 = peggiore)');
% 
% ylim(ax, [0 1]);
% yticks(ax, 0:0.2:1);
% 
% legend(ax, b, labels, 'Location', 'northeast');
% 
% save_fig(fig, 'R1_riepilogo_normalizzato', cfg_plot);
% 
% 
% %% ================================================================
% %  TABELLE
% %% ================================================================
% 
% rows = { ...
%     'std(DoD) medio $\downarrow$',              [Ms.std_mean],  4, 'min'; ...
%     'Indice di Jain $\uparrow$',                [Ms.jain_mean], 4, 'max'; ...
%     'Boot (transizioni $r$) $\downarrow$',      [Ms.boot],      0, 'min'; ...
%     sprintf('Slot $< \\SI{%g}{\\Wh}$ $\\downarrow$', thr), [Ms.near_min],  0, 'min'; ...
%     'DoD di caso peggiore $\downarrow$',        [Ms.dod_max],   4, 'min'; ...
%     'Energia sprecata [\si{\Wh}] $\downarrow$', [Ms.waste],     0, 'min'};
% 
% fid = fopen(fullfile(cfg_plot.out_dir, 'tab_confronto_completo.tex'), 'w');
% 
% fprintf(fid, '%s\n', '\begin{tabular}{lccc}', '\toprule', ...
%     sprintf(' Metrica & Round-robin & Greedy ($H_p{=}1$) & MPC ($H_p{=}%d$) \\\\', Hp_mpc), ...
%     '\midrule');
% 
% for i = 1:size(rows, 1)
% 
%     v   = rows{i, 2};
%     dec = rows{i, 3};
%     vv  = v(~isnan(v));
% 
%     if isempty(vv)
%         continue;
%     end
% 
%     if strcmp(rows{i, 4}, 'min')
%         bi = find(v == min(vv));
%     else
%         bi = find(v == max(vv));
%     end
% 
%     if numel(bi) == numel(vv)
%         bi = [];            % pari merito: nessun grassetto
%     end
% 
%     cells = cell(1, 3);
% 
%     for k = 1:3
%         cells{k} = fmtv(v(k), dec);
%         if any(bi == k)
%             cells{k} = ['\textbf{' cells{k} '}'];
%         end
%     end
% 
%     fprintf(fid, '%s\n', [rows{i, 1} ' & ' strjoin(cells, ' & ') ' \\']);
% 
% end
% 
% fprintf(fid, '%s\n', '\bottomrule', '\end{tabular}');
% fclose(fid);
% 
% Tb = table( ...
%     labels', ...
%     [Ms.std_mean]', [Ms.std_all]', [Ms.jain_mean]', [Ms.boot]', ...
%     [Ms.near_min]', [Ms.dod_max]', [Ms.underflow]', [Ms.waste]', ...
%     [Ms.unmet]', [Ms.efc]', ...
%     'VariableNames', { ...
%     'Schema', 'std_DoD_vis', 'std_DoD_glob', 'Jain', 'boot', ...
%     'slot_sotto_soglia', 'DoD_max', 'underflow_Wh', 'waste_Wh', ...
%     'slot_unmet', 'cicli_eq'});
% 
% disp(Tb);
% 
% writetable(Tb, fullfile(cfg_plot.out_dir, 'tab_tre_vie.csv'));
% 
% save(fullfile(cfg_plot.out_dir, 'risultati_tre_vie.mat'), ...
%     'Ms', 'PPs', 'cfg_plot', 'red_ea', 'red_pred', 'red_tot', ...
%     'red_glob', 'persist');
% 
% fprintf('\nFigure salvate in "%s".\n', cfg_plot.out_dir);
% fprintf('Analisi a tre vie completata.\n');
% 
% 
% %% ================================================================
% %  FUNZIONI LOCALI
% %% ================================================================
% 
% 
% function S = pick_scheme(out, cands)
% 
% for i = 1:numel(cands)
%     if isfield(out, cands{i})
%         S = out.(cands{i});
%         return;
%     end
% end
% 
% error('Schema non trovato in out. Campi disponibili: %s', ...
%     strjoin(fieldnames(out)', ', '));
% 
% end
% 
% 
% %% ================================================================
% 
% function x = opt_series(S, cands, T)
% 
% x = [];
% 
% for i = 1:numel(cands)
%     if isfield(S, cands{i})
%         v = double(S.(cands{i}));
%         if min(size(v)) > 1
%             v = sum(v, 1);
%         end
%         v = v(:)';
%         if numel(v) >= T
%             x = v(1:T);
%         end
%         return;
%     end
% end
% 
% end
% 
% 
% %% ================================================================
% 
% function X = opt_matrix(S, cands, N, T)
% 
% X = [];
% 
% for i = 1:numel(cands)
%     if isfield(S, cands{i})
%         v = double(S.(cands{i}));
%         if size(v, 1) ~= N && size(v, 2) == N
%             v = v.';
%         end
%         if size(v, 1) == N && size(v, 2) >= T
%             X = v(:, 1:T);
%         end
%         return;
%     end
% end
% 
% end
% 
% 
% %% ================================================================
% 
% function m = scheme_metrics(r, mask, E_min1, E_max1, T, idx_dec, thr_factor)
% 
% % Stesse definizioni di qual_metrics (plot_Hp_sweep), ma calcolate su
% % TUTTI gli slot per le serie temporali; le medie usano solo il regime.
% %
% %   DoD_log(:, s+1) = stato a fine slot s     (s = 1..T)
% %   V_pool(:, s)    = visibilita' nello slot s
% 
% Dall = r.DoD(:, 2:T+1);
% Eall = r.E(:,   2:T+1);
% 
% thr = thr_factor * E_min1;
% 
% m.nvis      = sum(mask, 1);
% m.std_all_t = std(Dall, 0, 1);
% 
% m.std_vis_t = nan(1, T);
% m.jain_t    = nan(1, T);
% m.minE_t    = nan(1, T);
% m.nlow_t    = zeros(1, T);
% 
% for s = 1:T
% 
%     iv = find(mask(:, s));
%     nv = numel(iv);
% 
%     if nv >= 2
%         m.std_vis_t(s) = std(Dall(iv, s));
%     end
% 
%     if nv >= 1
% 
%         ef  = 1 - Dall(iv, s);
%         den = nv * sum(ef.^2);
% 
%         if den > 0
%             m.jain_t(s) = sum(ef)^2 / den;
%         end
% 
%         m.minE_t(s) = min(Eall(iv, s));
%         m.nlow_t(s) = nnz(Eall(iv, s) < thr);
% 
%     end
% 
% end
% 
% if ~isempty(r.r)
%     m.boot_t = [0, sum(max(0, diff(r.r(:, 1:T), 1, 2)), 1)];
% else
%     m.boot_t = nan(1, T);
% end
% 
% Dm = Dall;
% Dm(~mask) = NaN;
% 
% m.std_mean  = mean(m.std_vis_t(idx_dec), 'omitnan');
% m.std_all   = mean(m.std_all_t(idx_dec), 'omitnan');
% m.jain_mean = mean(m.jain_t(idx_dec),    'omitnan');
% m.dod_max   = max(Dm(:, idx_dec), [], 'all', 'omitnan');
% m.near_min  = sum(m.nlow_t(idx_dec));
% m.boot      = sum(m.boot_t(idx_dec(2:end)));
% m.underflow = sum(r.uf(idx_dec));
% 
% if isempty(r.waste), m.waste = NaN; else, m.waste = sum(r.waste(idx_dec)); end
% if isempty(r.unmet), m.unmet = NaN; else, m.unmet = nnz(r.unmet(idx_dec) > 1e-9); end
% 
% dis = max(-diff(r.E(:, idx_dec(1):T+1), 1, 2), 0);
% 
% m.efc_sat = sum(dis, 2) / E_max1;
% m.efc     = mean(m.efc_sat);
% 
% end
% 
% 
% %% ================================================================
% 
% function pp = pool_metrics(r, m, mask, pool, pool_ids, idx_dec, nmax)
% 
% P = numel(pool_ids);
% 
% pp.dod = nan(P, 1);   pp.dod_std = nan(P, 1);
% pp.efc = nan(P, 1);   pp.visfrac = nan(P, 1);
% pp.n   = nan(P, 1);   pp.util    = nan(P, 1);
% pp.dod_vis = nan(P, 1);   pp.n_vis = nan(P, 1);
% 
% Dreg = r.DoD(:, idx_dec + 1);
% 
% for p = 1:P
% 
%     idx = (pool == pool_ids(p));
% 
%     x = Dreg(idx, :);
% 
%     pp.dod(p)     = mean(x(:));
%     pp.dod_std(p) = std(x(:));
%     pp.efc(p)     = mean(m.efc_sat(idx));
% 
%     v = mask(idx, idx_dec);
% 
%     pp.visfrac(p) = mean(v(:));
% 
%     if any(v(:))
%         pp.dod_vis(p) = mean(x(v));
%     end
% 
%     if ~isempty(r.n)
% 
%         nn = r.n(idx, idx_dec);
% 
%         pp.n(p) = mean(nn(:));
% 
%         if any(v(:))
%             pp.n_vis(p) = mean(nn(v));
%         end
% 
%         if ~isempty(nmax)
% 
%             if numel(nmax) == numel(pool)
%                 nm = nmax(idx);
%                 u  = nn ./ nm;
%             elseif isscalar(nmax)
%                 u = nn ./ nmax;
%             else
%                 u = [];
%             end
% 
%             if ~isempty(u)
%                 pp.util(p) = 100 * mean(u(:));
%             end
% 
%         end
% 
%     end
% 
% end
% 
% end
% 
% 
% %% ================================================================
% 
% function [x, y] = ecdfm(v)
% 
% v = sort(v(isfinite(v)));
% 
% x = v(:);
% y = (1:numel(v))' / numel(v);
% 
% end
% 
% 
% %% ================================================================
% 
% function print_row(name, v, dec)
% 
% fprintf('%-28s', name);
% 
% for k = 1:numel(v)
% 
%     if isnan(v(k))
%         fprintf('%15s', '---');
%     else
%         fprintf(['%15.' num2str(dec) 'f'], v(k));
%     end
% 
% end
% 
% fprintf('\n');
% 
% end
% 
% 
% %% ================================================================
% 
% function s = fmtv(x, dec)
% 
% if isnan(x)
%     s = '---';
% elseif dec == 0
%     s = sprintf('%d', round(x));
% else
%     s = strrep(sprintf(['%.' num2str(dec) 'f'], x), '.', ',');
% end
% 
% end
% 
% 
% %% ================================================================
% 
% function s = tern(c, a, b)
% 
% if c
%     s = a;
% else
%     s = b;
% end
% 
% end
% 
% 
% %% ================================================================
% %  NEW FIGURE
% %% ================================================================
% 
% function [fig, ax] = new_fig(name)
% 
% persistent n
% 
% if isempty(n)
%     n = 0;
% end
% 
% n = mod(n, 10) + 1;
% 
% fig = figure( ...
%     'Color', 'w', ...
%     'Position', [150 + 30*n, 100 + 20*n, 760, 520], ...
%     'Name', name, ...
%     'NumberTitle', 'off');
% 
% ax = axes(fig);
% 
% hold(ax, 'on');
% grid(ax, 'on');
% box(ax, 'on');
% 
% end
% 
% 
% %% ================================================================
% %  NICE LINEAR AXIS (x oppure y)
% %% ================================================================
% 
% function set_nice_lim(ax, which, v, n_intervals)
% 
% % Stesso criterio di set_nice_ylim in plot_Hp_sweep:
% %   - dati contenuti nell'asse;
% %   - passo "nice", limiti multipli del passo;
% %   - primo e ultimo tick coincidono con i bordi del box.
% 
% if nargin < 4
%     n_intervals = 6;
% end
% 
% v = double(v(:));
% v = v(isfinite(v));
% 
% if isempty(v)
%     return;
% end
% 
% vmin = min(v);
% vmax = max(v);
% 
% if vmin == vmax
% 
%     if vmin == 0
% 
%         lo = -1;
%         hi = 1;
%         step = 1;
% 
%     else
% 
%         step = nice_step(abs(vmin) / n_intervals);
% 
%         lo = floor(vmin / step + 1e-9) * step;
%         hi = ceil(vmax / step - 1e-9) * step;
% 
%         if lo == hi
%             lo = lo - step;
%             hi = hi + step;
%         end
% 
%     end
% 
% else
% 
%     step = nice_step((vmax - vmin) / n_intervals);
% 
%     lo = floor(vmin / step + 1e-9) * step;
%     hi = ceil(vmax / step - 1e-9) * step;
% 
% end
% 
% lo = clean_number(lo, step);
% hi = clean_number(hi, step);
% 
% ticks = lo:step:hi;
% ticks(end) = hi;
% 
% switch which
% 
%     case 'y'
%         ylim(ax, [lo hi]);
%         yticks(ax, ticks);
% 
%     case 'x'
%         xlim(ax, [lo hi]);
%         xticks(ax, ticks);
% 
% end
% 
% end
% 
% 
% %% ================================================================
% %  NICE STEP
% %% ================================================================
% 
% function step = nice_step(raw_step)
% 
% if raw_step <= 0 || ~isfinite(raw_step)
%     step = 1;
%     return;
% end
% 
% p = 10^floor(log10(raw_step));
% r = raw_step / p;
% 
% if r <= 1
%     m = 1;
% elseif r <= 2
%     m = 2;
% elseif r <= 2.5
%     m = 2.5;
% elseif r <= 5
%     m = 5;
% else
%     m = 10;
% end
% 
% step = m * p;
% 
% end
% 
% 
% %% ================================================================
% %  CLEAN NUMBER
% %% ================================================================
% 
% function x = clean_number(x, step)
% 
% if step == 0
%     return;
% end
% 
% x = round(x / step) * step;
% 
% end
% 
% 
% %% ================================================================
% %  SAVE FIGURE
% %% ================================================================
% 
% function save_fig(fig, base, cfg_plot)
% 
% set( ...
%     findall(fig, '-property', 'FontName'), ...
%     'FontName', ...
%     cfg_plot.font);
% 
% exportgraphics( ...
%     fig, ...
%     fullfile(cfg_plot.out_dir, [base '.png']), ...
%     'Resolution', ...
%     cfg_plot.png_dpi);
% 
% if cfg_plot.save_pdf
% 
%     exportgraphics( ...
%         fig, ...
%         fullfile(cfg_plot.out_dir, [base '.pdf']), ...
%         'ContentType', ...
%         'vector');
% 
% end
% 
% end
% 
% 
% 
% 
% 
% 
% 
% 
% 
% % %% ================================================================
% % %  ANALISI_TRE_VIE - confronto Round-robin / Greedy / MPC
% % %
% % %  Stile coerente con plot_Hp_sweep: Times New Roman 11, nessun titolo,
% % %  figure singole, assi "nice", salvataggio PNG + PDF vettoriale.
% % %
% % %  Figure (tutte singole):
% % %
% % %  FIGURE C1-C9   Analisi temporale
% % %     C1  std(DoD) globale (80 satelliti)
% % %     C2  std(DoD) visible-only
% % %     C3  Indice di Jain
% % %     C4  Energia minima tra i satelliti visibili
% % %     C5  Satelliti visibili sotto soglia critica (cumulato)
% % %     C6  Boot cumulati
% % %     C7  Energia sotto E_min cumulata
% % %     C8  Energia sprecata cumulata        (se il campo esiste)
% % %     C9  Satelliti visibili per slot
% % %
% % %  FIGURE H1-H3   Heatmap del DoD per satellite (una per schema)
% % %  FIGURE D1-D3   ECDF: DoD visibili, energia visibili, std(DoD) per slot
% % %  FIGURE P1-P5   Diagnostica per pool orbitale
% % %  FIGURE S1-S2   Harvesting medio del pool vs allocazione / DoD
% % %  FIGURE R1      Riepilogo normalizzato a regime
% % %
% % %  CRITERIO ASSI: identico a plot_Hp_sweep (estremi contenuti, limiti
% % %  arrotondati, passo uniforme, primo/ultimo tick = bordi del box).
% % %% ================================================================
% % 
% % clear;
% % clc;
% % close all;
% % 
% % 
% % %% ================================================================
% % %  CONFIGURAZIONE
% % %% ================================================================
% % 
% % cfg_plot = struct();
% % 
% % cfg_plot.mat_file    = 'Hp_20_TL60.mat';
% % cfg_plot.out_dir     = 'figs_tre_vie';
% % 
% % cfg_plot.T_warmup    = 30;      % come plot_Hp_sweep
% % cfg_plot.thr_factor  = 1.4;     % come plot_Hp_sweep: soglia = thr_factor * E_min
% % cfg_plot.rr_boot     = false;   % RR non ha concetto di residenza
% % cfg_plot.smooth_win  = 1;       % media mobile sulle curve temporali (1 = off)
% % cfg_plot.n_pool      = 16;      % usato solo se env_slim non contiene il pool
% % 
% % cfg_plot.font        = 'Times New Roman';
% % cfg_plot.font_size   = 11;
% % 
% % cfg_plot.save_pdf    = true;
% % cfg_plot.png_dpi     = 300;
% % 
% % % Schemi, nell'ordine delle colonne di tabella
% % schemes = {'rr', 'greedy', 'mpc'};
% % 
% % names.rr     = {'rr', 'RR', 'roundrobin', 'round_robin'};
% % names.greedy = {'greedy', 'Greedy', 'gr'};
% % names.mpc    = {'mpc', 'MPC'};
% % 
% % % Campi opzionali (se assenti la figura/metrica relativa viene saltata)
% % cand.waste = {'waste_log', 'wasted_log', 'overflow_log', 'spill_log', 'sat_log'};
% % cand.unmet = {'unmet_log', 'deficit_log', 'unserved_log'};
% % cand.n     = {'n_log', 'alloc_log', 'nalloc_log'};
% % cand.nmax  = {'n_max', 'nmax', 'n_max_s'};
% % 
% % %% ================================================================
% % %  IMPOSTAZIONI GRAFICHE
% % %% ================================================================
% % 
% % FN = cfg_plot.font;
% % 
% % set(groot, ...
% %     'defaultAxesFontName',     FN, ...
% %     'defaultTextFontName',     FN, ...
% %     'defaultLegendFontName',   FN, ...
% %     'defaultColorbarFontName', FN, ...
% %     'defaultAxesFontSize',     cfg_plot.font_size, ...
% %     'defaultLegendFontSize',   cfg_plot.font_size - 1);
% % 
% % if ~isfolder(cfg_plot.out_dir)
% %     mkdir(cfg_plot.out_dir);
% % end
% % 
% % % Colori: RR rosso, greedy verde, MPC blu (toni smorzati come nello sweep)
% % col3 = [0.75 0.30 0.30;
% %         0.30 0.58 0.38;
% %         0.20 0.40 0.70];
% % 
% % Hp_mpc = [];   % valorizzato dopo il caricamento
% % 
% % 
% % %% ================================================================
% % %  1. CARICAMENTO
% % %% ================================================================
% % 
% % Z = load(cfg_plot.mat_file, 'cfg', 'out', 'env_slim');
% % 
% % V_pool = Z.env_slim.V_pool;
% % H_pool = Z.env_slim.H_profile_pool;
% % E_min1 = Z.env_slim.E_min(1);
% % 
% % if isfield(Z.env_slim, 'E_max')
% %     E_max1 = Z.env_slim.E_max(1);
% % elseif isfield(Z.cfg, 'E_max')
% %     E_max1 = Z.cfg.E_max(1);
% % else
% %     E_max1 = 200;
% %     warning('E_max non trovato: assumo %g Wh.', E_max1);
% % end
% % 
% % N      = size(V_pool, 1);
% % T_sim  = Z.cfg.T_sim;
% % Hp_mpc = Z.cfg.Hp;
% % 
% % labels = {'Round-robin', 'Greedy (H_p = 1)', sprintf('MPC (H_p = %d)', Hp_mpc)};
% % 
% % fprintf('File %s: N = %d satelliti, T_sim = %d, Hp(MPC) = %d\n', ...
% %     cfg_plot.mat_file, N, T_sim, Hp_mpc);
% % 
% % 
% % %% ================================================================
% % %  2. FINESTRA COMUNE E POOL
% % %% ================================================================
% % 
% % if isfield(Z.out.mpc, 't_stop')
% %     T_eff = min(T_sim, double(Z.out.mpc.t_stop));
% % else
% %     T_eff = T_sim;
% % end
% % 
% % idx_all = 1:T_eff;
% % idx_dec = (cfg_plot.T_warmup + 1):T_eff;
% % 
% % if numel(idx_dec) < 10
% %     error('Finestra a regime troppo corta (T_eff = %d).', T_eff);
% % end
% % 
% % regmask = false(1, T_eff);
% % regmask(idx_dec) = true;
% % 
% % mask = logical(V_pool(:, idx_all));
% % 
% % pool = [];
% % for f = {'pool_id', 'pool', 'plane_id', 'plane'}
% %     if isfield(Z.env_slim, f{1}) && numel(Z.env_slim.(f{1})) == N
% %         pool = double(Z.env_slim.(f{1})(:));
% %         break;
% %     end
% % end
% % 
% % if isempty(pool)
% %     pool = ceil((1:N)' / (N / cfg_plot.n_pool));
% %     warning('Pool non trovato in env_slim: assumo satelliti ordinati per piano.');
% % end
% % 
% % if min(pool) == 0
% %     pool = pool + 1;
% % end
% % 
% % pool_ids = unique(pool);
% % P = numel(pool_ids);
% % 
% % nmax = [];
% % for f = cand.nmax
% %     if isfield(Z.env_slim, f{1})
% %         nmax = double(Z.env_slim.(f{1})(:));
% %         break;
% %     end
% % end
% % 
% % Hh = double(H_pool);
% % if size(Hh, 1) ~= N && size(Hh, 2) == N
% %     Hh = Hh.';
% % end
% % harv_sat = [];
% % if size(Hh, 1) == N && size(Hh, 2) >= T_eff
% %     harv_sat = mean(Hh(:, idx_dec), 2);
% % end
% % 
% % 
% % %% ================================================================
% % %  3. METRICHE PER SCHEMA
% % %% ================================================================
% % 
% % R  = cell(1, 3);
% % M  = cell(1, 3);
% % PP = cell(1, 3);
% % 
% % for k = 1:3
% % 
% %     S = pick_scheme(Z.out, names.(schemes{k}));
% % 
% %     r_k.DoD = double(S.DoD_log);
% %     r_k.E   = double(S.E_log);
% %     r_k.r   = double(S.r_log);
% %     r_k.uf  = double(S.underflow_log(:))';
% %     r_k.waste = opt_series(S, cand.waste, T_eff);
% %     r_k.unmet = opt_series(S, cand.unmet, T_eff);
% %     r_k.n     = opt_matrix(S, cand.n, N, T_eff);
% % 
% %     if size(r_k.DoD, 2) < T_eff + 1 || size(r_k.E, 2) < T_eff + 1
% %         error('DoD_log/E_log di "%s" hanno meno di T_eff+1 colonne.', schemes{k});
% %     end
% % 
% %     R{k}  = r_k;
% %     M{k}  = scheme_metrics(r_k, mask, E_min1, E_max1, T_eff, idx_dec, ...
% %         cfg_plot.thr_factor);
% %     PP{k} = pool_metrics(r_k, M{k}, mask, pool, pool_ids, idx_dec, nmax);
% % 
% % end
% % 
% % Ms  = [M{:}];
% % PPs = [PP{:}];
% % 
% % red_ea   = 1 - Ms(2).std_mean / Ms(1).std_mean;
% % red_pred = 1 - Ms(3).std_mean / Ms(2).std_mean;
% % red_tot  = 1 - Ms(3).std_mean / Ms(1).std_mean;
% % red_glob = 1 - Ms(3).std_all  / Ms(1).std_all;
% % 
% % persist = mean( ...
% %     Ms(3).std_vis_t(idx_dec) < Ms(2).std_vis_t(idx_dec) & ...
% %     Ms(2).std_vis_t(idx_dec) < Ms(1).std_vis_t(idx_dec));
% % 
% % 
% % %% ================================================================
% % %  4. RIEPILOGO IN CONSOLE
% % %% ================================================================
% % 
% % fprintf('\n--- Riepilogo a regime (slot %d-%d, visible-only) ---\n', ...
% %     idx_dec(1), idx_dec(end));
% % fprintf('%-28s %14s %14s %14s\n', 'Metrica', labels{:});
% % 
% % print_row('std(DoD) medio',          [Ms.std_mean],  4);
% % print_row('std(DoD) globale',        [Ms.std_all],   4);
% % print_row('Indice di Jain',          [Ms.jain_mean], 4);
% % print_row('Boot (transizioni r)',    [Ms.boot],      0);
% % print_row('Slot sotto soglia',       [Ms.near_min],  0);
% % print_row('DoD di caso peggiore',    [Ms.dod_max],   4);
% % print_row('Energia sotto E_min [Wh]',[Ms.underflow], 1);
% % print_row('Energia sprecata [Wh]',   [Ms.waste],     0);
% % print_row('Slot con unmet',          [Ms.unmet],     0);
% % print_row('Cicli equivalenti',       [Ms.efc],       3);
% % 
% % fprintf(['\nRiduzione std(DoD): greedy vs RR %.1f%% | MPC vs greedy %.1f%% | ' ...
% %     'MPC vs RR %.1f%% | globale MPC vs RR %.1f%%\n'], ...
% %     100*red_ea, 100*red_pred, 100*red_tot, 100*red_glob);
% % fprintf('Ordinamento MPC < greedy < RR rispettato nel %.1f%% degli slot a regime\n', ...
% %     100*persist);
% % fprintf('Satelliti visibili per slot: media %.1f, min %d, max %d (riduzione variabili intere ~%.0f%%)\n', ...
% %     mean(Ms(3).nvis), min(Ms(3).nvis), max(Ms(3).nvis), ...
% %     100 * (1 - mean(Ms(3).nvis) / N));
% % 
% % fprintf('\n');
% % 
% % 
% % %% ================================================================
% % %  FIGURE C1-C9
% % %  ANALISI TEMPORALE
% % %% ================================================================
% % 
% % tt = 1:T_eff;
% % 
% % cum_mask = double(regmask);
% % 
% % boot_cum = zeros(3, T_eff);
% % uf_cum   = zeros(3, T_eff);
% % low_cum  = zeros(3, T_eff);
% % waste_cum = nan(3, T_eff);
% % 
% % for k = 1:3
% %     bt = Ms(k).boot_t;
% %     bt(1:cfg_plot.T_warmup + 1) = 0;
% %     boot_cum(k, :) = cumsum(bt);
% %     uf_cum(k, :)   = cumsum(R{k}.uf(1:T_eff) .* cum_mask);
% %     low_cum(k, :)  = cumsum(Ms(k).nlow_t .* cum_mask);
% %     if ~isempty(R{k}.waste)
% %         waste_cum(k, :) = cumsum(R{k}.waste .* cum_mask);
% %     end
% % end
% % 
% % if ~cfg_plot.rr_boot
% %     boot_cum(1, :) = NaN;
% % end
% % 
% % thr = cfg_plot.thr_factor * E_min1;
% % 
% % ts_def = { ...
% %     'C1_std_dod_globale', 'std(DoD) (80 satelliti)', ...
% %         vertcat(Ms.std_all_t), true, []; ...
% %     'C2_std_dod_visibili', 'std(DoD) tra i satelliti visibili', ...
% %         vertcat(Ms.std_vis_t), true, []; ...
% %     'C3_jain', 'Indice di Jain (visibili)', ...
% %         vertcat(Ms.jain_t), true, []; ...
% %     'C4_energia_minima_visibili', 'Energia minima tra i visibili [Wh]', ...
% %         vertcat(Ms.minE_t), true, thr; ...
% %     'C5_slot_sotto_soglia_cum', 'Satelliti visibili sotto soglia (cumulato)', ...
% %         low_cum, false, []; ...
% %     'C6_boot_cum', 'Boot cumulati', ...
% %         boot_cum, false, []; ...
% %     'C7_energia_sotto_Emin_cum', 'Energia sotto E_{min} cumulata [Wh]', ...
% %         uf_cum, false, []; ...
% %     'C8_energia_sprecata_cum', 'Energia sprecata cumulata [Wh]', ...
% %         waste_cum, false, []};
% % 
% % for j = 1:size(ts_def, 1)
% % 
% %     Y = ts_def{j, 3};
% % 
% %     if all(isnan(Y(:)))
% %         fprintf('Figura %s omessa (dato non disponibile).\n', ts_def{j, 1});
% %         continue;
% %     end
% % 
% %     [fig, ax] = new_fig(sprintf('Figure %s', ts_def{j, 1}));
% % 
% %     h = gobjects(1, 3);
% % 
% %     for k = 1:3
% % 
% %         y = Y(k, :);
% % 
% %         if all(isnan(y))
% %             continue;
% %         end
% % 
% %         if ts_def{j, 4} && cfg_plot.smooth_win > 1
% %             y = movmean(y, cfg_plot.smooth_win, 'omitnan');
% %         end
% % 
% %         h(k) = plot(ax, tt, y, '-', 'LineWidth', 1.5, 'Color', col3(k, :));
% % 
% %     end
% % 
% %     if ~isempty(ts_def{j, 5})
% %         yline(ax, ts_def{j, 5}, '--', 'Color', [0.45 0.45 0.45], ...
% %             'LineWidth', 1.1, 'HandleVisibility', 'off');
% %     end
% % 
% %     xline(ax, cfg_plot.T_warmup + 0.5, ':', 'Color', [0.35 0.35 0.35], ...
% %         'LineWidth', 1.1, 'HandleVisibility', 'off');
% % 
% %     xlabel(ax, 'Slot');
% %     ylabel(ax, ts_def{j, 2});
% % 
% %     ydat = Y(isfinite(Y));
% %     if ~isempty(ts_def{j, 5})
% %         ydat = [ydat(:); ts_def{j, 5}];
% %     end
% % 
% %     set_nice_lim(ax, 'y', ydat, 6);
% %     set_nice_lim(ax, 'x', [1 T_eff], 6);
% % 
% %     ok = isgraphics(h);
% %     legend(ax, h(ok), labels(ok), 'Location', 'best');
% % 
% %     save_fig(fig, ts_def{j, 1}, cfg_plot);
% % 
% % end
% % 
% % 
% % % ---- C9: satelliti visibili per slot (identico per i tre schemi)
% % 
% % [fig, ax] = new_fig('Figure C9_satelliti_visibili');
% % 
% % plot(ax, tt, Ms(3).nvis, '-', 'LineWidth', 1.5, 'Color', col3(3, :));
% % 
% % xline(ax, cfg_plot.T_warmup + 0.5, ':', 'Color', [0.35 0.35 0.35], ...
% %     'LineWidth', 1.1, 'HandleVisibility', 'off');
% % 
% % xlabel(ax, 'Slot');
% % ylabel(ax, 'Satelliti visibili');
% % 
% % set_nice_lim(ax, 'y', Ms(3).nvis, 6);
% % set_nice_lim(ax, 'x', [1 T_eff], 6);
% % 
% % save_fig(fig, 'C9_satelliti_visibili', cfg_plot);
% % 
% % 
% % %% ================================================================
% % %  FIGURE H1-H3
% % %  HEATMAP DoD PER SATELLITE (ordinati per pool)
% % %
% % %  Colori pieni = satellite visibile, sfumato = non visibile.
% % %% ================================================================
% % 
% % [~, ord] = sort(pool);
% % 
% % cnt = accumarray(findgroups(pool(ord)), 1);
% % 
% % for k = [3 2 1]
% % 
% %     [fig, ax] = new_fig(sprintf('Figure H%d - heatmap DoD - %s', 4 - k, labels{k}));
% % 
% %     grid(ax, 'off');
% % 
% %     Dk = R{k}.DoD(:, 2:T_eff + 1);
% % 
% %     imagesc(ax, 1:T_eff, 1:N, Dk(ord, :), ...
% %         'AlphaData', 0.30 + 0.70 * double(mask(ord, :)));
% % 
% %     caxis(ax, [0, 1 - E_min1 / E_max1]);
% %     colormap(ax, parula);
% % 
% %     set(ax, 'YDir', 'normal');
% % 
% %     yline(ax, cumsum(cnt(1:end-1)) + 0.5, '-', 'Color', [1 1 1], ...
% %         'LineWidth', 0.5, 'HandleVisibility', 'off');
% % 
% %     xline(ax, cfg_plot.T_warmup + 0.5, ':', 'Color', [1 1 1], ...
% %         'LineWidth', 1.1, 'HandleVisibility', 'off');
% % 
% %     set(ax, 'YTick', cumsum(cnt) - cnt/2, 'YTickLabel', pool_ids, ...
% %         'Layer', 'top');
% % 
% %     xlim(ax, [0.5 T_eff + 0.5]);
% %     ylim(ax, [0.5 N + 0.5]);
% % 
% %     xlabel(ax, 'Slot');
% %     ylabel(ax, 'Pool');
% % 
% %     cb = colorbar(ax);
% %     cb.Label.String = 'DoD';
% % 
% %     save_fig(fig, sprintf('H%d_heatmap_dod_%s', 4 - k, schemes{k}), cfg_plot);
% % 
% % end
% % 
% % 
% % %% ================================================================
% % %  FIGURE D1-D3
% % %  DISTRIBUZIONI (ECDF) A REGIME
% % %% ================================================================
% % 
% % mreg = mask(:, idx_dec);
% % 
% % d_def = { ...
% %     'D1_ecdf_dod_visibili',    'DoD (satelliti visibili)'; ...
% %     'D2_ecdf_energia_visibili','Energia dei satelliti visibili [Wh]'; ...
% %     'D3_ecdf_std_dod_slot',    'std(DoD) per slot'};
% % 
% % for j = 1:3
% % 
% %     [fig, ax] = new_fig(sprintf('Figure %s', d_def{j, 1}));
% % 
% %     h = gobjects(1, 3);
% %     allx = [];
% % 
% %     for k = 1:3
% % 
% %         switch j
% %             case 1
% %                 v = R{k}.DoD(:, idx_dec + 1);
% %                 v = v(mreg);
% %             case 2
% %                 v = R{k}.E(:, idx_dec + 1);
% %                 v = v(mreg);
% %             case 3
% %                 v = Ms(k).std_vis_t(idx_dec);
% %         end
% % 
% %         [x, y] = ecdfm(v);
% % 
% %         h(k) = plot(ax, x, y, '-', 'LineWidth', 1.5, 'Color', col3(k, :));
% % 
% %         allx = [allx; x(:)]; %#ok<AGROW>
% % 
% %     end
% % 
% %     if j == 2
% %         xline(ax, thr, '--', 'Color', [0.45 0.45 0.45], ...
% %             'LineWidth', 1.1, 'HandleVisibility', 'off');
% %         allx = [allx; thr];
% %     end
% % 
% %     xlabel(ax, d_def{j, 2});
% %     ylabel(ax, 'F(x)');
% % 
% %     set_nice_lim(ax, 'x', allx, 6);
% %     ylim(ax, [0 1]);
% %     yticks(ax, 0:0.2:1);
% % 
% %     legend(ax, h, labels, 'Location', 'southeast');
% % 
% %     save_fig(fig, d_def{j, 1}, cfg_plot);
% % 
% % end
% % 
% % 
% % %% ================================================================
% % %  FIGURE P1-P5
% % %  DIAGNOSTICA PER POOL ORBITALE
% % %% ================================================================
% % 
% % p_def = { ...
% %     'P1_dod_medio_per_pool',      'DoD medio',                 'dod';
% %     'P2_cicli_equivalenti_pool',  'Cicli equivalenti pieni',   'efc';
% %     'P3_frazione_visibilita_pool','Frazione di visibilita''', 'visfrac';
% %     'P4_allocazione_media_pool',  'Allocazione media di VM',   'n';
% %     'P5_utilizzo_pool',           'Utilizzo medio [%]',        'util'};
% % 
% % for j = 1:size(p_def, 1)
% % 
% %     fld = p_def{j, 3};
% % 
% %     Y = nan(P, 3);
% %     for k = 1:3
% %         Y(:, k) = PPs(k).(fld)(:);
% %     end
% % 
% %     if all(isnan(Y(:)))
% %         fprintf('Figura %s omessa (dato non disponibile).\n', p_def{j, 1});
% %         continue;
% %     end
% % 
% %     [fig, ax] = new_fig(sprintf('Figure %s', p_def{j, 1}));
% % 
% %     b = bar(ax, 1:P, Y, 'grouped');
% % 
% %     for k = 1:3
% %         b(k).FaceColor = col3(k, :);
% %     end
% % 
% %     ydat = [Y(:); 0];
% % 
% %     if strcmp(fld, 'dod')
% % 
% %         drawnow;
% % 
% %         for k = 1:3
% %             errorbar(ax, b(k).XEndPoints, b(k).YData, PPs(k).dod_std(:)', ...
% %                 'k.', 'LineWidth', 0.8, 'HandleVisibility', 'off');
% %         end
% % 
% %         Sd = [PPs(1).dod_std(:), PPs(2).dod_std(:), PPs(3).dod_std(:)];
% % 
% %         ydat = [ydat; reshape(Y + Sd, [], 1); reshape(Y - Sd, [], 1)];
% % 
% %     end
% % 
% %     xlim(ax, [0.3, P + 0.7]);
% %     xticks(ax, 1:P);
% %     xticklabels(ax, arrayfun(@num2str, pool_ids', 'UniformOutput', false));
% % 
% %     xlabel(ax, 'Pool');
% %     ylabel(ax, p_def{j, 2});
% % 
% %     set_nice_lim(ax, 'y', ydat, 6);
% % 
% %     legend(ax, b, labels, 'Location', 'best');
% % 
% %     save_fig(fig, p_def{j, 1}, cfg_plot);
% % 
% % end
% % 
% % 
% % %% ================================================================
% % %  FIGURE S1-S2
% % %  HARVESTING MEDIO DEL POOL vs ALLOCAZIONE / DoD
% % %% ================================================================
% % 
% % if ~isempty(harv_sat)
% % 
% %     harv_pool = nan(P, 1);
% % 
% %     for p = 1:P
% %         harv_pool(p) = mean(harv_sat(pool == pool_ids(p)));
% %     end
% % 
% %     s_def = { ...
% %         'S1_harvesting_vs_allocazione', 'Allocazione media di VM', 'n'; ...
% %         'S2_harvesting_vs_dod',         'DoD medio',               'dod'};
% % 
% %     for j = 1:2
% % 
% %         fld = s_def{j, 3};
% % 
% %         if strcmp(fld, 'n') && all(isnan(PPs(3).n))
% %             fprintf('Figura %s omessa (allocazione non disponibile).\n', s_def{j, 1});
% %             continue;
% %         end
% % 
% %         [fig, ax] = new_fig(sprintf('Figure %s', s_def{j, 1}));
% % 
% %         h = gobjects(1, 3);
% %         lg = cell(1, 3);
% %         yall = [];
% % 
% %         for k = 1:3
% % 
% %             y = PPs(k).(fld)(:);
% %             x = harv_pool;
% %             ok = isfinite(x) & isfinite(y);
% % 
% %             if nnz(ok) < 3
% %                 continue;
% %             end
% % 
% %             c = corrcoef(x(ok), y(ok));
% % 
% %             h(k) = scatter(ax, x(ok), y(ok), 45, col3(k, :), 'filled', ...
% %                 'MarkerEdgeColor', 'k', 'LineWidth', 0.6);
% % 
% %             lg{k} = sprintf('%s (r = %.2f)', labels{k}, c(1, 2));
% % 
% %             yall = [yall; y(ok)]; %#ok<AGROW>
% % 
% %         end
% % 
% %         xlabel(ax, 'Harvesting medio del pool [W]');
% %         ylabel(ax, s_def{j, 2});
% % 
% %         set_nice_lim(ax, 'x', harv_pool, 6);
% %         set_nice_lim(ax, 'y', yall, 6);
% % 
% %         ok = isgraphics(h);
% %         legend(ax, h(ok), lg(ok), 'Location', 'best');
% % 
% %         save_fig(fig, s_def{j, 1}, cfg_plot);
% % 
% %     end
% % 
% % end
% % 
% % 
% % %% ================================================================
% % %  FIGURE R1
% % %  RIEPILOGO NORMALIZZATO (1 = schema peggiore)
% % %% ================================================================
% % 
% % V = [ ...
% %     [Ms.std_mean]; ...
% %     1 - [Ms.jain_mean]; ...
% %     [Ms.boot]; ...
% %     [Ms.near_min]; ...
% %     [Ms.underflow]];
% % 
% % lbl_R1 = {'std(DoD)', '1 - Jain', 'Boot', 'Slot < E_{crit}', 'E sotto E_{min}'};
% % 
% % keep = any(isfinite(V), 2) & max(V, [], 2, 'omitnan') > 0;
% % 
% % V  = V(keep, :);
% % Vn = V ./ max(V, [], 2, 'omitnan');
% % 
% % [fig, ax] = new_fig('Figure R1 - riepilogo normalizzato');
% % 
% % b = bar(ax, Vn, 'grouped');
% % 
% % for k = 1:3
% %     b(k).FaceColor = col3(k, :);
% % end
% % 
% % xticks(ax, 1:nnz(keep));
% % xticklabels(ax, lbl_R1(keep));
% % 
% % ylabel(ax, 'Valore normalizzato (1 = peggiore)');
% % 
% % ylim(ax, [0 1]);
% % yticks(ax, 0:0.2:1);
% % 
% % legend(ax, b, labels, 'Location', 'northeast');
% % 
% % save_fig(fig, 'R1_riepilogo_normalizzato', cfg_plot);
% % 
% % 
% % %% ================================================================
% % %  TABELLE
% % %% ================================================================
% % 
% % rows = { ...
% %     'std(DoD) medio $\downarrow$',              [Ms.std_mean],  4, 'min'; ...
% %     'Indice di Jain $\uparrow$',                [Ms.jain_mean], 4, 'max'; ...
% %     'Boot (transizioni $r$) $\downarrow$',      [Ms.boot],      0, 'min'; ...
% %     sprintf('Slot $< \\SI{%g}{\\Wh}$ $\\downarrow$', thr), [Ms.near_min],  0, 'min'; ...
% %     'DoD di caso peggiore $\downarrow$',        [Ms.dod_max],   4, 'min'; ...
% %     'Energia sprecata [\si{\Wh}] $\downarrow$', [Ms.waste],     0, 'min'};
% % 
% % fid = fopen(fullfile(cfg_plot.out_dir, 'tab_confronto_completo.tex'), 'w');
% % 
% % fprintf(fid, '%s\n', '\begin{tabular}{lccc}', '\toprule', ...
% %     sprintf(' Metrica & Round-robin & Greedy ($H_p{=}1$) & MPC ($H_p{=}%d$) \\\\', Hp_mpc), ...
% %     '\midrule');
% % 
% % for i = 1:size(rows, 1)
% % 
% %     v   = rows{i, 2};
% %     dec = rows{i, 3};
% %     vv  = v(~isnan(v));
% % 
% %     if isempty(vv)
% %         continue;
% %     end
% % 
% %     if strcmp(rows{i, 4}, 'min')
% %         bi = find(v == min(vv));
% %     else
% %         bi = find(v == max(vv));
% %     end
% % 
% %     if numel(bi) == numel(vv)
% %         bi = [];            % pari merito: nessun grassetto
% %     end
% % 
% %     cells = cell(1, 3);
% % 
% %     for k = 1:3
% %         cells{k} = fmtv(v(k), dec);
% %         if any(bi == k)
% %             cells{k} = ['\textbf{' cells{k} '}'];
% %         end
% %     end
% % 
% %     fprintf(fid, '%s\n', [rows{i, 1} ' & ' strjoin(cells, ' & ') ' \\']);
% % 
% % end
% % 
% % fprintf(fid, '%s\n', '\bottomrule', '\end{tabular}');
% % fclose(fid);
% % 
% % Tb = table( ...
% %     labels', ...
% %     [Ms.std_mean]', [Ms.std_all]', [Ms.jain_mean]', [Ms.boot]', ...
% %     [Ms.near_min]', [Ms.dod_max]', [Ms.underflow]', [Ms.waste]', ...
% %     [Ms.unmet]', [Ms.efc]', ...
% %     'VariableNames', { ...
% %     'Schema', 'std_DoD_vis', 'std_DoD_glob', 'Jain', 'boot', ...
% %     'slot_sotto_soglia', 'DoD_max', 'underflow_Wh', 'waste_Wh', ...
% %     'slot_unmet', 'cicli_eq'});
% % 
% % disp(Tb);
% % 
% % writetable(Tb, fullfile(cfg_plot.out_dir, 'tab_tre_vie.csv'));
% % 
% % save(fullfile(cfg_plot.out_dir, 'risultati_tre_vie.mat'), ...
% %     'Ms', 'PPs', 'cfg_plot', 'red_ea', 'red_pred', 'red_tot', ...
% %     'red_glob', 'persist');
% % 
% % fprintf('\nFigure salvate in "%s".\n', cfg_plot.out_dir);
% % fprintf('Analisi a tre vie completata.\n');
% % 
% % 
% % %% ================================================================
% % %  FUNZIONI LOCALI
% % %% ================================================================
% % 
% % 
% % function S = pick_scheme(out, cands)
% % 
% % for i = 1:numel(cands)
% %     if isfield(out, cands{i})
% %         S = out.(cands{i});
% %         return;
% %     end
% % end
% % 
% % error('Schema non trovato in out. Campi disponibili: %s', ...
% %     strjoin(fieldnames(out)', ', '));
% % 
% % end
% % 
% % 
% % %% ================================================================
% % 
% % function x = opt_series(S, cands, T)
% % 
% % x = [];
% % 
% % for i = 1:numel(cands)
% %     if isfield(S, cands{i})
% %         v = double(S.(cands{i}));
% %         if min(size(v)) > 1
% %             v = sum(v, 1);
% %         end
% %         v = v(:)';
% %         if numel(v) >= T
% %             x = v(1:T);
% %         end
% %         return;
% %     end
% % end
% % 
% % end
% % 
% % 
% % %% ================================================================
% % 
% % function X = opt_matrix(S, cands, N, T)
% % 
% % X = [];
% % 
% % for i = 1:numel(cands)
% %     if isfield(S, cands{i})
% %         v = double(S.(cands{i}));
% %         if size(v, 1) ~= N && size(v, 2) == N
% %             v = v.';
% %         end
% %         if size(v, 1) == N && size(v, 2) >= T
% %             X = v(:, 1:T);
% %         end
% %         return;
% %     end
% % end
% % 
% % end
% % 
% % 
% % %% ================================================================
% % 
% % function m = scheme_metrics(r, mask, E_min1, E_max1, T, idx_dec, thr_factor)
% % 
% % % Stesse definizioni di qual_metrics (plot_Hp_sweep), ma calcolate su
% % % TUTTI gli slot per le serie temporali; le medie usano solo il regime.
% % %
% % %   DoD_log(:, s+1) = stato a fine slot s     (s = 1..T)
% % %   V_pool(:, s)    = visibilita' nello slot s
% % 
% % Dall = r.DoD(:, 2:T+1);
% % Eall = r.E(:,   2:T+1);
% % 
% % thr = thr_factor * E_min1;
% % 
% % m.nvis      = sum(mask, 1);
% % m.std_all_t = std(Dall, 0, 1);
% % 
% % m.std_vis_t = nan(1, T);
% % m.jain_t    = nan(1, T);
% % m.minE_t    = nan(1, T);
% % m.nlow_t    = zeros(1, T);
% % 
% % for s = 1:T
% % 
% %     iv = find(mask(:, s));
% %     nv = numel(iv);
% % 
% %     if nv >= 2
% %         m.std_vis_t(s) = std(Dall(iv, s));
% %     end
% % 
% %     if nv >= 1
% % 
% %         ef  = 1 - Dall(iv, s);
% %         den = nv * sum(ef.^2);
% % 
% %         if den > 0
% %             m.jain_t(s) = sum(ef)^2 / den;
% %         end
% % 
% %         m.minE_t(s) = min(Eall(iv, s));
% %         m.nlow_t(s) = nnz(Eall(iv, s) < thr);
% % 
% %     end
% % 
% % end
% % 
% % if ~isempty(r.r)
% %     m.boot_t = [0, sum(max(0, diff(r.r(:, 1:T), 1, 2)), 1)];
% % else
% %     m.boot_t = nan(1, T);
% % end
% % 
% % Dm = Dall;
% % Dm(~mask) = NaN;
% % 
% % m.std_mean  = mean(m.std_vis_t(idx_dec), 'omitnan');
% % m.std_all   = mean(m.std_all_t(idx_dec), 'omitnan');
% % m.jain_mean = mean(m.jain_t(idx_dec),    'omitnan');
% % m.dod_max   = max(Dm(:, idx_dec), [], 'all', 'omitnan');
% % m.near_min  = sum(m.nlow_t(idx_dec));
% % m.boot      = sum(m.boot_t(idx_dec(2:end)));
% % m.underflow = sum(r.uf(idx_dec));
% % 
% % if isempty(r.waste), m.waste = NaN; else, m.waste = sum(r.waste(idx_dec)); end
% % if isempty(r.unmet), m.unmet = NaN; else, m.unmet = nnz(r.unmet(idx_dec) > 1e-9); end
% % 
% % dis = max(-diff(r.E(:, idx_dec(1):T+1), 1, 2), 0);
% % 
% % m.efc_sat = sum(dis, 2) / E_max1;
% % m.efc     = mean(m.efc_sat);
% % 
% % end
% % 
% % 
% % %% ================================================================
% % 
% % function pp = pool_metrics(r, m, mask, pool, pool_ids, idx_dec, nmax)
% % 
% % P = numel(pool_ids);
% % 
% % pp.dod = nan(P, 1);   pp.dod_std = nan(P, 1);
% % pp.efc = nan(P, 1);   pp.visfrac = nan(P, 1);
% % pp.n   = nan(P, 1);   pp.util    = nan(P, 1);
% % 
% % Dreg = r.DoD(:, idx_dec + 1);
% % 
% % for p = 1:P
% % 
% %     idx = (pool == pool_ids(p));
% % 
% %     x = Dreg(idx, :);
% % 
% %     pp.dod(p)     = mean(x(:));
% %     pp.dod_std(p) = std(x(:));
% %     pp.efc(p)     = mean(m.efc_sat(idx));
% % 
% %     v = mask(idx, idx_dec);
% % 
% %     pp.visfrac(p) = mean(v(:));
% % 
% %     if ~isempty(r.n)
% % 
% %         nn = r.n(idx, idx_dec);
% % 
% %         pp.n(p) = mean(nn(:));
% % 
% %         if ~isempty(nmax)
% % 
% %             if numel(nmax) == numel(pool)
% %                 nm = nmax(idx);
% %                 u  = nn ./ nm;
% %             elseif isscalar(nmax)
% %                 u = nn ./ nmax;
% %             else
% %                 u = [];
% %             end
% % 
% %             if ~isempty(u)
% %                 pp.util(p) = 100 * mean(u(:));
% %             end
% % 
% %         end
% % 
% %     end
% % 
% % end
% % 
% % end
% % 
% % 
% % %% ================================================================
% % 
% % function [x, y] = ecdfm(v)
% % 
% % v = sort(v(isfinite(v)));
% % 
% % x = v(:);
% % y = (1:numel(v))' / numel(v);
% % 
% % end
% % 
% % 
% % %% ================================================================
% % 
% % function print_row(name, v, dec)
% % 
% % fprintf('%-28s', name);
% % 
% % for k = 1:numel(v)
% % 
% %     if isnan(v(k))
% %         fprintf('%15s', '---');
% %     else
% %         fprintf(['%15.' num2str(dec) 'f'], v(k));
% %     end
% % 
% % end
% % 
% % fprintf('\n');
% % 
% % end
% % 
% % 
% % %% ================================================================
% % 
% % function s = fmtv(x, dec)
% % 
% % if isnan(x)
% %     s = '---';
% % elseif dec == 0
% %     s = sprintf('%d', round(x));
% % else
% %     s = strrep(sprintf(['%.' num2str(dec) 'f'], x), '.', ',');
% % end
% % 
% % end
% % 
% % 
% % %% ================================================================
% % 
% % function s = tern(c, a, b)
% % 
% % if c
% %     s = a;
% % else
% %     s = b;
% % end
% % 
% % end
% % 
% % 
% % %% ================================================================
% % %  NEW FIGURE
% % %% ================================================================
% % 
% % function [fig, ax] = new_fig(name)
% % 
% % persistent n
% % 
% % if isempty(n)
% %     n = 0;
% % end
% % 
% % n = mod(n, 10) + 1;
% % 
% % fig = figure( ...
% %     'Color', 'w', ...
% %     'Position', [150 + 30*n, 100 + 20*n, 760, 520], ...
% %     'Name', name, ...
% %     'NumberTitle', 'off');
% % 
% % ax = axes(fig);
% % 
% % hold(ax, 'on');
% % grid(ax, 'on');
% % box(ax, 'on');
% % 
% % end
% % 
% % 
% % %% ================================================================
% % %  NICE LINEAR AXIS (x oppure y)
% % %% ================================================================
% % 
% % function set_nice_lim(ax, which, v, n_intervals)
% % 
% % % Stesso criterio di set_nice_ylim in plot_Hp_sweep:
% % %   - dati contenuti nell'asse;
% % %   - passo "nice", limiti multipli del passo;
% % %   - primo e ultimo tick coincidono con i bordi del box.
% % 
% % if nargin < 4
% %     n_intervals = 6;
% % end
% % 
% % v = double(v(:));
% % v = v(isfinite(v));
% % 
% % if isempty(v)
% %     return;
% % end
% % 
% % vmin = min(v);
% % vmax = max(v);
% % 
% % if vmin == vmax
% % 
% %     if vmin == 0
% % 
% %         lo = -1;
% %         hi = 1;
% %         step = 1;
% % 
% %     else
% % 
% %         step = nice_step(abs(vmin) / n_intervals);
% % 
% %         lo = floor(vmin / step + 1e-9) * step;
% %         hi = ceil(vmax / step - 1e-9) * step;
% % 
% %         if lo == hi
% %             lo = lo - step;
% %             hi = hi + step;
% %         end
% % 
% %     end
% % 
% % else
% % 
% %     step = nice_step((vmax - vmin) / n_intervals);
% % 
% %     lo = floor(vmin / step + 1e-9) * step;
% %     hi = ceil(vmax / step - 1e-9) * step;
% % 
% % end
% % 
% % lo = clean_number(lo, step);
% % hi = clean_number(hi, step);
% % 
% % ticks = lo:step:hi;
% % ticks(end) = hi;
% % 
% % switch which
% % 
% %     case 'y'
% %         ylim(ax, [lo hi]);
% %         yticks(ax, ticks);
% % 
% %     case 'x'
% %         xlim(ax, [lo hi]);
% %         xticks(ax, ticks);
% % 
% % end
% % 
% % end
% % 
% % 
% % %% ================================================================
% % %  NICE STEP
% % %% ================================================================
% % 
% % function step = nice_step(raw_step)
% % 
% % if raw_step <= 0 || ~isfinite(raw_step)
% %     step = 1;
% %     return;
% % end
% % 
% % p = 10^floor(log10(raw_step));
% % r = raw_step / p;
% % 
% % if r <= 1
% %     m = 1;
% % elseif r <= 2
% %     m = 2;
% % elseif r <= 2.5
% %     m = 2.5;
% % elseif r <= 5
% %     m = 5;
% % else
% %     m = 10;
% % end
% % 
% % step = m * p;
% % 
% % end
% % 
% % 
% % %% ================================================================
% % %  CLEAN NUMBER
% % %% ================================================================
% % 
% % function x = clean_number(x, step)
% % 
% % if step == 0
% %     return;
% % end
% % 
% % x = round(x / step) * step;
% % 
% % end
% % 
% % 
% % %% ================================================================
% % %  SAVE FIGURE
% % %% ================================================================
% % 
% % function save_fig(fig, base, cfg_plot)
% % 
% % set( ...
% %     findall(fig, '-property', 'FontName'), ...
% %     'FontName', ...
% %     cfg_plot.font);
% % 
% % exportgraphics( ...
% %     fig, ...
% %     fullfile(cfg_plot.out_dir, [base '.png']), ...
% %     'Resolution', ...
% %     cfg_plot.png_dpi);
% % 
% % if cfg_plot.save_pdf
% % 
% %     exportgraphics( ...
% %         fig, ...
% %         fullfile(cfg_plot.out_dir, [base '.pdf']), ...
% %         'ContentType', ...
% %         'vector');
% % 
% % end
% % 
% % end