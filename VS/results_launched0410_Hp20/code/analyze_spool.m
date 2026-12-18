function A = analyze_spool(root)
%% ================================================================
%  ANALYZE_SPOOL -- analisi S_pool (+ lambda) della campagna Hp=20.
%
%  USO (cwd = code/):   A = analyze_spool();
%
%  Tiene insieme gli sweep S_pool e lambda su un solo asse: il carico per
%  satellite visibile rho = Nbar / Svis. Gli sweep lo variano in due modi
%  (S_pool cambia Svis, lambda cambia Nbar) e i punti si leggono come una
%  sola curva.
%
%  OUTPUT in <root>/tables e <root>/figs:
%    tab_spool.csv / tab_spool.tex     tabella completa (6 punti)
%    tab_spool_mech.csv                meccanismo delle violazioni di E_min
%    fig_spool_rho.png / .pdf          figura a 2 pannelli
%
%  Tutto e' ricalcolato dalle traiettorie grezze (raw/...), finestra di
%  regime = slot 31..1440 (stesso T_warmup di summarize_run).
% ================================================================
if nargin < 1 || isempty(root), root = '..'; end
tdir = fullfile(root, 'tables'); fdir = fullfile(root, 'figs');
if ~isfolder(tdir), mkdir(tdir); end
if ~isfolder(fdir), mkdir(fdir); end

P = struct('label', {'S20','S40','S60','S80','S80 \lambda 0.8','S80 \lambda 0.6'}, ...
           'file',  {'raw/spool/Spool_S20.mat','raw/spool/Spool_S40.mat', ...
                     'raw/spool/Spool_S60.mat','raw/hp/Hp_20_TL60.mat', ...
                     'raw/lambda/lambda_0.8x.mat','raw/lambda/lambda_0.6x.mat'}, ...
           'sweep', {'S','S','S','S','lambda','lambda'});
pol = {'mpc','greedy','rr'};
T_warmup = 30;

for k = 1:numel(P)
    d = load(fullfile(root, P(k).file), 'out', 'env_slim', 'cfg');
    e = d.env_slim; c = d.cfg; T = c.T_sim;
    idx = (T_warmup+1):T;                      % slot di decisione in regime
    V = logical(e.V_pool(:, 1:T)); H = e.H_profile_pool(:, 1:T);
    N = e.N_demand(1:T); N = N(:)';
    Svis = sum(V, 1);
    hr = (0:T-1)/60;

    q = struct();
    q.S = e.S; q.n_shell = numel(unique(e.shell_id_pool));
    q.Svis = mean(Svis(idx)); q.Nbar = mean(N(idx)); q.rho = q.Nbar/q.Svis;
    q.N_peak = max(N(hr >= 12 & hr < 18));     % taglio del Layer 1 nel pomeriggio
    q.slot_cap = sum(N(idx) > c.n_max_s*Svis(idx));   % slot oltre la capacita' visibile
    q.pvm = mean(e.p_vm_t(1:T));
    q.H_tot = sum(H(:, idx), 'all');           % energia raccolta in regime [Wh]
    vfrac = mean(V, 2);
    q.n_never = sum(vfrac == 0); q.n_persist = sum(vfrac > 0.3);

    for j = 1:numel(pol)
        b = d.out.(pol{j});
        D = b.DoD_log(:, idx+1);               % DoD dopo la decisione dello slot
        Dv = D; Dv(~V(:, idx)) = NaN;
        q.(pol{j}).std_vis  = mean(std(Dv, 0, 1, 'omitnan'), 'omitnan');
        q.(pol{j}).dod_mean = mean(Dv, 'all', 'omitnan');
        q.(pol{j}).dod_max  = max(D, [], 'all');
        q.(pol{j}).uf_Wh    = sum(b.underflow_log(idx));
        q.(pol{j}).uf_pct   = 100*q.(pol{j}).uf_Wh / q.H_tot;  % % dell'energia raccolta
        q.(pol{j}).unmet    = sum(b.unmet_log(idx));
        r = b.r_log(:, idx);
        q.(pol{j}).boot     = sum(max(0, diff(r, 1, 2)), 'all');
    end

    % ---- Meccanismo: dove e quando cadono le violazioni (MPC) ------
    % Underflow per (satellite, slot) ricostruito dalla dinamica; la somma
    % coincide con underflow_log (controllo sotto).
    b = d.out.mpc;
    Er = b.E_log(:, 1:T) + H - e.p_vm_t(1:T).*b.n_log(:, 1:T) ...
         - c.p_standby*(b.r_log(:, 1:T) - b.n_log(:, 1:T)) - e.p_base;
    U = max(0, e.E_min - Er); U = U(:, idx);
    m = struct('tot', sum(U, 'all'));
    assert(abs(m.tot - q.mpc.uf_Wh) < 1e-6*max(1, m.tot), 'ricostruzione underflow non coerente');
    if m.tot > 0
        hi = hr(idx);
        m.pct_warmup_6h = 100*sum(U(:, hi < 6), 'all')/m.tot;
        m.pct_peak      = 100*sum(U(:, hi >= 12 & hi < 18), 'all')/m.tot;
        m.pct_eclipse   = 100*sum(U(H(:, idx) <= 0), 'all')/m.tot;
        m.pct_visible   = 100*sum(U(V(:, idx)), 'all')/m.tot;
        us = sum(U, 2); srt = sort(us, 'descend');
        m.n_sat = sum(us > 0);
        m.pct_top5 = 100*sum(srt(1:min(5, end)))/m.tot;
        m.pct_persist = 100*sum(us(vfrac > 0.3))/m.tot;
        cc = corrcoef(us, vfrac); m.corr_vfrac = cc(1, 2);
    else
        [m.pct_warmup_6h, m.pct_peak, m.pct_eclipse, m.pct_visible, m.n_sat, ...
         m.pct_top5, m.pct_persist, m.corr_vfrac] = deal(NaN);
    end
    q.mech = m;
    Q(k) = q; %#ok<AGROW>
end
A = Q;

%% ---- Tabella completa --------------------------------------------
lab = string({P.label})'; lab = replace(lab, '\lambda', 'lambda');
T1 = table(lab, [Q.S]', [Q.n_shell]', [Q.Svis]', [Q.Nbar]', [Q.rho]', [Q.N_peak]', [Q.slot_cap]', ...
    arrayfun(@(x) x.mpc.std_vis, Q)', arrayfun(@(x) x.greedy.std_vis, Q)', ...
    arrayfun(@(x) x.mpc.dod_mean, Q)', arrayfun(@(x) x.mpc.dod_max, Q)', ...
    arrayfun(@(x) x.mpc.uf_pct, Q)', arrayfun(@(x) x.greedy.uf_pct, Q)', arrayfun(@(x) x.rr.uf_pct, Q)', ...
    arrayfun(@(x) x.mpc.unmet, Q)', arrayfun(@(x) x.mpc.boot, Q)', ...
    'VariableNames', {'punto','S_pool','shell','S_vis','N_bar','rho','N_picco','slot_oltre_cap', ...
    'std_vis_MPC','std_vis_Greedy','DoD_medio_vis_MPC','DoD_max_MPC', ...
    'uf_pct_MPC','uf_pct_Greedy','uf_pct_RR','unmet','boot_MPC'});
disp(T1);
writetable(T1, fullfile(tdir, 'tab_spool.csv'));

% Versione per la tesi: solo le colonne commentate nel testo (il .csv resta completo).
keep = {'punto','S_pool','shell','S_vis','N_bar','rho','N_picco','std_vis_MPC', ...
        'DoD_medio_vis_MPC','DoD_max_MPC','uf_pct_MPC','uf_pct_Greedy','uf_pct_RR','unmet'};
hdr = {'Punto','$S_{\mathrm{pool}}$','Shell','$\bar S_{\mathrm{vis}}$','$\bar N$','$\rho$', ...
       '$N_{\mathrm{picco}}$','$\sigma^{\mathrm{vis}}_{\mathrm{DoD}}$', ...
       '$\overline{\mathrm{DoD}}^{\mathrm{vis}}$','DoD$_{\max}$', ...
       'MPC','Greedy','RR','Non servite'};
fmt = {'%s','%d','%d','%.1f','%.1f','%.2f','%d','%.3f','%.2f','%.2f','%.2f','%.2f','%.2f','%d'};
T1tex = T1(:, keep); T1tex.punto = replace(lab, 'lambda', '$\lambda$');
local_write_tex(fullfile(tdir, 'tab_spool.tex'), T1tex, hdr, fmt);

%% ---- Tabella meccanismo (solo punti con violazioni MPC) -----------
M = [Q.mech]; has = ~isnan([M.pct_peak]);
T2 = table(lab(has), [M(has).tot]', [M(has).pct_warmup_6h]', [M(has).pct_peak]', ...
    [M(has).pct_eclipse]', [M(has).pct_visible]', [M(has).n_sat]', [Q(has).S]', ...
    [M(has).pct_top5]', [M(has).pct_persist]', [M(has).corr_vfrac]', ...
    'VariableNames', {'punto','uf_Wh','pct_0_6h','pct_12_18h','pct_eclisse','pct_visibile', ...
    'sat_coinvolti','S_pool','pct_top5','pct_sat_vis_gt30','corr_frazione_visibilita'});
disp(T2);
writetable(T2, fullfile(tdir, 'tab_spool_mech.csv'));

%% ---- Figura -----------------------------------------------------
rho = [Q.rho]; isS = strcmp({P.sweep}, 'S');
col = struct('mpc', [0.10 0.35 0.75], 'greedy', [0.85 0.45 0.10], 'rr', [0.45 0.45 0.45]);
mk  = struct('mpc', 'o', 'greedy', 's', 'rr', '^');
nm  = struct('mpc', 'MPC', 'greedy', 'Greedy', 'rr', 'Round-Robin');

fig = figure('Units', 'centimeters', 'Position', [2 2 26 10]);
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% (a) energia sotto E_min, % dell'energia raccolta. Scala log: i valori
% vanno da 0.03% a 17%. Gli zeri esatti (MPC da S60 in giu') sono
% disegnati su una riga di fondo etichettata "0", separata dalla decade
% piu' bassa, cosi' restano visibili e non si confondono con valori piccoli.
y0 = 3e-3;
ax1 = nexttile(tl); hold(ax1, 'on'); set(ax1, 'YScale', 'log');
for j = 1:numel(pol)
    y = arrayfun(@(x) x.(pol{j}).uf_pct, Q); y(y == 0) = y0;
    scatter(ax1, rho(isS), y(isS), 60, col.(pol{j}), mk.(pol{j}), 'filled', 'DisplayName', [nm.(pol{j}) ' (sweep S_{pool})']);
    scatter(ax1, rho(~isS), y(~isS), 60, col.(pol{j}), mk.(pol{j}), 'LineWidth', 1.2, 'DisplayName', [nm.(pol{j}) ' (sweep \lambda)']);
end
yline(ax1, 6e-3, ':', 'Color', [0.6 0.6 0.6], 'HandleVisibility', 'off');
ylim(ax1, [2e-3 40]); yticks(ax1, [y0 1e-2 1e-1 1 10]);
yticklabels(ax1, {'0', '0.01', '0.1', '1', '10'});
local_labels(ax1, rho, max(y0, arrayfun(@(x) x.rr.uf_pct, Q)), {P.label}, 'right');
xlabel(ax1, '\rho = N / S_{vis}'); ylabel(ax1, 'Energia sotto E_{min} [% dell''energia raccolta]');
title(ax1, '(a) Violazioni del limite energetico');

% (b) std(DoD) vis MPC e Greedy + DoD medio MPC
ax2 = nexttile(tl); hold(ax2, 'on');
for j = 1:2
    y = arrayfun(@(x) x.(pol{j}).std_vis, Q);
    scatter(ax2, rho(isS), y(isS), 60, col.(pol{j}), mk.(pol{j}), 'filled', 'DisplayName', [nm.(pol{j}) ' \sigma_{DoD}^{vis}']);
    scatter(ax2, rho(~isS), y(~isS), 60, col.(pol{j}), mk.(pol{j}), 'LineWidth', 1.2, 'HandleVisibility', 'off');
end
yd = arrayfun(@(x) x.mpc.dod_mean, Q);
yyaxis(ax2, 'right');
scatter(ax2, rho(isS), yd(isS), 50, col.mpc, 'd', 'DisplayName', 'MPC DoD medio (vis)');
scatter(ax2, rho(~isS), yd(~isS), 50, col.mpc, 'd', 'HandleVisibility', 'off');
ylabel(ax2, 'DoD medio dei visibili'); ax2.YAxis(2).Color = col.mpc;
yyaxis(ax2, 'left'); ylabel(ax2, '\sigma_{DoD}^{vis}'); ylim(ax2, [0.03 0.125]);
labS = {P.label}; labS(~isS) = {''};   % i punti lambda sono riconoscibili dai marker vuoti
local_labels(ax2, rho, arrayfun(@(x) x.mpc.std_vis, Q), labS, 'below');
xlabel(ax2, '\rho = N / S_{vis}'); title(ax2, '(b) Equita'' e profondita'' di scarica');

apply_thesis_style(fig);
legend(ax1, 'Location', 'southeast'); legend(ax2, 'Location', 'southeast');   % lo stile la sposta fuori
for ax = [ax1 ax2], ax.Toolbar.Visible = 'off'; end
exportgraphics(fig, fullfile(fdir, 'fig_spool_rho.png'), 'Resolution', 300);
exportgraphics(fig, fullfile(fdir, 'fig_spool_rho.pdf'), 'ContentType', 'vector');
fprintf('[analyze_spool] tabelle in %s, figura in %s\n', tdir, fdir);
end


%% ==================================================================
function local_labels(ax, x, y, lab, where)
% Etichette corte: S20..S80 per lo sweep S_pool, \lambda0.8/\lambda0.6 per lo sweep lambda.
for i = 1:numel(x)
    s = strrep(strrep(lab{i}, 'S80 \lambda ', '\lambda'), ' ', '');
    switch where
        case 'right', text(ax, x(i), y(i), ['  ' s], 'FontSize', 8, 'VerticalAlignment', 'bottom', 'Interpreter', 'tex');
        case 'below', text(ax, x(i), y(i), s, 'FontSize', 8, 'VerticalAlignment', 'top', ...
                           'HorizontalAlignment', 'center', 'Interpreter', 'tex', 'Margin', 4);
    end
end
end

function local_write_tex(fname, T, hdr, fmt)
fid = fopen(fname, 'w'); c = onCleanup(@() fclose(fid));
nc = width(T);
fprintf(fid, '\\begin{tabular}{%s}\n\\toprule\n', repmat('c', 1, nc));
fprintf(fid, '%s \\\\\n\\midrule\n', strjoin(hdr, ' & '));
for i = 1:height(T)
    cells = cell(1, nc);
    for j = 1:nc
        v = T{i, j};
        if isstring(v) || ischar(v), cells{j} = char(v); else, cells{j} = sprintf(fmt{j}, v); end
    end
    fprintf(fid, '%s \\\\\n', strjoin(cells, ' & '));
end
fprintf(fid, '\\bottomrule\n\\end{tabular}\n');
end
