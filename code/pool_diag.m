function P = pool_diag(DoD_log, n_log, r_log, E_log, idx_regime, env, cfg)
%% ================================================================
%  POOL_DIAG
%  Diagnostica per POOL orbitale (piano) e per SHELL: allocazione,
%  DoD, utilizzo, eclissi. Piu' i dati per la heatmap satellite x tempo.
%
%  La heatmap e' il punto in cui si vede se l'MPC RUOTA il carico fra i
%  piani o se, come ci si aspetta da RR/greedy, lo stesso sottoinsieme
%  di satelliti viene sempre sovraccaricato: una statistica aggregata
%  per pool non riesce a mostrarlo.
%
%  L'eclisse e' derivata da H_profile_pool == 0 (niente harvesting =
%  satellite in ombra), coerentemente con come lo scenario la genera.
% ================================================================

S = size(DoD_log, 1);
D = DoD_log(:, idx_regime);
E = E_log(:,   idx_regime);
idx_dec = idx_regime - 1;                 % colonne corrispondenti su n_log/r_log
idx_dec = idx_dec(idx_dec >= 1 & idx_dec <= size(n_log,2));
N = n_log(:, idx_dec);
R = r_log(:, idx_dec);
V = env.V_pool(:, idx_dec);
H = env.H_profile_pool(:, idx_dec);

plane_id = env.plane_id_pool(:)';
if isfield(env,'shell_id_pool'), shell_id = env.shell_id_pool(:)'; else, shell_id = nan(1,S); end

P = struct();
P.plane_id = plane_id; P.shell_id = shell_id;
P.n_slot = numel(idx_dec);

%% ---- Per POOL orbitale (piano) -----------------------------------
planes = unique(plane_id(~isnan(plane_id)));
P.pool = struct('id', {}, 'n_sat', {}, 'vis_frac', {}, 'eclipse_frac', {}, ...
                'dod_mean', {}, 'dod_std', {}, 'dod_p95', {}, 'dod_range_mean', {}, ...
                'n_mean', {}, 'util_mean', {}, 'standby_mean', {}, 'efc_mean', {});
for i = 1:numel(planes)
    sel = (plane_id == planes(i));
    e = struct();
    e.id = planes(i); e.n_sat = sum(sel);
    e.vis_frac     = mean(V(sel,:), 'all');
    e.eclipse_frac = mean(H(sel,:) == 0, 'all');
    e.dod_mean = mean(D(sel,:), 'all');
    e.dod_std  = std(reshape(D(sel,:), [], 1));
    e.dod_p95  = prctile(reshape(D(sel,:), [], 1), 95);
    e.dod_range_mean = mean(max(D(sel,:), [], 2) - min(D(sel,:), [], 2));
    e.n_mean   = mean(N(sel,:), 'all');
    e.util_mean = e.n_mean / cfg.n_max_s;
    e.standby_mean = mean(R(sel,:) - N(sel,:), 'all');
    e.efc_mean = mean(sum(abs(diff(E(sel,:), 1, 2)), 2) / (2*cfg.E_max_val));
    P.pool(end+1) = e; %#ok<AGROW>
end

%% ---- Per SHELL ---------------------------------------------------
shells = unique(shell_id(~isnan(shell_id)));
P.shell = struct('id', {}, 'n_sat', {}, 'vis_frac', {}, 'eclipse_frac', {}, ...
                 'dod_mean', {}, 'dod_std', {}, 'dod_p95', {}, ...
                 'n_mean', {}, 'util_mean', {}, 'efc_mean', {});
for i = 1:numel(shells)
    sel = (shell_id == shells(i));
    e = struct();
    e.id = shells(i); e.n_sat = sum(sel);
    e.vis_frac     = mean(V(sel,:), 'all');
    e.eclipse_frac = mean(H(sel,:) == 0, 'all');
    e.dod_mean = mean(D(sel,:), 'all');
    e.dod_std  = std(reshape(D(sel,:), [], 1));
    e.dod_p95  = prctile(reshape(D(sel,:), [], 1), 95);
    e.n_mean   = mean(N(sel,:), 'all');
    e.util_mean = e.n_mean / cfg.n_max_s;
    e.efc_mean = mean(sum(abs(diff(E(sel,:), 1, 2)), 2) / (2*cfg.E_max_val));
    P.shell(end+1) = e; %#ok<AGROW>
end

%% ---- Dati per la heatmap satellite x tempo -----------------------
% Ordinamento per (shell, piano, indice): righe vicine = satelliti
% fisicamente affini, cosi' le bande orizzontali nella heatmap sono
% leggibili come "questo piano e' sempre quello sotto sforzo".
key = [shell_id(:), plane_id(:), (1:S)'];
key(isnan(key)) = 0;
[~, ord] = sortrows(key);
P.heatmap.order = ord;
P.heatmap.DoD   = D(ord, :);
P.heatmap.n     = N(ord, :);
P.heatmap.shell_id_sorted = shell_id(ord);
P.heatmap.plane_id_sorted = plane_id(ord);

%% ---- Sintesi di disomogeneita' -----------------------------------
% Quanto il carico e' concentrato su pochi piani/satelliti.
n_per_sat = sum(N, 2);
P.spread.n_per_sat        = n_per_sat;
P.spread.gini_allocation  = local_gini(n_per_sat);
P.spread.dod_mean_per_sat = mean(D, 2);
P.spread.gini_dod         = local_gini(mean(D, 2));
if ~isempty(P.pool)
    P.spread.pool_util_max_over_median = ...
        max([P.pool.util_mean]) / max(median([P.pool.util_mean]), eps);
end
end

function g = local_gini(x)
x = x(~isnan(x)); x = x(:);
if isempty(x) || all(x == 0), g = 0; return; end
x = sort(x); n = numel(x);
g = (2*sum((1:n)' .* x)) / (n * sum(x)) - (n+1)/n;
end
