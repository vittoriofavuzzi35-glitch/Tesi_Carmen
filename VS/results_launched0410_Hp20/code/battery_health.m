function B = battery_health(DoD_log, E_log, n_log, idx_regime, cfg, opts)
%% ================================================================
%  BATTERY_HEALTH
%  Metriche di salute della batteria per uno schema di allocazione.
%
%  Perche' non basta l'EFC (equivalent full cycles) gia' usato finora:
%  sommare |dE|/(2*cap) tratta un ciclo profondo come tanti cicli
%  piccoli, mentre per le celle Li-ion il danno cresce in modo
%  super-lineare con la profondita'. Il rainflow counting separa i cicli
%  per ampiezza e permette di pesarli con un esponente k.
%
%  L'esponente k NON e' calibrato su una cella reale: per questo il
%  danno viene calcolato per k = 1, 1.5, 2 e in tesi va mostrato che
%  l'ORDINAMENTO fra schemi e' robusto rispetto a questa scelta. Il
%  valore assoluto del danno non ha significato fisico; il rapporto fra
%  schemi si'.
%
%  INPUT
%    DoD_log    [S x T+1]  profondita' di scarica
%    E_log      [S x T+1]  energia (Wh)
%    n_log      [S x T]    VM attive (per l'equita' cumulativa)
%    idx_regime indici di colonna su DoD_log/E_log del periodo di regime
%    cfg        exp_config (serve E_max_val/E_min_val)
%    opts       .k_list (default [1 1.5 2]), .dod_thresholds
%               (default [0.3 0.4 0.45]), .near_max_tol (default 0.01)
%
%  OUTPUT: struct B con sezioni .damage .dist .envelope .fairness .drift
% ================================================================

if nargin < 6, opts = struct(); end
if ~isfield(opts,'k_list'),         opts.k_list = [1 1.5 2]; end
if ~isfield(opts,'dod_thresholds'), opts.dod_thresholds = [0.3 0.4 0.45]; end
if ~isfield(opts,'near_max_tol'),   opts.near_max_tol = 0.01; end

S = size(DoD_log, 1);
D = DoD_log(:, idx_regime);          % [S x Nt]
E = E_log(:,   idx_regime);
Nt = size(D, 2);

B = struct();
B.opts = opts; B.S = S; B.n_slot = Nt;

%% ---- 1) Danno da ciclaggio (rainflow) ----------------------------
% Un satellite con traccia costante non produce cicli: rainflow
% restituisce una matrice vuota e il danno e' legittimamente 0.
B.damage = struct();
for ki = 1:numel(opts.k_list)
    k = opts.k_list(ki);
    dmg = zeros(S,1);
    for s = 1:S
        try
            c = rainflow(D(s,:));            % [Count Range Mean Start End]
            if ~isempty(c)
                dmg(s) = sum(c(:,1) .* c(:,2).^k);
            end
        catch
            dmg(s) = NaN;                     % traccia degenere
        end
    end
    tag = sprintf('k%s', strrep(num2str(k), '.', 'p'));
    B.damage.(tag).k         = k;
    B.damage.(tag).per_sat   = dmg;
    B.damage.(tag).total     = sum(dmg, 'omitnan');
    B.damage.(tag).max       = max(dmg, [], 'omitnan');
    B.damage.(tag).median    = median(dmg, 'omitnan');
    % Il MASSIMO conta piu' della media: e' il satellite piu' sollecitato
    % a determinare quando la costellazione inizia a perdere capacita'.
    B.damage.(tag).max_over_median = B.damage.(tag).max / max(B.damage.(tag).median, eps);
    B.damage.(tag).gini      = local_gini(dmg);
end

% EFC classico, mantenuto come termine di confronto con il rainflow
cap = cfg.E_max_val;
B.damage.efc_per_sat = sum(abs(diff(E, 1, 2)), 2) / (2*cap);
B.damage.efc_mean    = mean(B.damage.efc_per_sat);
B.damage.efc_max     = max(B.damage.efc_per_sat);

%% ---- 2) Distribuzione del DoD su TUTTI i campioni ----------------
% Non solo la media: percentili alti e frazioni di tempo sopra soglia.
% Evita la scelta arbitraria di una singola soglia (il vecchio
% thresh = 1.4*E_min era un punto solo di questa curva).
d_all = D(:);
B.dist.mean = mean(d_all);
B.dist.p50  = prctile(d_all, 50);
B.dist.p95  = prctile(d_all, 95);
B.dist.p99  = prctile(d_all, 99);
B.dist.max  = max(d_all);
B.dist.thresholds = opts.dod_thresholds;
B.dist.frac_above  = arrayfun(@(th) mean(d_all > th), opts.dod_thresholds);
% Tempo passato quasi a E_max: proxy dell'invecchiamento calendariale
% (una cella tenuta a SoC alto invecchia anche da ferma).
B.dist.frac_near_Emax = mean(d_all < opts.near_max_tol);
% CDF campionata, per ricostruire il grafico senza i dati grezzi
q = (0:0.005:1);
B.dist.cdf_q   = q;
B.dist.cdf_val = quantile(d_all, q);

%% ---- 3) Inviluppo nel tempo --------------------------------------
B.envelope.max_s  = max(D, [], 1);
B.envelope.mean_s = mean(D, 1);
B.envelope.min_s  = min(D, [], 1);

%% ---- 4) Equita' CUMULATIVA (non istantanea) ----------------------
% Il Jain istantaneo misura l'equita' slot per slot; non vede se il
% carico RUOTA fra i satelliti nel tempo. Queste misure si'.
dE = diff(E, 1, 2);
B.fairness.discharged_per_sat = sum(max(0, -dE), 2);     % Wh scaricati
B.fairness.active_slots_per_sat = sum(n_log(:, 1:min(size(n_log,2), Nt)) > 0, 2);
B.fairness.jain_discharged = local_jain(B.fairness.discharged_per_sat);
B.fairness.jain_active     = local_jain(B.fairness.active_slots_per_sat);
for ki = 1:numel(opts.k_list)
    tag = sprintf('k%s', strrep(num2str(opts.k_list(ki)), '.', 'p'));
    B.fairness.(['jain_damage_' tag]) = local_jain(B.damage.(tag).per_sat);
end

%% ---- 5) Deriva energetica ----------------------------------------
% CRITICO per la validita' dei confronti: l'MPC non ha costo terminale,
% quindi potrebbe scaricare le batterie verso fine orizzonte. Se la
% deriva differisce fra schemi, i confronti sul DoD sono falsati e va
% dichiarato esplicitamente.
B.drift.per_sat   = E(:,end) - E(:,1);
B.drift.total_Wh  = sum(B.drift.per_sat);
B.drift.mean_Wh   = mean(B.drift.per_sat);
B.drift.E_start_mean = mean(E(:,1));
B.drift.E_end_mean   = mean(E(:,end));
B.drift.frac_of_capacity = B.drift.mean_Wh / cfg.E_max_val;

end

%% ------------------------------------------------------------------
function g = local_gini(x)
x = x(~isnan(x)); x = x(:);
if isempty(x) || all(x == 0), g = 0; return; end
x = sort(x); n = numel(x);
g = (2*sum((1:n)' .* x)) / (n * sum(x)) - (n+1)/n;
end

function j = local_jain(x)
x = x(~isnan(x)); x = x(:);
if isempty(x) || all(x == 0), j = NaN; return; end
j = (sum(x))^2 / (numel(x) * sum(x.^2));
end
