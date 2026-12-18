function [N_demand, lambda_t, l1log] = layer1_demand_series(T_total, dt_step, alpha_L1, L1, cfg)
%% ================================================================
%  LAYER1_DEMAND_SERIES - lambda(t) -> N_demand(t)
% ------------------------------------------------------------------
%  E' il raccordo fra i due layer: genera la domanda di traffico
%  aggregata nel tempo e la trasforma, slot per slot, nel numero di
%  nodi computazionali richiesti, che il Block 2 usera' come target
%  di allocazione.
%
%  MODELLO DI DOMANDA (volutamente semplice, non e' il focus)
%    Poisson a tasso COSTANTE A TRATTI: un livello nominale per fascia
%    oraria (piu' risorse di giorno che di notte), e per ogni slot una
%    realizzazione Poisson attorno a quel livello. Le fasce sono
%    agganciate all'ora reale dello scenario (sampleTimes salvato dal
%    generatore), non a un indice arbitrario, cosi' restano coerenti
%    con il ciclo di illuminazione/eclissi.
%
%  SIZING
%    Ricerca esaustiva su N = 1..N_VM_cap tramite layer1_sizing.
%    Costo trascurabile (<= N_VM_cap valutazioni vettorizzate per slot,
%    contro un MIQP con centinaia di binari nel Block 2). La soluzione
%    in forma chiusa e' calcolata e loggata solo per confronto.
% ------------------------------------------------------------------
%  INPUT
%    T_total  : numero di slot (T_sim + Hp lato Block 2)
%    dt_step  : [s] durata dello slot
%    alpha_L1 : peso del tradeoff profitto/energia del Layer 1
%    L1       : struct parametri (layer1_params.m)
%    cfg      : opzioni
%       .seed      (default 42)
%       .phases    matrice [h_start, h_end, lambda_tasks_per_s], una
%                  riga per fascia oraria, copertura di 0..24
%       .l1_energy 'lambda_bar' (default) | 'lambda_t' | 'off'
%       .verbose   (default true)
%
%  OUTPUT
%    N_demand : [1 x T_total] intero, VM richieste per slot
%    lambda_t : [1 x T_total] tasso di arrivo realizzato [tasks/s]
%    l1log    : struct di log per slot (N_approx, Profit_opt,
%               Power_total_opt, Utility_max, feasible, cap_active,
%               Nstab, lambda_nom, N_cap) + campi di sintesi
%% ================================================================

if nargin < 5, cfg = struct(); end
if ~isfield(cfg, 'seed'),      cfg.seed = 42;                  end
if ~isfield(cfg, 'l1_energy'), cfg.l1_energy = 'lambda_bar';   end
if ~isfield(cfg, 'verbose'),   cfg.verbose = true;             end
if ~isfield(cfg, 'phases')
    % [ora inizio, ora fine, lambda]  -- profilo diurno di default
    cfg.phases = [ 0,  6,  700; ...   % notte
                   6, 12, 1500; ...   % mattina
                  12, 18, 1800; ...   % pomeriggio (picco)
                  18, 24, 1100];      % sera
end

%% --- 1. Asse temporale: ora del giorno da scenario_data.mat -----
ds = load('scenario_data.mat', 'sampleTimes');
if numel(ds.sampleTimes) < T_total
    error(['layer1_demand_series: sampleTimes ha %d campioni, ne servono %d. ' ...
           'Scenario non allineato a T_sim+Hp.'], numel(ds.sampleTimes), T_total);
end
tt = ds.sampleTimes(1:T_total);
hour_of_day = hour(tt) + minute(tt)/60 + second(tt)/3600;
hour_of_day = reshape(hour_of_day, 1, T_total);

%% --- 2. Profilo nominale costante a tratti ----------------------
ph = cfg.phases;
lambda_nom = nan(1, T_total);
for k = 1:size(ph,1)
    in_phase = (hour_of_day >= ph(k,1)) & (hour_of_day < ph(k,2));
    lambda_nom(in_phase) = ph(k,3);
end
if any(isnan(lambda_nom))
    error(['layer1_demand_series: cfg.phases non copre tutte le ore ' ...
           '(%d slot scoperti). Le fasce devono coprire [0,24).'], sum(isnan(lambda_nom)));
end

%% --- 3. Realizzazione Poisson per slot --------------------------
% Arrivi nello slot ~ Poisson(lambda_nom*dt_step); il tasso realizzato
% e' il conteggio diviso per la durata dello slot.
rng(cfg.seed);
arrivals = poissrnd(lambda_nom * dt_step);
lambda_t = arrivals / dt_step;

% --- Il lambda realizzato deve stare nel range di normalizzazione -
% Le costanti P_min/P_max/E_min/E_max_global sono calibrate su
% L1.LambdaVET (vedi layer1_params.m). Se lambda_t esce da quel range,
% Profit_norm e Power_norm vengono ESTRAPOLATI oltre [0,1] e il peso
% effettivo di alpha nel tradeoff cambia in modo non voluto - tipicamente
% proprio nella fascia di picco, cioe' dove il risultato conta di piu'.
% Fallire qui e' molto meglio che produrre in silenzio un sizing tarato
% con una normalizzazione che non copre i dati.
lam_lo = min(L1.LambdaVET);
lam_hi = max(L1.LambdaVET);
if min(lambda_t) < lam_lo || max(lambda_t) > lam_hi
    error(['layer1_demand_series: lambda realizzato in [%.1f, %.1f] esce dal ' ...
           'range di normalizzazione LambdaVET = [%g, %g].\n' ...
           'Profit_norm/Power_norm sarebbero estrapolati fuori da [0,1], ' ...
           'alterando il tradeoff alpha.\n' ...
           'Rimedio: abbassare i livelli in cfg.phases (lasciando margine per ' ...
           'la fluttuazione Poisson, ~4*sqrt(lambda/dt)), oppure estendere ' ...
           'L1.LambdaVET in layer1_params.m (ricalcola la normalizzazione e ' ...
           'cambia tutte le figure di layer1_VM).'], ...
           min(lambda_t), max(lambda_t), lam_lo, lam_hi);
end

%% --- 4. Cap energetico: punto di valutazione --------------------
lambda_bar = mean(lambda_nom);
switch lower(cfg.l1_energy)
    case 'lambda_bar'
        % Default. L'energy-neutrality e' un'affermazione di lungo
        % periodo: un unico cap di progetto sulla media. I picchi
        % possono eccederlo attingendo alla batteria, ed e' il Block 2
        % ad arbitrare quella dinamica (E_max/E_min, costo di DoD).
        N_cap_vec = layer1_energy_cap(lambda_bar, L1) * ones(1, T_total);
    case 'lambda_t'
        % Neutralita' imposta istante per istante: piu' restrittivo del
        % necessario, dato che le batterie esistono.
        N_cap_vec = layer1_energy_cap(lambda_t, L1);
    case 'off'
        % Ablation: resta solo il bound di stabilita' N >= Nstab.
        N_cap_vec = inf(1, T_total);
    otherwise
        error('layer1_demand_series: cfg.l1_energy = ''%s'' non riconosciuto.', cfg.l1_energy);
end

%% --- 5. Sizing slot per slot ------------------------------------
N_demand = zeros(1, T_total);
l1log = struct( ...
    'lambda_nom',      lambda_nom, ...
    'N_cap',           N_cap_vec, ...
    'N_approx',        zeros(1, T_total), ...
    'Profit_opt',      zeros(1, T_total), ...
    'Power_total_opt', zeros(1, T_total), ...
    'Utility_max',     zeros(1, T_total), ...
    'Nstab',           zeros(1, T_total), ...
    'feasible',        false(1, T_total), ...
    'cap_active',      false(1, T_total));

n_last = NaN;
for t = 1:T_total
    out = layer1_sizing(lambda_t(t), alpha_L1, L1, N_cap_vec(t));

    l1log.feasible(t)   = out.feasible;
    l1log.cap_active(t) = out.cap_active;
    l1log.Nstab(t)      = out.Nstab;

    if out.feasible
        N_demand(t)             = out.N_opt;
        l1log.N_approx(t)       = out.N_approx;
        l1log.Profit_opt(t)     = out.Profit_opt;
        l1log.Power_total_opt(t)= out.Power_total_opt;
        l1log.Utility_max(t)    = out.Utility_max;
        n_last = out.N_opt;
    else
        % Stabilita' e budget energetico senza intersezione: zero-order
        % hold sull'ultimo dimensionamento valido. E' un dato di
        % progetto da riportare, non da nascondere (vedi report sotto).
        if isnan(n_last)
            error(['layer1_demand_series: primo slot gia'' infeasible ' ...
                   '(lambda = %.0f tasks/s, N_cap = %g, Nstab = %d). ' ...
                   'Abbassare i livelli di lambda in cfg.phases.'], ...
                   lambda_t(t), N_cap_vec(t), out.Nstab);
        end
        N_demand(t)             = n_last;
        l1log.N_approx(t)       = NaN;
        l1log.Profit_opt(t)     = NaN;
        l1log.Power_total_opt(t)= NaN;
        l1log.Utility_max(t)    = NaN;
    end
end

N_demand = round(N_demand);

%% --- 6. Sintesi e diagnostica -----------------------------------
l1log.lambda_bar    = lambda_bar;
l1log.n_infeasible  = sum(~l1log.feasible);
l1log.n_cap_active  = sum(l1log.cap_active);
l1log.l1_energy     = cfg.l1_energy;
l1log.alpha_L1      = alpha_L1;
l1log.seed          = cfg.seed;
l1log.phases        = ph;

if cfg.verbose
    fprintf('=== LAYER 1 -> DOMANDA N(t) ===\n');
    fprintf('  Modalita'' cap energetico : %s', cfg.l1_energy);
    if strcmpi(cfg.l1_energy, 'lambda_bar')
        fprintf('  (lambda_bar = %.0f tasks/s -> N_cap = %d)', ...
            lambda_bar, N_cap_vec(1));
    end
    fprintf('\n');
    fprintf('  alpha Layer 1            : %.2f\n', alpha_L1);
    fprintf('  lambda [tasks/s]         : min %.0f | media %.0f | max %.0f\n', ...
        min(lambda_t), mean(lambda_t), max(lambda_t));
    fprintf('  N_demand [VM]            : min %d | media %.1f | max %d\n', ...
        min(N_demand), mean(N_demand), max(N_demand));
    % Diagnostica sulla capacita' TIPICA (media), non sul cap N_VM_cap
    % (che e' sul massimo, vedi layer1_params.m): confrontare la domanda
    % media col caso migliore nasconderebbe un unmet strutturale.
    N_vis_mean_cap = L1.n_max * L1.S_vis_mean;
    fprintf('  Capacita'' visibile media  : %d VM (n_max * S_vis_mean)\n', N_vis_mean_cap);
    if mean(N_demand) > N_vis_mean_cap
        warning(['N_demand medio (%.1f) supera la capacita'' visibile media (%d): ' ...
                 'unmet strutturale nel Block 2.'], mean(N_demand), N_vis_mean_cap);
    end
    fprintf('  Slot infeasible          : %d su %d\n', l1log.n_infeasible, T_total);
    fprintf('  Slot con cap attivo      : %d su %d', l1log.n_cap_active, T_total);
    if l1log.n_cap_active == 0 && ~strcmpi(cfg.l1_energy, 'off')
        fprintf('  -> il vincolo energetico non morde:\n');
        fprintf('     il tradeoff e'' portato interamente dall''obiettivo.\n');
    else
        fprintf('\n');
    end
    if l1log.n_infeasible > 0
        warning(['%d slot senza dimensionamento ammissibile (zero-order hold ' ...
                 'sull''ultimo valido). Stabilita'' e budget energetico non si ' ...
                 'intersecano a quei lambda.'], l1log.n_infeasible);
    end
    fprintf('\n');
end

end
