function L1 = layer1_params(dt_step, p_base_val, p_standby, n_max_s, opts)
%% ================================================================
%  LAYER1_PARAMS - parametri del Layer 1 + normalizzazione globale
% ------------------------------------------------------------------
%  Costruisce la struct L1 consumata da layer1_sizing.m, DERIVANDO la
%  fisica dallo scenario e dai parametri del Layer 2 invece di
%  ripeterla. Ogni numero ha una sola sorgente di verita':
%
%    - S_pool, S_vis_max/mean, P_avg  <- scenario_data.mat (dato di scenario)
%    - P_base, P_idle        <- parametri Layer 2 (p_base_val, p_standby)
%    - n_max                 <- n_max_s del Layer 2
%
%  In questo modo i disallineamenti che c'erano fra layer1_VM.m e il
%  Block 2 (P_harvesting inventato, P_base a 170 contro 177 W,
%  S_pool hardcoded) non possono piu' ripresentarsi.
% ------------------------------------------------------------------
%  INPUT
%    dt_step    : [s] passo di campionamento del Layer 2
%    p_base_val : [Wh/slot] housekeeping per satellite (Layer 2)
%    p_standby  : [Wh/slot] consumo statico di una VM (Layer 2)
%    n_max_s    : [#] VM massime per satellite (Layer 2)
%    opts       : (opzionale) struct di override, per il test di
%                 regressione contro la versione pre-refactor:
%                   .S_pool .S_vis_max .S_vis_mean .P_avg .P_base .P_idle .verbose
%
%  OUTPUT
%    L1 : struct con parametri fisici, economici, di coda e le quattro
%         costanti di normalizzazione globale.
%% ================================================================

if nargin < 5, opts = struct(); end
verbose = ~isfield(opts, 'verbose') || opts.verbose;

%% --- 1. Dati di scenario (obbligatori) --------------------------
% Lettura obbligatoria, NON try/catch: il try/catch della versione
% precedente mascherava silenziosamente il disallineamento di S_pool
% quando scenario_data.mat non era nella cwd.
if ~isfile('scenario_data.mat')
    error(['layer1_params: scenario_data.mat assente nella cwd (%s).\n' ...
           'Il Layer 1 deriva S_pool, S_vis_max/mean e P_avg dallo scenario: ' ...
           'generarlo prima eseguendo NEWE0_MPC_Block2_reduced_visibility.'], pwd);
end

ds = load('scenario_data.mat', 'V', 'H_profile_real', 'S_pool', 'root_idx', ...
          'dt_step', 'H_max_val');

if ds.dt_step ~= dt_step
    error('layer1_params: dt_step incoerente (scenario %g s, Layer 2 %g s).', ...
        ds.dt_step, dt_step);
end

% Il ROOT (riga root_idx) e' il nodo di raccolta, escluso dall'allocazione
% VM esattamente come fa il Block 2 (V_pool = V(2:end,:)).
pool_rows      = setdiff(1:size(ds.V,1), ds.root_idx);
V_pool         = ds.V(pool_rows, :);
H_profile_pool = ds.H_profile_real(pool_rows, :);

L1.S_pool = ds.S_pool;                                     % budget energetico

% Due grandezze distinte, entrambe misurate sullo scenario:
%   S_vis_max  -> limite superiore dello spazio di ricerca di N_VM (cap
%                 "mai superabile in nessun istante"). Coerente con la
%                 decisione di non imporre la capacita' visibile come
%                 vincolo di Layer 1: quella la gestisce lo slack del
%                 Block 2. Usare la media reintrodurrebbe il vincolo
%                 dalla porta di servizio.
%   S_vis_mean -> SOLO diagnostico (confronto domanda vs capacita'
%                 tipica in layer1_demand_series). Non entra nel cap.
L1.S_vis_max  = round(max(sum(V_pool, 1)));
L1.S_vis_mean = round(mean(sum(V_pool, 1)));
L1.n_max      = n_max_s;

%% --- 2. Fisica: consumi dal Layer 2, harvesting dallo scenario ---
% Conversione Wh/slot -> W: P = E * 3600/dt_step
L1.P_base = p_base_val * 3600 / dt_step;
L1.P_idle = p_standby  * 3600 / dt_step;

% Potenza media effettivamente raccolta per satellite. Incorpora sia
% H_max_val sia il duty cycle di illuminazione reale calcolato da
% eclipseStatus nel generatore di scenario. Sostituisce il prodotto
% P_harvesting*p_harvesting, che erano due numeri assunti.
L1.P_avg  = mean(H_profile_pool, 'all') * 3600 / dt_step;
P_peak    = ds.H_max_val * 3600 / dt_step;
duty_impl = L1.P_avg / P_peak;

%% --- 3. Override per il test di regressione ---------------------
for f = {'S_pool', 'S_vis_max', 'S_vis_mean', 'P_avg', 'P_base', 'P_idle'}
    if isfield(opts, f{1})
        L1.(f{1}) = opts.(f{1});
    end
end

L1.N_VM_cap = L1.n_max * L1.S_vis_max;

%% --- 4. Parametri invariati dal Layer 1 originale ---------------
% --- Processing ---
L1.r_vm   = 8;                % parallel workers (core) PER VM
L1.f_core = 3.2*1e9;          % [Hz] CPU frequency
c_min     = 0.1*1e9;
c_max     = 0.3*1e9;
c_mean    = (c_min+c_max)/2;
c_dev     = (c_max-c_min)/sqrt(12);
L1.tau_p  = c_mean/L1.f_core;
L1.sigma_p= c_dev/L1.f_core;

% --- Economics ---
tot_users  = 48000;
L1.kappa0  = tot_users * 30 * 12 / (365*24*3600);  % [EUR/s] leasing fisso
L1.kappa1  = 196 * 12 * 30 / (365*24*3600);        % [EUR/s] leasing PER VM
                                                    % (valore ereditato dalla
                                                    % versione per-satellite,
                                                    % da ricalibrare)
L1.p_task  = 0.003;                                 % [EUR/task]

% --- Consumo dinamico ---
L1.k_p = 5*1e-28;             % coefficiente di capacitanza

% --- Delay budget ---
Delay_max               = 0.15;   % [s]
sat_communication_delay = 0.05;   % [s]
L1.Dqueue = Delay_max - L1.tau_p - sat_communication_delay;
if L1.Dqueue <= 0
    error('layer1_params: delay budget negativo (Dqueue = %g s).', L1.Dqueue);
end

% --- Range di sweep, condiviso fra analisi e workflow ---
L1.LambdaVET = 200:1:1600;    % [tasks/s]

%% --- 5. Normalizzazione globale ---------------------------------
% Va calcolata UNA VOLTA SOLA e riusata per tutti gli slot: se si
% rinormalizzasse per slot, Utility non sarebbe confrontabile nel
% tempo e la traiettoria N_demand(t) risulterebbe incoerente.
% Il cap qui e' quello per-Lambda, come nella versione originale:
% definisce l'estensione del set ammissibile su cui si normalizza.
Profit_all   = [];
PowerVar_all = [];

for Lambda = L1.LambdaVET
    N_VM = (1:L1.N_VM_cap).';

    rho   = (Lambda * L1.tau_p) ./ (L1.r_vm .* N_VM);
    Nstab = floor(Lambda .* L1.tau_p ./ L1.r_vm) + 1;

    Ewq  = inf(size(N_VM));
    Cs2  = (L1.sigma_p / L1.tau_p)^2;
    expo = sqrt(2*(L1.r_vm+1)) - 1;

    idx_ok = (rho > 0) & (rho < 1);
    Ewq(idx_ok) = ((1+Cs2)/2) .* (rho(idx_ok).^expo) ./ ((L1.r_vm/L1.tau_p) .* (1-rho(idx_ok)));

    P_ok = zeros(size(N_VM));
    idx_p = isfinite(Ewq) & (Ewq > 0);
    P_ok(idx_p) = 1 - exp(-L1.Dqueue ./ Ewq(idx_p));
    P_ok = min(1, max(0, P_ok));

    T_eff   = Lambda .* P_ok;
    Revenue = L1.p_task .* T_eff;
    Cost    = L1.kappa0 + L1.kappa1 .* N_VM;
    Profit  = Revenue - Cost;

    Power_dynamic = Lambda * L1.tau_p * L1.k_p * (L1.f_core^3);
    Power_var     = N_VM .* L1.P_idle + Power_dynamic;

    N_cap     = layer1_energy_cap(Lambda, L1);
    feas_prof = (N_VM >= Nstab) & (N_VM <= N_cap);

    Profit_all   = [Profit_all;   Profit(feas_prof)];       %#ok<AGROW>
    PowerVar_all = [PowerVar_all; Power_var(feas_prof)];    %#ok<AGROW>
end

if isempty(Profit_all)
    error(['layer1_params: set ammissibile vuoto su tutto LambdaVET. ' ...
           'Stabilita'' e budget energetico non hanno intersezione: ' ...
           'controllare P_avg (%.1f W), P_base (%.1f W), S_pool (%d).'], ...
           L1.P_avg, L1.P_base, L1.S_pool);
end

L1.P_min_global = min(Profit_all);
L1.P_max_global = max(Profit_all);
L1.E_min_global = min(PowerVar_all);
L1.E_max_global = max(PowerVar_all);

%% --- 6. Report --------------------------------------------------
if verbose
    fprintf('\n=== LAYER 1 - PARAMETRI DERIVATI DALLO SCENARIO ===\n');
    fprintf('  S_pool (budget energetico) : %d satelliti\n', L1.S_pool);
    fprintf('  S_vis max (cap spazio ric.): %d satelliti visibili -> N_VM_cap = %d\n', ...
        L1.S_vis_max, L1.N_VM_cap);
    fprintf('  S_vis media (solo report)  : %d satelliti visibili\n', L1.S_vis_mean);
    fprintf('  P_base                     : %.1f W  (da p_base_val = %.3f Wh/slot)\n', ...
        L1.P_base, p_base_val);
    fprintf('  P_idle                     : %.1f W  (da p_standby  = %.3f Wh/slot)\n', ...
        L1.P_idle, p_standby);
    fprintf('  P_peak harvesting          : %.1f W  (da H_max_val  = %.2f Wh/slot)\n', ...
        P_peak, ds.H_max_val);
    fprintf('  P_avg  harvesting          : %.1f W  (duty cycle implicito = %.3f)\n', ...
        L1.P_avg, duty_impl);
    fprintf('  Budget VM disponibile      : %.0f W = S_pool*(P_avg - P_base)\n', ...
        L1.S_pool*(L1.P_avg - L1.P_base));
    fprintf('\n=== NORMALIZZAZIONE GLOBALE ===\n');
    fprintf('  Profit range      : [%f , %f]\n', L1.P_min_global, L1.P_max_global);
    fprintf('  Power (var) range : [%f , %f]\n', L1.E_min_global, L1.E_max_global);
    fprintf('  Overhead fisso escluso dalla normalizzazione: S_pool*P_base = %.1f W\n\n', ...
        L1.S_pool*L1.P_base);
end

end
