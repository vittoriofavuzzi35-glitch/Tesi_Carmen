% % This section solves the conflict in the 'export' call (native toolbox vs
% % gurobi)
% restoredefaultpath
% rehash toolboxcache
% 
% addpath(genpath('C:\Program Files\MATLAB\R2025b\toolbox\yalmip'))
% addpath('C:\gurobi1302\win64\matlab')
% rehash

%% ================================================================
%  MPC - BLOCK 2: VM allocation
%  Solver: YALMIP + Gurobi
%
%   - Il MIQP viene ricostruito e risolto AD OGNI TIMESLOT solo 
%     sui satelliti EFFETTIVAMENTE VISIBILI in quel momento (funzione
%     solve_mpc_reduced_step.m), usando optimize().
%     Motivazione: la maggior parte delle variabili intere sarebbe
%     comunque forzata/scoperta = 0 dal solver (spreco di B&B), e il
%     termine di fairness J_DoD calcolato su tutti gli 80 satelliti
%     non rappresenta correttamente il problema fisico di quello
%     specifico timeslot (fairness ha senso solo tra i satelliti su
%     cui si sta davvero decidendo in quello step).
%   - I satelliti NON visibili in un dato timeslot restano comunque
%     fisicamente presenti: la loro energia evolve (harvesting +
%     consumo baseline/standby) fuori dal solver, e la loro `r`
%     (VM residenti) viene aggiornata con una formula deterministica
%     equivalente al vincolo (C6) del modello completo (puo' solo
%     ridursi mentre il satellite resta fuori visibilita', perche'
%     una riduzione di r non ha mai costo di boot).
%   - Viene introdotto il concetto di deficit: se i satelliti in visibilità
%     non sono in grado di soddisfare la richiesta, piuttosto che gestire
%     il problema come "Infeasible", viene dichiarata la capacità residua
%     non soddisfatta.
%
%  Struttura:
%    Section 1   - System parameters
%    Section 2   - Caricamento/generazione dati di scenario (V, H reali)
%    Section 3   - Demand signal N(t) dal Layer 1
%    Section 4   - Inizializzazione
%    Section 5   - YALMIP/Gurobi settings + struct parametri statici
%    Section 6   - MPC loop (per-step reduced MIQP)
%    Section 6bis- Round-robin baseline (con visibilita' dinamica)
%    Section 6ter- Metriche di confronto
%    Section 7   - Post-processing & plots
%    Section 8   - Raccordo end-to-end Layer 1 -> Layer 2
%
%  Funzioni associate:
%    - generate_scenario_data_multishell.m   (scenario: V, H)
%    - layer1_params.m / layer1_demand_series.m / layer1_sizing.m  (Layer 1)
%    - solve_mpc_exact_emax.m                (MIQP per-step)
%
%  QUESTO FILE E' L'UNICA SORGENTE DI VERITA' per T_sim, Hp, dt_step e per
%  tutti i parametri di simulazione: e' self-contained (genera lo scenario,
%  invoca il Layer 1, simula MPC/greedy/RR e produce tutte le figure).
%  Non esiste uno script orchestratore che li ridefinisca: averne due
%  causava divergenze silenziose, perche' il 'clear all' qui sotto azzera
%  qualunque valore impostato dall'esterno.
%  Lo studio di ablation del vincolo energetico di Layer 1 vive invece in
%  layer1_ablation.m, eseguibile per conto suo in pochi secondi (richiede
%  solo scenario_data.mat, non il MIQP).
% ================================================================

clear all; clc; close all;

%% --- Guardia sulla working directory ----------------------------
% Il progetto contiene copie omonime piu' vecchie di questo file, di
% generate_scenario_data_multishell.m e di scenario_data.mat in altre
% cartelle: con cwd sbagliata MATLAB risolve il file errato senza
% segnalare nulla.
[~, here_dir] = fileparts(pwd);
if ~strcmp(here_dir, 'VS')
    error(['Eseguire da NOPILOT/VS (cwd attuale: %s).\n' ...
           'Altrove MATLAB risolverebbe copie piu'' vecchie degli stessi file.'], pwd);
end

%% ================================================================
%  SECTION 1 - SYSTEM PARAMETERS
% ================================================================

T_sim   = 120;       % BASELINE DI REGRESSIONE (era 1440)
Hp      = 30;
dt_step = 60;



%NEW PAR mirroring layer 1.

%% PARAMETER DRAFT (risultati consegnati)
% N.B. qui sono espressi in Wh, quindi si la conversione P*dt_step/3600
% --- Batteria e harvesting (rapporti conservati) ---
% E_max_val  = 270;     % ~17 slot di autonomia a pieno carico in eclisse
% E_min_val  = 14;      % 0.05 * E_max
% E0_val     = 190;     % 0.70 * E_max
% H_max_val  = 7;
% 
% p_vm       = 1.5;
% p_standby  = 0.7;
% 
% p_base_val = 4.0;


%% PARAMETER MIRRORING THE DRAFT WITH LAYER 1 CONTAMINATION

% E_max_val  = 200;
% E_min_val  = 10;
% E0_val     = 140;
% H_max_val  = 7;     % ~0.035*E_max -> ~570 W di picco pannello


%% NEW PARAMETER (REALITY CHECK)

load('warm_E0.mat', 'E0_MPC_new', 'E0_gr_new', 'E0_rr_new');
E_max_val  = 1100;
E_min_val  = 550; %in genere il DoD max consentito è circa 30% per preservare vita utile, ma ora mi tengo piu larga
%E0_val     = 1045; % ~95% SoC, punto operativo realistico --> PROVA E0
%"regime"

H_max_val  = 6.5;     % ~0.035*E_max -> ~570 W di picco pannello


% --- Consumi (da fisica Layer 1, dt=60s) ---
p_base_val = 2.95;   % Pbase  = 80 W --> 1.33. 120 W --> 2
p_standby  = 1.333;   % Pidle  = 80 W
% p_vm NON e' piu' una costante qui: prima del raccordo Layer1->Layer2 non
% c'era modo di sapere quale rho assegnare a una VM attiva, quindi si
% fissava rho=0.7 a mano (Pvm = Pidle + 0.7*Pactive = 80 + 0.7*130 = 171 W).
% Ora che N_demand(t)/lambda_t(t) sono prodotti dal Layer 1 (Section 3),
% rho(t) e' ricavabile dalla stessa decisione di sizing e p_vm diventa una
% serie temporale p_vm_t (definita in Section 3, dopo layer1_demand_series).

n_max_s = 5;
w       = 3;

alpha       = 2.0;
beta        = 1.0;
gamma       = 0.45;
C_boot      = 1.5; %prima 0.75, ho alzato per avere piu peso visto che ci sono tantissime soluzioni equivalenti. Capire come dimensionare
W_deficit   = 50;
w_standby   = 0.6;   % peso dedicato allo standby in eccesso (r-n oltre il
                      % minimo di finestra w); vedi derivazione del bound
                      % teorico in solve_mpc_reduced_step_v2.m
w_short = 1e3; %10*nrm*550;
%% ================================================================
%  SECTION 2 - CARICAMENTO/GENERAZIONE DATI DI SCENARIO (V, H reali)
% ================================================================

need_regen = true;
if isfile('scenario_data.mat')
    d = load('scenario_data.mat', 'T_sim', 'Hp', 'dt_step', 'H_max_val');
    if isequal(d.T_sim, T_sim) && isequal(d.Hp, Hp) && ...
       isequal(d.dt_step, dt_step) && isequal(d.H_max_val, H_max_val)
        need_regen = false;
    end
end

if need_regen
    fprintf('scenario_data.mat assente o non allineato: rigenero da toolbox...\n');
    generate_scenario_data_multishell(T_sim, Hp, dt_step, H_max_val, [], [], false);
end

load('scenario_data.mat', 'V', 'H_profile_real', 'S_pool', 'root_idx', 'T_total', 'plane_id_pool');

S               = S_pool;                   % il ROOT resta escluso dall'allocazione VM
pool_rows       = setdiff(1:size(V,1), root_idx);
V_pool          = V(pool_rows, :);          % [S x T_total], 0/1 dinamico
H_profile_pool  = H_profile_real(pool_rows, :); % [S x T_total], Wh/slot reale

if T_total ~= T_sim + Hp
    error('Disallineamento T_total tra scenario_data.mat e Block 2 (T_sim+Hp).');
end

E_max  = E_max_val * ones(S,1);
E_min  = E_min_val * ones(S,1);
%E0     = E0_val    * ones(S,1);
p_base = p_base_val * ones(S,1);

% --- Coerenza del warm start con lo scenario corrente ------------
% warm_E0.mat e' caricato in Section 1, prima che S e E_min/E_max siano
% noti, e non e' legato in alcun modo allo scenario che lo ha prodotto.
% Il caso silenzioso e' S invariato ma orbite/eclissi diverse: lo stato
% warm del satellite i apparterrebbe alla storia di un altro satellite.
% Inoltre E_cur > E_max invaliderebbe la derivazione del big-M M1 in
% solve_mpc_exact_emax.m, che assume E(:,k) <= E_max.
for wname = {'E0_MPC_new', 'E0_gr_new', 'E0_rr_new'}
    wv = eval(wname{1});
    assert(numel(wv) == S, ...
        ['warm_E0.mat: %s ha %d elementi ma lo scenario ha S=%d satelliti.\n' ...
         'Rigenerare warm_E0.mat per questo scenario.'], wname{1}, numel(wv), S);
    assert(all(wv >= E_min_val - 1e-9) && all(wv <= E_max_val + 1e-9), ...
        ['warm_E0.mat: %s esce da [E_min, E_max] = [%g, %g] (range trovato [%g, %g]).\n' ...
         'Rigenerare warm_E0.mat: un E0 fuori range invalida il big-M del solver.'], ...
         wname{1}, E_min_val, E_max_val, min(wv), max(wv));
end
clear wname wv

fprintf('Visibilita'' media pool = %.2f su %d satelliti (min=%d, max=%d)\n', ...
    mean(sum(V_pool,1)), S, min(sum(V_pool,1)), max(sum(V_pool,1)));

%% ================================================================
%  SECTION 3 - DEMAND SIGNAL  N(t)  from Block 1  [LAYER 1]
% ================================================================
%  Non piu' un AR(1) sintetico: N_demand e' ora prodotto dal Layer 1
%  (dimensionamento del numero di nodi computazionali) a partire dal
%  traffico aggregato lambda(t).
%
%  Catena:  lambda(t)  --[Poisson a tratti]-->  layer1_sizing
%           --[coda M/G/r_vm + tradeoff profitto/energia]-->  N_demand(t)
%
%  Deve stare DOPO la Section 2: il Layer 1 deriva S_pool, S_vis_max/mean e
%  P_avg da scenario_data.mat, e P_base/P_idle dai parametri di
%  Section 1 (unica sorgente di verita' per la fisica dei consumi).
%
%  I vecchi N_min / N_max_feasible sono spariti: il clip a [8,30] era
%  parte del placeholder, la banda ora la determina il Layer 1.

alpha_L1 = 0.5;      % peso profitto/energia del Layer 1 (era alpha_ref)

L1 = layer1_params(dt_step, p_base_val, p_standby, n_max_s);

% I livelli di lambda devono restare DENTRO L1.LambdaVET (200..1600), che
% e' il range su cui sono calibrate le costanti di normalizzazione globale
% P_min/P_max/E_min/E_max_global: fuori da li' Profit_norm e Power_norm
% vengono estrapolati oltre [0,1] e il tradeoff alpha risulta alterato
% proprio nel regime di picco. layer1_demand_series lo verifica con un
% assert. Il picco pomeridiano e' tenuto nettamente sopra le altre fasce
% perche' sia la fascia dominante del profilo diurno.
cfg_L1 = struct( ...
    'seed',      42, ...
    'l1_energy', 'lambda_bar', ...   % 'lambda_t' | 'off' per l'ablation
    'phases',    [ 0,  6,  500; ...  % notte
                   6, 12, 1100; ...  % mattina
                  12, 18, 1550; ...  % pomeriggio (picco)
                  18, 24,  800]);    % sera

[N_demand, lambda_t, l1log] = layer1_demand_series(T_total, dt_step, alpha_L1, L1, cfg_L1);

assert(numel(N_demand) == T_total, 'N_demand deve avere T_total elementi.');
assert(all(isfinite(N_demand)) && all(N_demand >= 1), 'N_demand non valido.');

% --- p_vm(t): potenza di una VM attiva, derivata dal rho implicito -----
% nella decisione di sizing del Layer 1 per quello slot, al posto del
% vecchio rho=0.7 fissato a mano (vedi Section 1). Stessa formula di
% P_computing del Layer 1 (layer1_sizing.m), valutata a rho(t):
%   rho(t)  = Lambda(t)*tau_p / (r_vm*N_demand(t))
%   P_vm(t) = P_idle + rho(t)*r_vm*k_p*f_core^3
%           = P_idle + Lambda(t)*tau_p*k_p*f_core^3 / N_demand(t)   (r_vm si cancella)
% Convertito da W a Wh/slot (*dt_step/3600) per restare nell'unita' di
% p_standby/p_base_val.
%
% IMPORTANTE (a differenza di H_profile_pool/V_pool): p_vm_t va indicizzato
% SOLO all'istante di decisione corrente t, mai su t+1..t+Hp-1. Il Layer 1
% di questa versione STIMA la domanda corrente, non la PREVEDE: indicizzare
% p_vm_t nel futuro dentro l'orizzonte del MIQP/greedy presupporrebbe un
% Layer 1 previsionale che non esiste. E' definito su tutto T_total solo
% perche' lambda_t/N_demand lo sono (e servono comunque, congelati a t,
% per il bookkeeping energetico realizzato -- vedi Section 6/6bis/6bis-2);
% non e' un lookahead da consumare, a differenza di H_hor_t/V_hor_t (che
% sono propagazione orbitale deterministica, nota in anticipo per
% costruzione, non previsione di traffico).
rho_t  = lambda_t .* L1.tau_p ./ (L1.r_vm .* N_demand);
p_vm_t = (L1.P_idle + rho_t .* L1.r_vm .* L1.k_p .* L1.f_core^3) * dt_step/3600;   % [1 x T_total], Wh/slot

% Sanity check: N(t)*p_vm(t) deve riprodurre Power_var(t) del Layer 1
% (S_pool*P_base escluso, e' l'overhead fisso) entro tolleranza numerica -
% se questo fallisce, i due layer sono disallineati silenziosamente.
Power_var_W_check = N_demand .* (L1.P_idle + rho_t .* L1.r_vm .* L1.k_p .* L1.f_core^3);
Power_var_W_L1     = N_demand .* L1.P_idle + lambda_t .* L1.tau_p .* L1.k_p .* L1.f_core^3;
assert(max(abs(Power_var_W_check - Power_var_W_L1)) < 1e-6, ...
    'p_vm_t disallineato da Power_var del Layer 1: controllare la derivazione di rho_t.');

%% ================================================================
%  SECTION 4 - STATE AND LOG INITIALISATION
% ================================================================

%E_cur   = E0;
E_cur = E0_MPC_new;
n_prev  = zeros(S, 1);
r_prev  = zeros(S, 1);
n_hist  = zeros(S, w-1);

n_log   = zeros(S, T_sim);
r_log   = zeros(S, T_sim);
E_log   = zeros(S, T_sim + 1);
DoD_log = zeros(S, T_sim + 1);

E_log(:, 1)   = E_cur;
DoD_log(:, 1) = 1 - E_cur ./ E_max;

J_log          = zeros(1, T_sim);
J_DoD_log      = zeros(1, T_sim);
J_boot_log     = zeros(1, T_sim);
J_energy_log   = zeros(1, T_sim);
J_unmet_log    = zeros(1, T_sim);
J_waste_log    = zeros(1, T_sim);   % e_waste risolto dal MIQP (entro l'orizzonte, k=1..Hp)
J_short_log    = zeros(1, T_sim);   % e_short risolto dal MIQP (entro l'orizzonte, k=1..Hp)
J_standby_log  = zeros(1, T_sim);   % r-n in eccesso risolto dal MIQP (entro l'orizzonte, k=1..Hp)
J_DoD_n_log    = zeros(1, T_sim);
J_boot_n_log   = zeros(1, T_sim);
J_energy_n_log = zeros(1, T_sim);

waste_log     = zeros(1, T_sim);
underflow_log = zeros(1, T_sim);
unmet_log     = zeros(1, T_sim);
S_t_log       = zeros(1, T_sim);   % dimensione effettiva del MIQP risolto ad ogni step
solver_status = zeros(1, T_sim);

% Diagnostica di salute della formulazione exact-E_max, restituita in dg
% dal solver. Vanno preallocati come tutti gli altri: sono scritti solo
% nel ramo S_t > 0, quindi con uno slot a visibilita' nulla resterebbero
% piu' corti di T_sim (index out of bounds nelle medie su idx_dec) o con
% buchi a zero mediati dentro la statistica.
proj_err_log   = zeros(1, T_sim);
sat_frac_log   = zeros(1, T_sim);
fix_frac_log   = zeros(1, T_sim);
solvertime_log = zeros(1, T_sim);

% Grandezze FISICHE di waste/short restituite dal solver (Wh reali).
% J_waste_log/J_short_log sono invece normalizzati e adimensionali.
waste_Wh_log = zeros(1, T_sim);
short_Wh_log = zeros(1, T_sim);


%% ================================================================
%  SECTION 5 - YALMIP / GUROBI SETTINGS + STRUCT PARAMETRI STATICI
% ================================================================

ops = sdpsettings( ...
    'solver', 'gurobi', ...
    'verbose', 0, ...               
    'gurobi.TimeLimit', 60, ...     
    'gurobi.MIPGap', 1e-3, ...
    'gurobi.Presolve', 2, ...
    'gurobi.Threads', 1, ...
    'gurobi.Seed', 0);

% Parametri statici passati a solve_mpc_reduced_step ad ogni chiamata.
% E_min, E_max, p_base vengono ritagliati sui soli indici visibili
% (vis_idx) prima di ogni chiamata, quindi non sono qui. p_vm NEMMENO:
% e' ora time-varying (p_vm_t, Section 3) e viene assegnato per-slot come
% p_call.p_vm = p_vm_t(t:t+Hp-1) subito prima di ogni chiamata al solver.
p = struct( ...
    'p_standby', p_standby, ...
    'n_max_s', n_max_s, 'w', w, 'Hp', Hp, ...
    'C_boot', C_boot, ...
    'alpha', alpha, 'beta', beta, 'gamma', gamma, 'W_deficit', W_deficit, 'ops', ops, 'w_short', w_short, ...
    'w_standby', w_standby);


%% ================================================================
%  SECTION 6 - MPC LOOP (per-step reduced MIQP)
% ================================================================
%  Lo stato iniziale e' gia' stato impostato in Section 4; qui si ri-seeda
%  soltanto, per rendere il loop riproducibile indipendentemente da quante
%  estrazioni casuali abbia consumato il Layer 1 in Section 3.
%  (Oggi ne' questo loop ne' greedy/RR estraggono numeri casuali e Gurobi
%  non ha un Seed forzato: i tre schemi sono deterministici. Il re-seed
%  resta come garanzia se in futuro venisse introdotto un elemento
%  stocastico dentro il loop.)

fprintf('\n=== MPC: simulazione ===\n');
rng(42);

for t = 1:T_sim

    vis_idx    = find(V_pool(:,t) == 1);
    nonvis_idx = setdiff((1:S)', vis_idx);
    S_t        = numel(vis_idx);
    S_t_log(t) = S_t;

    n_val = zeros(S,1);
    r_val = zeros(S,1);

    if S_t == 0
        JDoD = 0; Jboot = 0; Jenergy = 0; Junmet = 1; Jwaste = 0; Jshort = 0; Jstandby = 0; errcode = 0;
    else
        H_hor_t = H_profile_pool(vis_idx, t : t+Hp-1);
        % SCELTA DI MODELLO (voluta): l'orizzonte e' ristretto ai satelliti
        % visibili A t, quindi i satelliti che entrano in visibilita' DOPO
        % non compaiono nel problema. L'insieme utilizzabile si riduce con k
        % e parte del vantaggio dell'anticipazione va persa - e' il prezzo
        % accettato del MIQP ridotto. Conseguenza da tenere presente nella
        % lettura dei risultati: def_min (in solve_mpc_exact_emax) risulta
        % sovrastimato per k grande, quindi il deficit lontano nell'orizzonte
        % pesa meno di quanto W_deficit lascerebbe supporre.
        V_hor_t = V_pool(vis_idx, t : t+Hp-1);

        p_call = p;
        p_call.E_min  = E_min(vis_idx);
        p_call.E_max  = E_max(vis_idx);
        p_call.p_base = p_base(vis_idx);
        % Congelato al valore dell'istante di decisione t, ripetuto su
        % tutto l'orizzonte -- NON usare p_vm_t(t:t+Hp-1). Il Layer 1 di
        % questa versione STIMA la domanda corrente, non la PREVEDE:
        % usare rho futuro dentro il MIQP presupporrebbe che il Layer 1
        % sappia gia', al momento del provisioning per t, la domanda
        % degli slot t+1..t+Hp-1. Nello scenario sintetico quei valori
        % esistono (lookahead di T_total), ma usarli sarebbe un leak di
        % informazione futura non prevista dal framework. Stessa logica
        % di N_t*ones(1,Hp) nel solver (target di deficit congelato).
        p_call.p_vm   = p_vm_t(t)*ones(1, Hp);


        [n_sub, r_sub, JDoD, Jboot, Jenergy, Junmet, Jwaste, Jshort, Jstandby, errcode, dg] = solve_mpc_exact_emax( ...
            E_cur(vis_idx), n_prev(vis_idx), r_prev(vis_idx), n_hist(vis_idx,:), ...
            H_hor_t, V_hor_t, N_demand(t), p_call);


        proj_err_log(t)  = dg.proj_err;
        sat_frac_log(t)  = dg.sat_frac;
        fix_frac_log(t)  = dg.frac_fixed;
        solvertime_log(t)= dg.solvertime;
        waste_Wh_log(t)  = dg.waste_Wh;   % grandezze fisiche, non normalizzate
        short_Wh_log(t)  = dg.short_Wh;

        n_candidate = round(n_sub(:,1));
        r_candidate = round(r_sub(:,1));
        has_incumbent = ~any(isnan(n_candidate)) && ~any(isnan(r_candidate));
        
        if errcode == 0 || (errcode == 3 && has_incumbent)
            n_val(vis_idx) = max(0, min(n_max_s, n_candidate));
            r_val(vis_idx) = max(n_val(vis_idx), min(n_max_s, r_candidate));
            if errcode == 3
                warning('t=%3d | Time limit (gap non chiuso), uso incumbent su S_t=%d.', t, S_t);
            end
        else
            warning('t=%3d | Solver issue (code %d), nessun incumbent. Riuso allocazione precedente.', ...
                t, errcode);
            n_val = n_prev;
            r_val = r_prev;
        end
    end

    if ~isempty(nonvis_idx)
        % n_val viene dal solver solo su vis_idx; nel ramo di fallback
        % sopra e' pero' l'INTERO n_prev, che puo' contenere VM su
        % satelliti ora fuori visibilita'. Azzerarle e' obbligatorio prima
        % di calcolare unmet: altrimenti la simulazione farebbe girare VM
        % su satelliti non raggiungibili, le addebiterebbe a p_vm invece
        % che a p_standby, e SOTTOSTIMEREBBE la domanda non servita.
        n_val(nonvis_idx) = 0;
        if w > 1
            r_val(nonvis_idx) = max(n_hist(nonvis_idx, :), [], 2);
        else
            r_val(nonvis_idx) = 0;
        end
    end

    unmet_log(t)   = max(0,N_demand(t) - sum(n_val));
    solver_status(t) = errcode;

    J_DoD_log(t)      = JDoD;
    J_boot_log(t)     = Jboot;
    J_energy_log(t)   = Jenergy;
    J_unmet_log(t)    = Junmet;
    J_waste_log(t)    = Jwaste;
    J_short_log(t)    = Jshort;
    J_standby_log(t)  = Jstandby;

    J_log(t) = alpha*J_DoD_log(t) + beta*J_boot_log(t) + gamma*J_energy_log(t) + W_deficit*J_unmet_log(t)+ w_short*J_short_log(t) + w_standby*J_standby_log(t);
    H_t         = H_profile_pool(:, t);
    E_next_raw  = E_cur + H_t - p_vm_t(t)*n_val - p_standby*(r_val-n_val) - p_base;
    E_next      = max(E_min, min(E_max, E_next_raw));

    waste_log(t)     = sum(max(0, E_next_raw - E_max));
    underflow_log(t) = sum(max(0, E_min - E_next_raw));

    n_log(:, t)     = n_val;
    r_log(:, t)     = r_val;
    E_log(:, t+1)   = E_next;
    DoD_log(:, t+1) = 1 - E_next ./ E_max;

    E_cur  = E_next;
    n_prev = n_val;
    r_prev = r_val;
    if w > 1
        n_hist = [n_hist(:,2:end), n_val];
    end

    if mod(t, 1) == 0
        %fprintf('t=%3d | N=%2d | S_t=%2d | J=%.4f (DoD=%.4f boot=%.4f en=%.4f unmet=%.2f waste=%.4f short=%.4f standby=%.4f ) | E_mean=%.1f\n', t, N_demand(t), S_t, J_log(t), J_DoD_log(t), J_boot_log(t), J_energy_log(t), J_unmet_log(t), J_waste_log(t), J_short_log(t), J_standby_log(t), mean(E_next));
        fprintf('t=%3d | J=%.4f | aDoD=%.2e bBoot=%.2e gEn=%.2e Wunmet=%.2e wWaste=%.2e wShort=%.2e wSb=%.2e\n', ...
        t, J_log(t), alpha*J_DoD_log(t), beta*J_boot_log(t), gamma*J_energy_log(t), ...
        W_deficit*J_unmet_log(t), J_waste_log(t), w_short*J_short_log(t), w_standby*J_standby_log(t));
    end
end
fprintf('\n=== Simulation complete | Solver failures: %d/%d | Unmet totale: %.1f VM-slot ===\n', ...
        sum(solver_status ~= 0), T_sim, sum(unmet_log));
fprintf('Dimensione media MIQP risolto per step: %.1f satelliti (min=%d, max=%d) su %d totali\n', ...
        mean(S_t_log), min(S_t_log), max(S_t_log), S);

% NOTA SULLE UNITA': J_waste_log/J_short_log/J_standby_log sono NORMALIZZATI
% e adimensionali (divisi per nrm = S_t*Hp in solve_mpc_exact_emax). Sono
% medie per cella (satellite, slot), non energie: stamparli come "Wh" era
% sbagliato. Le grandezze fisiche corrispondenti arrivano da dg.waste_Wh /
% dg.short_Wh; lo standby in eccesso si ricava direttamente da r_log-n_log.
fprintf('Energia waste (entro orizzonte, MIQP)  totale: %.2f Wh\n', sum(waste_Wh_log));
fprintf('Energia short (entro orizzonte, MIQP)  totale: %.2f Wh\n', sum(short_Wh_log));
fprintf('Standby in eccesso (realizzato)        totale: %.2f VM-slot\n', ...
        sum(r_log - n_log, 'all'));
fprintf('Energia scartata per clamp a E_max (realizzata): %.2f Wh\n', sum(waste_log));
fprintf('Energia creata dal clamp a E_min (realizzata)  : %.2f Wh\n', sum(underflow_log));



%% ================================================================
%  SECTION 6quater - DIAGNOSTICA PER POOL ORBITALE
% ================================================================

pools   = unique(plane_id_pool);
n_pools = numel(pools);

T_warmup   = min(30, floor(T_sim/4));
idx_regime = (T_warmup+2):(T_sim+1);   % indici su DoD_log/E_log (colonne di stato)
idx_dec    = (T_warmup+1):T_sim;       % indici su n_log/unmet_log/V_pool (colonne di decisione)

fprintf('\n---- Salute formulazione exact (regime, slot %d-%d) ----\n', T_warmup, T_sim);
fprintf('proj_err   : max=%.2e  mediana=%.2e  | slot > 1e-6: %d/%d\n', ...
    max(proj_err_log(idx_dec)), median(proj_err_log(idx_dec)), ...
    sum(proj_err_log(idx_dec) > 1e-6), numel(idx_dec));
fprintf('frac_fixed : media=%.1f%%  min=%.1f%%  max=%.1f%%\n', ...
    100*mean(fix_frac_log(idx_dec)), 100*min(fix_frac_log(idx_dec)), 100*max(fix_frac_log(idx_dec)));
fprintf('sat_frac   : media=%.1f%%  min=%.1f%%  max=%.1f%%\n', ...
    100*mean(sat_frac_log(idx_dec)), 100*min(sat_frac_log(idx_dec)), 100*max(sat_frac_log(idx_dec)));
fprintf('solvertime : media=%.2fs  mediana=%.2fs  max=%.2fs  | slot >30s: %d\n', ...
    mean(solvertime_log(idx_dec)), median(solvertime_log(idx_dec)), ...
    max(solvertime_log(idx_dec)), sum(solvertime_log(idx_dec) > 30));
fprintf('errcode    : nonzero=%d/%d  (di cui code 3: %d)\n', ...
    sum(solver_status(idx_dec)~=0), numel(idx_dec), sum(solver_status(idx_dec)==3));
fprintf('\n========== DIAGNOSTICA PER POOL ORBITALE (regime, slot %d-%d) ==========\n', T_warmup, T_sim);

pool_stats = struct('pool_id', {}, 'n_sat', {}, 'dod_mean', {}, 'dod_std', {}, ...
                     'dod_range', {}, 'efc_mean', {}, 'n_mean', {}, 'util_mean', {}, 'vis_frac', {});

for pidx = 1:n_pools
    pid     = pools(pidx);
    sat_idx = find(plane_id_pool == pid);
    n_sat   = numel(sat_idx);

    DoD_sub = DoD_log(sat_idx, idx_regime);
    n_sub   = n_log(sat_idx, idx_dec);
    E_sub   = E_log(sat_idx, idx_regime);
    V_sub   = V_pool(sat_idx, idx_dec);

    dod_mean = mean(DoD_sub(:));
    dod_std  = std(DoD_sub(:));
    dod_range_per_sat = max(DoD_sub, [], 2) - min(DoD_sub, [], 2);

    % Equivalent full cycle count (stima): somma |ΔE| / (2*capacita'),
    % proxy standard di stress di ciclo batteria - piu' alto = piu' cicli subiti
    dE      = abs(diff(E_sub, 1, 2));
    cap_sub = E_max(sat_idx) - E_min(sat_idx);
    efc_per_sat = sum(dE, 2) ./ (2 * cap_sub);

    n_mean    = mean(n_sub(:));
    util_mean = n_mean / n_max_s;
    vis_frac  = mean(V_sub(:));

    fprintf('\nPool %d (n_sat=%d, vis_frac=%.2f):\n', pid, n_sat, vis_frac);
    fprintf('  DoD media=%.4f  std=%.4f  range_medio=%.4f\n', dod_mean, dod_std, mean(dod_range_per_sat));
    fprintf('  Equivalent full cycles medio: %.3f\n', mean(efc_per_sat));
    fprintf('  n medio=%.3f  utilizzo medio=%.1f%%\n', n_mean, 100*util_mean);

    k = numel(pool_stats) + 1;
    pool_stats(k).pool_id   = pid;
    pool_stats(k).n_sat     = n_sat;
    pool_stats(k).dod_mean  = dod_mean;
    pool_stats(k).dod_std   = dod_std;
    pool_stats(k).dod_range = mean(dod_range_per_sat);
    pool_stats(k).efc_mean  = mean(efc_per_sat);
    pool_stats(k).n_mean    = n_mean;
    pool_stats(k).util_mean = util_mean;
    pool_stats(k).vis_frac  = vis_frac;
end

%% ---- Correlazione deficit <-> mix di pool visibili ----

deficit_idx = idx_dec(unmet_log(idx_dec) > 0);

fprintf('\n--- Composizione pool nei %d/%d timeslot con domanda insoddisfatta ---\n', ...
        numel(deficit_idx), numel(idx_dec));
if ~isempty(deficit_idx)
    for pidx = 1:n_pools
        pid     = pools(pidx);
        sat_idx = find(plane_id_pool == pid);
        vis_frac_deficit = mean(V_pool(sat_idx, deficit_idx), 'all');
        fprintf('  Pool %d: frazione media satelliti visibili durante il deficit = %.2f (baseline periodo = %.2f)\n', ...
            pid, vis_frac_deficit, mean(V_pool(sat_idx, idx_dec), 'all'));
    end
else
    fprintf('  Nessun deficit nel periodo di regime.\n');
end

%% ---- Plot riepilogo per pool ----

figure('Name','Diagnostica per pool orbitale','NumberTitle','off','Position',[100 100 1100 800]);

pids      = [pool_stats.pool_id];
dod_means = [pool_stats.dod_mean];
dod_stds  = [pool_stats.dod_std];
efc_means = [pool_stats.efc_mean];
n_means   = [pool_stats.n_mean];
util_pct  = 100*[pool_stats.util_mean];

subplot(2,2,1);
bar(pids, dod_means); hold on;
errorbar(pids, dod_means, dod_stds, 'k.', 'LineWidth', 1);
xlabel('Pool'); ylabel('DoD media'); title('DoD media (+/- std) per pool'); grid on;

subplot(2,2,2);
bar(pids, efc_means);
xlabel('Pool'); ylabel('Equivalent full cycles'); title('Stress di ciclo batteria per pool'); grid on;

subplot(2,2,3);
bar(pids, n_means);
xlabel('Pool'); ylabel('n medio (VM allocate)'); title('Allocazione media per pool'); grid on;

subplot(2,2,4);
bar(pids, util_pct);
xlabel('Pool'); ylabel('Utilizzo medio [%]'); title('n / n_{max,s} medio per pool'); grid on;

exportgraphics(gcf, 'fig_diagnostica_pool.png', 'Resolution', 200);
%% ================================================================
%  SECTION 6bis - BASELINE: ROUND-ROBIN ALLOCATION (visibilita' dinamica)
% ================================================================

%E_rr = E0;
rng(42);   % stesso re-seed dell'MPC: i tre schemi partono dallo stesso stato del generatore
E_rr = E0_rr_new;
n_rr_log      = zeros(S, T_sim);
E_rr_log      = zeros(S, T_sim + 1);
DoD_rr_log    = zeros(S, T_sim + 1);
waste_rr_log  = zeros(1, T_sim);
unmet_rr_log  = zeros(1, T_sim);

E_rr_log(:,1)   = E_rr;
DoD_rr_log(:,1) = 1 - E_rr ./ E_max;

rr_pointer = 1;

for t = 1:T_sim
    vis_idx = find(V_pool(:,t) == 1);
    n_vis   = numel(vis_idx);
    demand_t = N_demand(t);

    base_local = zeros(n_vis,1);
    if n_vis > 0
        base_val = floor(demand_t / n_vis) * ones(n_vis,1);
        rem      = demand_t - sum(base_val);

        if rem > 0
            order = mod((rr_pointer:rr_pointer+rem-1) - 1, n_vis) + 1;
            base_val(order) = base_val(order) + 1;
        end
        base_local = min(base_val, n_max_s);
        rr_pointer = mod(rr_pointer + rem - 1, max(n_vis,1)) + 1;
    end

    served = sum(base_local);
    unmet_rr_log(t) = max(0, demand_t - served);

    base = zeros(S,1);
    base(vis_idx) = base_local;

    n_rr_log(:,t) = base;

    E_rr_raw = E_rr + H_profile_pool(:,t) - p_vm_t(t)*base - p_base;
    waste_rr_log(t) = sum(max(0, E_rr_raw - E_max));

    E_rr = max(E_min, min(E_max, E_rr_raw));
    E_rr_log(:,t+1)   = E_rr;
    DoD_rr_log(:,t+1) = 1 - E_rr ./ E_max;
end


%% ================================================================
%  SECTION 6bis-2 - BASELINE: GREEDY = MPC CON ORIZZONTE Hp=1
% ------------------------------------------------------------------
%  Avversario FORTE per isolare il valore dell'ANTICIPAZIONE.
%  Anziche' scrivere un'euristica a mano (rischio di logiche solo
%  "affini"), la greedy CHIAMA LO STESSO SOLVER dell'MPC con Hp=1:
%  criterio (varianza DoD + energia), vincoli, dinamica r /
%  finestra w / standby, bilancio energetico e clamp sono IDENTICI PER
%  COSTRUZIONE. L'unica differenza e' l'orizzonte collassato a 1 slot:
%  la greedy non vede oltre il presente -> zero lookahead.
%
%  NOTA sui boot: la regola di finestra w e' reattiva (tieni la VM
%  residente w slot dopo l'ultimo uso, come un timeout di cache), quindi
%  vale identica a Hp=1 senza introdurre anticipazione. I boot emergono
%  deterministicamente dalla sequenza di n e diventano una metrica di
%  confronto legittima: l'MPC li riduce allineando gli usi entro le
%  finestre grazie all'orizzonte, la greedy no.
%
%  La normalizzazione della greedy e' coerente col proprio orizzonte
%  (Hp=1), non con quello dell'MPC, perche' passa per lo stesso solver
%  con p_greedy.Hp = 1.
% ================================================================

Hp_greedy = 1;

% Parametri greedy: copia di p, con orizzonte 1. Tutto il resto invariato.
p_greedy      = p;
p_greedy.Hp   = Hp_greedy;


fprintf('=== GREEDY (Hp=1): simulazione ===\n');
%E_gr   = E0;
rng(42);   % stesso re-seed dell'MPC
E_gr  = E0_gr_new;
n_prev = zeros(S,1);
r_prev = zeros(S,1);
n_hist = zeros(S, w-1);

n_gr_log      = zeros(S, T_sim);
r_gr_log      = zeros(S, T_sim);
E_gr_log      = zeros(S, T_sim + 1);
DoD_gr_log    = zeros(S, T_sim + 1);
waste_gr_log  = zeros(1, T_sim);
unmet_gr_log  = zeros(1, T_sim);
% Stessa strumentazione dell'MPC: senza questi log un time-limit o un
% fallimento del solver nella greedy resterebbe invisibile nel confronto.
S_t_gr_log        = zeros(1, T_sim);
solver_status_gr  = zeros(1, T_sim);
solvertime_gr_log = zeros(1, T_sim);
E_gr_log(:,1)   = E_gr;
DoD_gr_log(:,1) = 1 - E_gr ./ E_max;

for t = 1:T_sim
    vis_idx    = find(V_pool(:,t) == 1);
    nonvis_idx = setdiff((1:S)', vis_idx);
    S_t        = numel(vis_idx);
    S_t_gr_log(t) = S_t;

    n_val = zeros(S,1);
    r_val = zeros(S,1);
    errcode = 0;

    if S_t > 0
        H_hor_t = H_profile_pool(vis_idx, t : t+Hp_greedy-1);
        V_hor_t = V_pool(vis_idx, t : t+Hp_greedy-1);

        p_call = p_greedy;
        p_call.E_min  = E_min(vis_idx);
        p_call.E_max  = E_max(vis_idx);
        p_call.p_base = p_base(vis_idx);
        p_call.p_vm   = p_vm_t(t)*ones(1, Hp_greedy);   % congelato, vedi nota nel loop MPC

        [n_sub, r_sub, ~, ~, ~, ~, ~, ~, ~, errcode, dg] = solve_mpc_exact_emax( ...
            E_gr(vis_idx), n_prev(vis_idx), r_prev(vis_idx), n_hist(vis_idx,:), ...
            H_hor_t, V_hor_t, N_demand(t), p_call);

        solvertime_gr_log(t) = dg.solvertime;

        n_candidate = round(n_sub(:,1));
        r_candidate = round(r_sub(:,1));
        has_incumbent = ~any(isnan(n_candidate)) && ~any(isnan(r_candidate));
            
        if errcode == 0 || (errcode == 3 && has_incumbent)
            n_val(vis_idx) = max(0, min(n_max_s, n_candidate));
            r_val(vis_idx) = max(n_val(vis_idx), min(n_max_s, r_candidate));
            if errcode == 3
                warning('t=%3d | Time limit (gap non chiuso), uso incumbent su S_t=%d.', t, S_t);
            end
        else
            warning('t=%3d | Solver issue (code %d), nessun incumbent. Riuso allocazione precedente.', ...
                t, errcode);
            n_val = n_prev;
            r_val = r_prev;
        end


    end

    solver_status_gr(t) = errcode;

    if ~isempty(nonvis_idx)
        % Come nel loop MPC: nel ramo di fallback n_val e' l'intero n_prev
        % e puo' contenere VM su satelliti ora non visibili. Vanno azzerate
        % prima di calcolare unmet, altrimenti la domanda non servita
        % risulta sottostimata.
        n_val(nonvis_idx) = 0;
        if w > 1, r_val(nonvis_idx) = max(n_hist(nonvis_idx, :), [], 2);
        else,     r_val(nonvis_idx) = 0; end
    end

    unmet_gr_log(t) = max(0,N_demand(t) - sum(n_val));
    n_gr_log(:,t)   = n_val;
    r_gr_log(:,t)   = r_val;

    E_gr_raw = E_gr + H_profile_pool(:,t) - p_vm_t(t)*n_val - p_standby*(r_val-n_val) - p_base;
    waste_gr_log(t) = sum(max(0, E_gr_raw - E_max));

    E_gr = max(E_min, min(E_max, E_gr_raw));
    E_gr_log(:,t+1)   = E_gr;
    DoD_gr_log(:,t+1) = 1 - E_gr ./ E_max;

    n_prev = n_val; r_prev = r_val;
    if w > 1, n_hist = [n_hist(:,2:end), n_val]; end
end

fprintf('=== Greedy complete | Solver failures: %d/%d | Unmet totale: %.1f VM-slot ===\n', ...
        sum(solver_status_gr ~= 0), T_sim, sum(unmet_gr_log));
fprintf('Dimensione media MIQP greedy per step: %.1f satelliti | tempo medio solver: %.3f s\n', ...
        mean(S_t_gr_log), mean(solvertime_gr_log));


%% ================================================================
%  SECTION 6ter - METRICHE DI CONFRONTO (a regime, post warm-up)
% ================================================================

% T_warmup / idx_regime / idx_dec sono gia' definiti in Section 6 con la
% stessa formula: si riusano qui invece di ricalcolarli, cosi' non possono
% divergere se un giorno la regola di warm-up cambia.

fprintf('\n========== CONFRONTO MPC vs ROUND-ROBIN (regime, slot %d-%d) ==========\n', ...
        T_warmup, T_sim);

std_mpc = mean(std(DoD_log(:,idx_regime), 0, 1));
std_rr  = mean(std(DoD_rr_log(:,idx_regime), 0, 1));
fprintf('\n[1] Std(DoD) medio nel tempo\n');
fprintf('    MPC          : %.4f\n', std_mpc);
fprintf('    Round-robin  : %.4f\n', std_rr);
fprintf('    Miglioramento: %.1f%%\n', 100*(std_rr-std_mpc)/std_rr);

DoD_max_mpc = max(DoD_log(:, idx_regime), [], 'all');
DoD_max_rr  = max(DoD_rr_log(:, idx_regime), [], 'all');
%thresh = E_min(1) + 0.15*(E_max(1) - E_min(1));   % 15% sopra il floor;
thresh = E_min(1)*1.4;
near_min_mpc = sum(E_log(:, idx_regime) < thresh, 'all');
near_min_rr  = sum(E_rr_log(:, idx_regime) < thresh, 'all');

fprintf('\n[2] Worst-case DoD e prossimita'' a E_min\n');
fprintf('    DoD massimo        : MPC=%.4f   RR=%.4f\n', DoD_max_mpc, DoD_max_rr);
fprintf('    Slot sotto soglia %.0f Wh : MPC=%d   RR=%d\n', thresh, near_min_mpc, near_min_rr);

E_frac_mpc = 1 - DoD_log(:, idx_regime);
E_frac_rr  = 1 - DoD_rr_log(:, idx_regime);
jain_mpc = (sum(E_frac_mpc,1).^2) ./ (S * sum(E_frac_mpc.^2,1));
jain_rr  = (sum(E_frac_rr,1).^2)  ./ (S * sum(E_frac_rr.^2,1));

fprintf('\n[3] Jain fairness index (1 = perfettamente equo)\n');
fprintf('    MPC          : %.4f\n', mean(jain_mpc));
fprintf('    Round-robin  : %.4f\n', mean(jain_rr));

%boot_count_mpc  = sum(diff(r_log(:,idx_dec),1,2) > 0, 'all'); --> così
%conto "quante volte effettuo delle riconfigurazioni", non il numero di
%riconfigurazioni
boot_count_mpc  = sum(max(0, diff(r_log(:,idx_dec),1,2)), 'all');
switch_count_rr = sum(diff(n_rr_log(:,idx_dec),1,2) > 0, 'all');

fprintf('\n[4] Numero di eventi (MPC: boot su r | RR: cambi di n)\n');
fprintf('    MPC (boot su r) : %d\n', boot_count_mpc);
fprintf('    Round-robin (n) : %d\n', switch_count_rr);

waste_mpc_total = sum(waste_log(idx_dec));
waste_rr_total  = sum(waste_rr_log(idx_dec));

fprintf('\n[5] Energia sprecata per saturazione a E_max [Wh totali nel periodo]\n');
fprintf('    MPC          : %.2f Wh\n', waste_mpc_total);
fprintf('    Round-robin  : %.2f Wh\n', waste_rr_total);

unmet_mpc_total = sum(unmet_log(idx_dec));
unmet_rr_total  = sum(unmet_rr_log(idx_dec));

fprintf('\n[6] Domanda non soddisfatta per insufficiente visibilita'' [VM-slot totali]\n');
fprintf('    MPC          : %.1f\n', unmet_mpc_total);
fprintf('    Round-robin  : %.1f\n', unmet_rr_total);

fprintf('\n[7] Dimensione media del MIQP risolto ad ogni step (satelliti coinvolti)\n');
fprintf('    media=%.1f | min=%d | max=%d | su S=%d totali\n', ...
        mean(S_t_log), min(S_t_log), max(S_t_log), S);

fprintf('\n=========================================================================\n');


%% ================================================================
%  SECTION 6ter-BIS - STESSE METRICHE, RISTRETTE AI SOLI SATELLITI
%  EFFETTIVAMENTE IN VISIBILITA' TIMESLOT PER TIMESLOT
% ------------------------------------------------------------------
%  Motivazione: solo S_t (~9/50) satelliti sono oggetto di decisione
%  ad ogni step. I restanti evolvono passivamente (harvesting +
%  consumo base/standby) fuori dal controllo di entrambi gli schemi
%  (MPC e RR), quindi diluiscono qualunque differenza reale tra i due
%  se inclusi nelle statistiche cross-satellite. La maschera di
%  visibilita' e' identica per MPC e RR (stesso V_pool), quindi il
%  confronto resta ad armi pari.
% ================================================================

% mask(:,tt) = satelliti visibili durante lo slot idx_dec(tt), il cui
% effetto si riflette su DoD_log/DoD_rr_log(:, idx_regime(tt)) = DoD a
% fine slot idx_dec(tt) (idx_regime = idx_dec + 1 per costruzione).
mask = logical(V_pool(:, idx_dec));
n_tt = size(mask, 2);

DoD_mpc_regime = DoD_log(:, idx_regime);
DoD_rr_regime  = DoD_rr_log(:, idx_regime);
E_frac_mpc_r   = 1 - DoD_mpc_regime;
E_frac_rr_r    = 1 - DoD_rr_regime;

std_mpc_vis  = nan(1, n_tt);
std_rr_vis   = nan(1, n_tt);
jain_mpc_vis = nan(1, n_tt);
jain_rr_vis  = nan(1, n_tt);

for tt = 1:n_tt
    idx_v = find(mask(:, tt));
    nv    = numel(idx_v);
    if nv >= 2
        std_mpc_vis(tt) = std(DoD_mpc_regime(idx_v, tt));
        std_rr_vis(tt)  = std(DoD_rr_regime(idx_v, tt));
    end
    if nv >= 1
        jain_mpc_vis(tt) = (sum(E_frac_mpc_r(idx_v, tt)))^2 / (nv * sum(E_frac_mpc_r(idx_v, tt).^2));
        jain_rr_vis(tt)  = (sum(E_frac_rr_r(idx_v, tt)))^2  / (nv * sum(E_frac_rr_r(idx_v, tt).^2));
    end
end

std_mpc_vis_mean  = mean(std_mpc_vis, 'omitnan');
std_rr_vis_mean   = mean(std_rr_vis, 'omitnan');
jain_mpc_vis_mean = mean(jain_mpc_vis, 'omitnan');
jain_rr_vis_mean  = mean(jain_rr_vis, 'omitnan');

DoD_mpc_masked = DoD_mpc_regime; DoD_mpc_masked(~mask) = NaN;
DoD_rr_masked  = DoD_rr_regime;  DoD_rr_masked(~mask)  = NaN;
DoD_max_mpc_vis = max(DoD_mpc_masked, [], 'all', 'omitnan');
DoD_max_rr_vis  = max(DoD_rr_masked,  [], 'all', 'omitnan');

near_min_mpc_vis = sum((E_log(:, idx_regime)    < thresh) & mask, 'all');
near_min_rr_vis  = sum((E_rr_log(:, idx_regime) < thresh) & mask, 'all');

fprintf('\n========== CONFRONTO MPC vs ROUND-ROBIN (SOLO SATELLITI IN VISIBILITA'') ==========\n');

fprintf('\n[1bis] Std(DoD) medio nel tempo (solo satelliti visibili allo slot)\n');
fprintf('    MPC          : %.4f\n', std_mpc_vis_mean);
fprintf('    Round-robin  : %.4f\n', std_rr_vis_mean);
fprintf('    Miglioramento: %.1f%%\n', 100*(std_rr_vis_mean-std_mpc_vis_mean)/std_rr_vis_mean);

fprintf('\n[2bis] Worst-case DoD e prossimita'' a E_min (solo satelliti visibili)\n');
fprintf('    DoD massimo        : MPC=%.4f   RR=%.4f\n', DoD_max_mpc_vis, DoD_max_rr_vis);
fprintf('    Slot sotto soglia %.0f Wh : MPC=%d   RR=%d\n', thresh, near_min_mpc_vis, near_min_rr_vis);

fprintf('\n[3bis] Jain fairness index (solo satelliti visibili)\n');
fprintf('    MPC          : %.4f\n', jain_mpc_vis_mean);
fprintf('    Round-robin  : %.4f\n', jain_rr_vis_mean);

%% ---- CONFRONTO A TRE VIE: MPC vs GREEDY(Hp=1) vs RR (vis-only) ----
%  Isola il valore dell'ANTICIPAZIONE: MPC e greedy usano lo STESSO
%  solver/obiettivo, differiscono solo per l'orizzonte (Hp vs 1).
%  delta(MPC - greedy) = valore dell'orizzonte predittivo
%  delta(greedy - RR)  = valore della sola consapevolezza energetica

DoD_gr_regime = DoD_gr_log(:, idx_regime);
E_frac_gr_r   = 1 - DoD_gr_regime;

std_gr_vis  = nan(1, n_tt);
jain_gr_vis = nan(1, n_tt);
for tt = 1:n_tt
    idx_v = find(mask(:, tt));
    nv    = numel(idx_v);
    if nv >= 2
        std_gr_vis(tt) = std(DoD_gr_regime(idx_v, tt));
    end
    if nv >= 1
        jain_gr_vis(tt) = (sum(E_frac_gr_r(idx_v, tt)))^2 / (nv * sum(E_frac_gr_r(idx_v, tt).^2));
    end
end
std_gr_vis_mean  = mean(std_gr_vis, 'omitnan');
jain_gr_vis_mean = mean(jain_gr_vis, 'omitnan');

DoD_gr_masked = DoD_gr_regime; DoD_gr_masked(~mask) = NaN;
DoD_max_gr_vis   = max(DoD_gr_masked, [], 'all', 'omitnan');
near_min_gr_vis  = sum((E_gr_log(:, idx_regime) < thresh) & mask, 'all');

% boot: MPC su r_log, greedy su r_gr_log (stessa regola di finestra)
%boot_count_gr = sum(diff(r_gr_log(:,idx_dec),1,2) > 0, 'all');
boot_count_gr  = sum(max(0, diff(r_gr_log(:,idx_dec),1,2)), 'all');

unmet_gr_total = sum(unmet_gr_log(idx_dec));
waste_gr_total = sum(waste_gr_log(idx_dec));

fprintf('\n========== CONFRONTO A TRE VIE (vis-only): MPC vs GREEDY(Hp=1) vs RR ==========\n');
fprintf('\n[G1] Std(DoD) medio (vis-only)\n');
fprintf('    MPC            : %.4f\n', std_mpc_vis_mean);
fprintf('    Greedy (Hp=1)  : %.4f\n', std_gr_vis_mean);
fprintf('    Round-robin    : %.4f\n', std_rr_vis_mean);
fprintf('    -> valore anticipazione (MPC vs greedy): %.1f%%\n', ...
        100*(std_gr_vis_mean-std_mpc_vis_mean)/std_gr_vis_mean);
fprintf('    -> valore energy-aware  (greedy vs RR) : %.1f%%\n', ...
        100*(std_rr_vis_mean-std_gr_vis_mean)/std_rr_vis_mean);

fprintf('\n[G2] Jain fairness (vis-only)\n');
fprintf('    MPC            : %.4f\n', jain_mpc_vis_mean);
fprintf('    Greedy (Hp=1)  : %.4f\n', jain_gr_vis_mean);
fprintf('    Round-robin    : %.4f\n', jain_rr_vis_mean);

fprintf('\n[G3] Worst-case DoD e near-E_min (vis-only)\n');
fprintf('    DoD massimo    : MPC=%.4f  Greedy=%.4f  RR=%.4f\n', DoD_max_mpc_vis, DoD_max_gr_vis, DoD_max_rr_vis);
fprintf('    Slot < %.0f Wh   : MPC=%d  Greedy=%d  RR=%d\n', thresh, near_min_mpc_vis, near_min_gr_vis, near_min_rr_vis);

fprintf('\n[G4] Boot (stessa regola finestra w) e domanda non servita\n');
fprintf('    Boot su r      : MPC=%d  Greedy=%d\n', boot_count_mpc, boot_count_gr);
fprintf('    Unmet [VM-slot]: MPC=%.1f  Greedy=%.1f  RR=%.1f\n', unmet_mpc_total, unmet_gr_total, unmet_rr_total);
fprintf('    Waste [Wh]     : MPC=%.1f  Greedy=%.1f  RR=%.1f\n', waste_mpc_total, waste_gr_total, waste_rr_total);
fprintf('================================================================================\n');

t_ax  = 0 : T_sim;
t_ax1 = 1 : T_sim;

figure('Name','Confronto a tre vie (vis-only): MPC / Greedy(Hp=1) / RR','NumberTitle','off', ...
       'Position',[180 500 900 400]);
hold on;
plot(t_ax(idx_regime), std_mpc_vis, 'b-', 'LineWidth', 1.5, 'DisplayName','MPC (vis-only)');
plot(t_ax(idx_regime), std_gr_vis,  'Color',[0 0.6 0], 'LineWidth', 1.5, 'DisplayName','Greedy Hp=1 (vis-only)');
plot(t_ax(idx_regime), std_rr_vis,  'r-', 'LineWidth', 1.5, 'DisplayName','Round-robin (vis-only)');
xlabel('Timeslot'); ylabel('std(DoD) tra i soli satelliti visibili');
title('MPC vs Greedy(Hp=1) vs Round-Robin - varianza DoD (vis-only)');
legend('Location','best'); grid on; hold off;

exportgraphics(gcf, 'fig_confronto_tre_vie_visonly.png', 'Resolution', 200);

fprintf('\n=========================================================================\n');

figure('Name','Confronto MPC vs Round-Robin (solo satelliti visibili)','NumberTitle','off', ...
       'Position',[150 600 900 400]);
hold on;
plot(t_ax(idx_regime), std_mpc_vis, 'b-', 'LineWidth', 1.5, 'DisplayName','MPC (vis-only)');
plot(t_ax(idx_regime), std_rr_vis,  'r-', 'LineWidth', 1.5, 'DisplayName','Round-robin (vis-only)');
xlabel('Timeslot'); ylabel('std(DoD) tra i soli satelliti visibili');
title('Confronto varianza DoD nel tempo - solo satelliti in visibilita''');
legend('Location','best'); grid on; hold off;

exportgraphics(gcf, 'fig_confronto_mpc_rr_visonly.png', 'Resolution', 200);

figure('Name','Confronto MPC vs Round-Robin','NumberTitle','off', ...
       'Position',[150 150 900 400]);
hold on;
plot(t_ax(idx_regime), std(DoD_log(:,idx_regime),0,1), 'b-', 'LineWidth', 1.5, 'DisplayName','MPC');
plot(t_ax(idx_regime), std(DoD_rr_log(:,idx_regime),0,1), 'r-', 'LineWidth', 1.5, 'DisplayName','Round-robin');
xlabel('Timeslot'); ylabel('std(DoD)');
title('Confronto varianza DoD nel tempo - MPC vs Round-Robin');
legend('Location','best'); grid on; hold off;

exportgraphics(gcf, 'fig_confronto_mpc_rr.png', 'Resolution', 200);

%% ================================================================
%  SECTION 7 - POST-PROCESSING & PLOTS
% ================================================================

figure('Name', 'MPC Block 2 (dynamic visibility, reduced MIQP) - Results', ...
       'NumberTitle', 'off', ...
       'Position', [80 80 1300 850]);

ax1 = subplot(2, 2, 1);
hold on;
E_mean_ts = mean(E_log, 1);
E_std_ts  = std(E_log, 0, 1);
plot(t_ax, E_mean_ts, 'b-', 'LineWidth', 1.8, 'DisplayName','E media');
plot(t_ax, E_mean_ts + E_std_ts, 'b:', 'LineWidth', 1, 'HandleVisibility','off');
plot(t_ax, E_mean_ts - E_std_ts, 'b:', 'LineWidth', 1, 'HandleVisibility','off');
yline(E_min(1), 'r--', 'E_{min}', 'LineWidth', 1.5);
yline(E_max(1), 'k--', 'E_{max}', 'LineWidth', 1.5);
xlabel('Timeslot'); ylabel('Energy [Wh]');
title('Battery state media +/- std su tutti i satelliti pool');
legend('Location','best'); grid on; hold off;

ax2 = subplot(2, 2, 2);
hold on;
DoD_mean_ts = mean(DoD_log, 1);
plot(t_ax, DoD_mean_ts, 'k-', 'LineWidth', 2.0, 'DisplayName', 'Mean DoD');
plot(t_ax, DoD_mean_ts + std(DoD_log, 0, 1), 'k:', 'LineWidth', 1.2, 'DisplayName', 'Mean +/- std');
plot(t_ax, DoD_mean_ts - std(DoD_log, 0, 1), 'k:', 'LineWidth', 1.2, 'HandleVisibility', 'off');
xlabel('Timeslot'); ylabel('DoD');
title('Depth of Discharge  DoD_s(t)');
legend('Location','northwest'); grid on; hold off;

ax3 = subplot(2, 2, 3);
hold on;
plot(t_ax1, sum(n_log,1), 'b-', 'LineWidth', 1.5, 'DisplayName', 'n totale (attive)');
plot(t_ax1, sum(r_log,1), 'm-', 'LineWidth', 1.5, 'DisplayName', 'r totale (residenti)');
plot(t_ax1, N_demand(1:T_sim), 'k--', 'LineWidth', 1.8, 'DisplayName', 'N(t) demand');
plot(t_ax1, S_t_log, 'g:', 'LineWidth', 1.2, 'DisplayName', 'satelliti visibili (S_t)');
xlabel('Timeslot'); ylabel('VM / satelliti');
title('Allocazione VM vs domanda vs visibilita'' dinamica (S_t risolto ad ogni step)');
legend('Location','northwest'); grid on; hold off;

ax4 = subplot(2, 2, 4);
hold on;
plot(t_ax1, alpha * J_DoD_log,    'b-',  'LineWidth', 1.5, 'DisplayName', '\alphaJ_{DoD}/ref');
plot(t_ax1, beta  * J_boot_log,   'r-',  'LineWidth', 1.5, 'DisplayName', '\betaJ_{boot}/ref');
plot(t_ax1, gamma * J_energy_log, 'g-',  'LineWidth', 1.5, 'DisplayName', '\gammaJ_{energy}/ref');
plot(t_ax1, W_deficit * J_unmet_log,'m-',  'LineWidth', 1.5, 'DisplayName', 'W_{deficit}J_{unmet}');
%plot(t_ax1, w_waste*J_waste_log,'c-',  'LineWidth', 1.5, 'DisplayName', 'w_{waste}J_{waste}');
plot(t_ax1, w_short*J_short_log,'y-',  'LineWidth', 1.5, 'DisplayName', 'w_{short}J_{short}');
plot(t_ax1, w_standby*J_standby_log,'k-',  'LineWidth', 1.5, 'DisplayName', 'w_{standby}J_{standby}');

plot(t_ax1, J_log,                  'k--', 'LineWidth', 2.0, 'DisplayName', 'J_{total}');
xlabel('Timeslot'); ylabel('Costo normalizzato (adimensionale)');
title('Objective components (normalized + unmet penalty)  J(t)');
legend; grid on; hold off;
linkaxes([ax1 ax2 ax3 ax4], 'x');

exportgraphics(gcf, 'fig_risultati_mpc.png', 'Resolution', 200);

%% ================================================================
%  SECTION 7bis - DIAGNOSTICA: r vs n (verifica del meccanismo)
% ================================================================

r_theoretical_min = zeros(S, T_sim);
n_padded = [zeros(S,w-1), n_log];

for t = 1:T_sim
    idx_t = (w-1) + t;
    window = n_padded(:, max(1, idx_t-w+1) : idx_t);
    r_theoretical_min(:,t) = max(window, [], 2);
end

r_excess = r_log - r_theoretical_min;

fprintf('\n--- Diagnostica r vs n ---\n');
fprintf('Eccesso medio di r rispetto al minimo teorico: %.4f VM\n', mean(r_excess(:)));
fprintf('Eccesso massimo osservato                    : %.0f VM\n', max(r_excess(:)));
fprintf('Frazione di (satellite,timestep) con eccesso>0: %.1f%%\n', ...
        100*mean(r_excess(:) > 0));

%% ================================================================
%  SECTION 8 - RACCORDO END-TO-END  LAYER 1 -> LAYER 2
% ================================================================
%  Chiude il cerchio: mostra la catena completa lambda(t) -> N_demand(t)
%  -> allocazione effettiva, sullo stesso asse temporale. Vive qui e non
%  in uno script separato perche' tutti i dati sono gia' in memoria
%  (N_demand, lambda_t, l1log dalla Section 3; n_log, unmet_log, S_t_log
%  dal loop MPC): nessun caricamento da file, quindi nessuna possibilita'
%  che la figura mostri dati diversi da quelli effettivamente simulati.

% Output del Layer 1 esattamente com'e' stato usato da questa simulazione.
save('layer1_output.mat', 'N_demand', 'lambda_t', 'l1log', 'L1', ...
     'cfg_L1', 'alpha_L1', 'T_sim', 'Hp', 'T_total');

t_axe = 1:T_sim;

figure('Name', 'Raccordo end-to-end Layer 1 -> Layer 2', 'Color', 'w', ...
       'NumberTitle', 'off', 'Position', [100 100 1100 750]);

subplot(3,1,1);
plot(t_axe, lambda_t(1:T_sim), 'Color', [0.6 0.6 0.6], 'LineWidth', 0.5); hold on;
plot(t_axe, l1log.lambda_nom(1:T_sim), 'k-', 'LineWidth', 2);
grid on;
ylabel('\Lambda [tasks/s]');
legend('realizzazione Poisson', 'livello nominale di fascia', 'Location', 'best');
title('LAYER 1 - ingresso: domanda di traffico aggregata');

subplot(3,1,2);
stairs(t_axe, N_demand(1:T_sim), 'k-', 'LineWidth', 2); hold on;
plot(t_axe, sum(n_log, 1), 'b-', 'LineWidth', 1.2);
plot(t_axe, n_max_s*S_t_log, 'r:', 'LineWidth', 1);
grid on;
ylabel('# VM');
legend('N_{demand} (Layer 1)', '\Sigma n (allocate, Layer 2)', ...
       'capacita'' visibile n_{max}\cdotS_t', 'Location', 'best');
title('RACCORDO - dimensionamento richiesto vs allocazione effettiva');

subplot(3,1,3);
area(t_axe, unmet_log, 'FaceColor', [0.9 0.4 0.4], 'EdgeColor', 'none'); hold on;
plot(t_axe, S_t_log, 'Color', [0.2 0.5 0.2], 'LineWidth', 1.2);
grid on;
xlabel('timeslot [min]');
ylabel('VM non servite  /  # visibili');
legend('unmet', 'satelliti visibili S_t', 'Location', 'best');
title('LAYER 2 - domanda non servibile e visibilita'' istantanea');

exportgraphics(gcf, 'workflow_end_to_end.png', 'Resolution', 200);

fprintf('\n=== SINTESI END-TO-END ===\n');
fprintf('  Orizzonte      : %d slot da %d s = %.1f h\n', T_sim, dt_step, T_sim*dt_step/3600);
fprintf('  lambda         : media %.0f tasks/s  [%.0f, %.0f]\n', ...
    mean(lambda_t(1:T_sim)), min(lambda_t(1:T_sim)), max(lambda_t(1:T_sim)));
fprintf('  N_demand       : media %.2f  [%d, %d]\n', ...
    mean(N_demand(1:T_sim)), min(N_demand(1:T_sim)), max(N_demand(1:T_sim)));
fprintf('  VM allocate    : media %.2f\n', mean(sum(n_log,1)));
fprintf('  unmet          : media %.3f VM (%.2f%% della domanda)\n', ...
    mean(unmet_log), 100*sum(unmet_log)/sum(N_demand(1:T_sim)));
fprintf('  slot con unmet : %d su %d\n', sum(unmet_log > 0), T_sim);
fprintf('  visibili S_t   : media %.2f  [%d, %d]\n', ...
    mean(S_t_log), min(S_t_log), max(S_t_log));
fprintf('\nSalvati: layer1_output.mat, workflow_end_to_end.png\n');
fprintf('Per lo studio di ablation del vincolo energetico di Layer 1: layer1_ablation.m\n');

%% ---- BASELINE DI REGRESSIONE (pre-refactor) -----------------------
save('regress_baseline.mat', 'n_log','r_log','E_log','DoD_log','unmet_log', ...
     'J_log','J_DoD_log','J_boot_log','J_energy_log','J_unmet_log', ...
     'J_short_log','J_standby_log','solver_status','S_t_log', ...
     'n_gr_log','r_gr_log','E_gr_log','unmet_gr_log','solver_status_gr','S_t_gr_log', ...
     'n_rr_log','E_rr_log','unmet_rr_log', ...
     'N_demand','T_sim','Hp','dt_step');
fprintf('\nBASELINE DI REGRESSIONE salvata in regress_baseline.mat (T_sim=%d)\n', T_sim);
