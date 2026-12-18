function cfg = exp_config()
%% ================================================================
%  EXP_CONFIG
%  Punto nominale del framework Layer2: UNICA sorgente di verita' per i
%  parametri di simulazione, riusata dal driver interattivo
%  (NEWE0_MPC_Block2_reduced_visibility.m) e dagli script di sweep
%  (run_sweep_ofat.m, run_opt_gap_D1.m).
%
%  Uno script di sweep parte da qui e sovrascrive solo i campi che gli
%  interessano (es. cfg.Hp, cfg.MIPGap), lasciando tutto il resto
%  identico al driver nominale -- cosi' un punto di sweep e' sempre
%  confrontabile con quello nominale su ogni altro asse.
%
%  Valori invariati rispetto alla Sezione 1/3/5 del driver originale.
% ================================================================

%% --- Orizzonte temporale e scenario ------------------------------
cfg.T_sim   = 1440;      % 24 h esatte a dt_step=60 s
cfg.Hp      = 20;      % NOMINALE CAMPAGNA results_launched0410_Hp20 (originale: 30)
cfg.dt_step = 60;

%% --- Batteria / harvesting / consumi (Wh, dt_step=60s) -----------
cfg.E_max_val  = 1100;
cfg.E_min_val  = 550;
cfg.H_max_val  = 6.5;
cfg.p_base_val = 2.95;
cfg.p_standby  = 1.333;
% p_vm NON e' una costante: e' derivato dal Layer 1 (rho implicito nel
% sizing), vedi build_experiment.m -- Sezione 3 del driver originale.

cfg.n_max_s = 5;
cfg.w       = 3;

%% --- Pesi dell'obiettivo MIQP -------------------------------------
cfg.alpha       = 2.0;
cfg.beta        = 1.0;
cfg.gamma       = 0.45;
cfg.C_boot      = 1.5;
cfg.W_deficit   = 50;
cfg.w_standby   = 0.6;
cfg.w_short     = 1e3;

%% --- Layer 1: domanda -----------------------------------------
cfg.alpha_L1 = 0.5;
cfg.cfg_L1 = struct( ...
    'seed',      42, ...
    'l1_energy', 'lambda_bar', ...
    'phases',    [ 0,  6,  500; ...  % notte
                   6, 12, 1100; ...  % mattina
                  12, 18, 1550; ...  % pomeriggio (picco)
                  18, 24,  800]);    % sera

%% --- Solver (YALMIP + Gurobi) --------------------------------------
cfg.TimeLimit = 60;       % operativo: budget reale di uno slot
cfg.MIPGap    = 1e-3;
cfg.Presolve  = 2;
cfg.Threads   = 4;        % pinnato: tempi non riproducibili altrimenti
cfg.gurobi_seed = 0;      % pinnato per determinismo cross-run
cfg.no_fix    = false;    % true disattiva il fixing dei binari z (gate D1)
cfg.instrument = true;    % savesolveroutput/savesolverinput (costo trascurabile)

%% --- Riproducibilita' -----------------------------------------------
cfg.seed = 42;   % rng() dei tre rami (MPC/RR/Greedy) e di cfg_L1.seed sopra

%% --- Scenario orbitale (default = generate_scenario_data_multishell) --
cfg.shells   = [];   % [] -> default a due shell della funzione
cfg.root_cfg = [];   % [] -> default
cfg.scenario_tag = '';   % tag esplicito per la cache quando cfg.shells non e' []
                          % (richiesto da ensure_scenario.m per evitare
                          % collisioni tra scenari con shells diversi)

%% --- Finestra temporale e domanda (Fase 2) -------------------------
cfg.t0 = 1;                % offset (in slot) della finestra dentro lo
                            % scenario master: build_experiment ritaglia
                            % [t0, t0+T_sim+Hp-1]. Default 1 = comportamento
                            % Fase 1 (nessuna finestra, parte dall'inizio).
cfg.scenario_T_total = [];  % [] -> lo scenario master ha lunghezza
                            % T_sim+Hp (comportamento Fase 1 invariato).
                            % Un valore esplicito (es. 1440+60) genera/
                            % cache uno scenario piu' lungo di T_sim+Hp,
                            % cosi' piu' punti di sweep con t0 diversi
                            % possono condividere lo stesso scenario
                            % orbitale senza rigenerarlo ogni volta.
cfg.lambda_scale = 1.0;    % scala l'intero profilo diurno di domanda
                            % (cfg_L1.phases(:,3) *= lambda_scale) prima
                            % di layer1_demand_series. Va tenuto <=1: il
                            % picco nominale (1550) e' gia' al 97% del
                            % tetto L1.LambdaVET=200:1600 (layer1_params.m,
                            % usato per le tabelle di normalizzazione
                            % Layer1), quindi fattori >1 rischiano di
                            % sforare un range di calibrazione validato.

%% --- Ridotto vs completo (D2) ---------------------------------------
cfg.reduced_visibility = true;   % true (default): il ramo MPC vede solo
                            % i satelliti visibili a t (comportamento
                            % Fase 1 invariato). false: il ramo MPC vede
                            % TUTTI gli S satelliti ad ogni step (V_hor
                            % forza comunque n=0 sui non visibili per
                            % ogni k dell'orizzonte) -- usato solo da
                            % run_opt_gap_D2.m per il confronto con il
                            % modello "completo".

%% --- Warm start -------------------------------------------------
cfg.E0_mode = 'file';           % 'file' | 'flat' | 'warmup'
cfg.E0_file = 'warm_E0.mat';
cfg.E0_warmup_slots = 100;      % usato solo se E0_mode='warmup'

%% --- Esecuzione / sicurezza per gli script di sweep ------------------
cfg.run_mpc    = true;
cfg.run_greedy = true;
cfg.run_rr     = true;
cfg.run_rr_standby = true;  % variante RR che addebita lo standby con la
                            % stessa regola di residenza w di MPC/Greedy.
                            % L'RR storico NON lo paga ed e' quindi
                            % avvantaggiato nel bilancio energetico: senza
                            % questa variante i confronti sulla salute
                            % della batteria sono viziati a favore del
                            % baseline. Costo computazionale nullo
                            % (stessa allocazione, secondo stato E).
cfg.checkpoint_every = 0;   % >0: run_layer2 salva lo stato parziale del
                            % ramo MPC ogni N slot (checkpoint di
                            % SALVATAGGIO, non di resume). Serve ai punti
                            % lunghi e monolitici (D2-completo ~10h,
                            % Hp=40 ~5.5h): senza, un'interruzione
                            % tardiva butta via tutto il calcolato.
cfg.checkpoint_file  = '';  % path base; il ramo viene appeso al nome.

cfg.wall_budget_s = Inf;  % run_layer2 interrompe il loop MPC se supera
                           % questo tempo totale (usato dagli sweep, non
                           % dal driver interattivo)
cfg.verbose = true;       % fprintf per-slot come nel driver originale

end
