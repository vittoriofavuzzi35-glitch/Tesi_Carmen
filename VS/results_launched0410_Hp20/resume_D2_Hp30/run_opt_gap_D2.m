function D2 = run_opt_gap_D2(outfile)
%% ================================================================
%  RUN_OPT_GAP_D2 -- Confronto ridotto-vs-completo (analogo Fig. 11
%  del paper Petrosino): quanto costa, in ottimalita' e in tempo, la
%  riduzione a visibilita' rispetto a passare al solver TUTTI gli S
%  satelliti ad ogni step.
%
%  Configurazione NOMINALE per entrambi i run (deciso con l'utente:
%  niente scenario giocattolo): S_pool=80 (2 shell), Hp=30. Finestra
%  T_sim=380 slot (~4 periodi orbitali), posizionata dentro il picco
%  pomeridiano (t0 corrispondente a ore 12-18.3) -- il regime piu' duro
%  della giornata, dove il vantaggio della riduzione a visibilita' (se
%  c'e') e' piu' probabile che emerga.
%
%  Il run "completo" (S=80, Hp=30 -> ~2400 binari) e' atteso molto piu'
%  lento del ridotto (S_t~12 -> ~360 binari): un wall_budget_s alto
%  (120 min) e censura pesante sono un esito ATTESO e informativo, non
%  un fallimento del test.
% ================================================================

if nargin < 1 || isempty(outfile), outfile = fullfile('results','opt_gap_D2.mat'); end
out_dir = fileparts(outfile);
if ~isempty(out_dir) && ~isfolder(out_dir), mkdir(out_dir); end

cfg = exp_config();              % S=80 (2 shell), Hp=30 -- nominale invariato
% FINESTRA 24h (campagna results_launched0210). La versione originale
% usava T_sim=380 / t0=721, cioe' ~4 periodi orbitali dentro il picco
% pomeridiano: scelta sensata per isolare il regime piu' duro, ma che
% rende D2 NON confrontabile con le altre campagne (Hp, S_pool, lambda,
% MIPGap), tutte a 1440 slot. Qui si allinea a 24h: il confronto di
% qualita' ridotto-vs-completo acquista la stessa base statistica del
% resto, e il giorno intero include comunque il picco pomeridiano.
cfg.T_sim = 1440;                % 24 h esatte
cfg.t0 = 1;
cfg.scenario_T_total = 1500;     % master condiviso con le altre campagne
% Tetto alzato a 11h: il ramo COMPLETO passa al solver tutti gli 80
% satelliti ad ogni slot (~2400 binari contro ~360), e dalle misure
% precedenti costa ~24s/slot -> ~9.6h per 1440 slot. Con il tetto di 2h
% originale (o anche 8h) verrebbe troncato a meta', e il confronto
% avverrebbe fra due rami di lunghezza diversa: esattamente il difetto
% da evitare. A differenza degli altri punti, il completo non rallenta
% ne' accelera con la visibilita': la sua dimensione e' sempre S=80.
% Tetto portato da 11h a 14h: il checkpoint del tentativo interrotto il
% 4/10 ha misurato 28.3 s/slot sul ramo completo (2400 binari, censura
% 15.5 per cento), cioe 11.3h per 1440 slot -- appena SOPRA il tetto di
% 11h, che avrebbe quindi troncato il run proprio in fondo.
cfg.wall_budget_s = 14*3600;
cfg.verbose = false;
cfg.run_greedy = false; cfg.run_rr = false;   % D2 riguarda solo MPC ridotto/completo
cfg.run_rr_standby = false;
% Checkpoint: il ramo completo e' il punto piu' lungo dell'intera
% campagna, un'interruzione tardiva senza checkpoint butterebbe ore.
cfg.checkpoint_every = 200;
cfg.checkpoint_file  = fullfile(out_dir, 'ckpt_D2.mat');

fprintf('[run_opt_gap_D2] costruzione scenario/domanda (condivisi tra i due run)...\n');
env = build_experiment(cfg);     % cfg.reduced_visibility=true di default

% SALVATAGGIO A DUE STADI, con resume del solo ramo ridotto.
% Nel tentativo del 4/10 un riavvio imposto da Windows Update ha ucciso
% il processo durante il ramo completo: il ridotto era gia terminato ma
% viveva solo in memoria (lo script salvava una volta sola, alla fine)
% ed e andato perso insieme al resto. Ora il ridotto va su disco appena
% pronto, e un rilancio lo ricarica invece di rifarlo.
stage_file = fullfile(out_dir, 'D2_stage_ridotto.mat');
if isfile(stage_file)
    fprintf('[run_opt_gap_D2] ramo RIDOTTO presente su disco, ricaricato (resume).\n');
    st = load(stage_file, 'out_red');
    out_red = st.out_red;
else
    fprintf('[run_opt_gap_D2] run RIDOTTO (solo satelliti visibili, wall_budget=%.0fmin)...\n', ...
        cfg.wall_budget_s/60);
    out_red = run_layer2(cfg, env);
    save(stage_file, 'out_red', 'cfg', '-v7.3');
    fprintf('[run_opt_gap_D2] ramo RIDOTTO salvato (stadio 1).\n');
end

fprintf('[run_opt_gap_D2] run COMPLETO (tutti gli S=%d satelliti, wall_budget=%.0fmin)...\n', ...
    env.S, cfg.wall_budget_s/60);
cfg_full = cfg; cfg_full.reduced_visibility = false;
% Checkpoint distinto per i due rami: con lo stesso nome il completo
% sovrascriveva quello del ridotto.
cfg_full.checkpoint_file = fullfile(out_dir, 'ckpt_D2_full.mat');
% RESUME (solo in questa copia): se esiste il checkpoint del completo, si
% riparte da li' invece che da t=1 (vedi run_layer2.m di questa cartella).
ck_full = fullfile(out_dir, 'ckpt_D2_full_mpc.mat');
if isfile(ck_full), cfg_full.resume_ckpt = ck_full; end
out_full = run_layer2(cfg_full, env);

%% ---- KPI computazionali (finestra di regime) -----------------------
kpi_red  = local_kpi(cfg, out_red.mpc);
kpi_full = local_kpi(cfg, out_full.mpc);

%% ---- Costo comune ricalcolato (yardstick fisso su tutto S=80) ------
% Vedi eval_policy_cost.m: J_DoD/J_energy/J_boot/J_standby ricalcolati
% con base di riferimento fissa (tutti gli 80), cosi' il confronto non
% dipende da quale sottoinsieme ciascun modello ha esplicitamente
% ottimizzato in ciascuno step.
idx_dec_red  = local_idx_dec(cfg, out_red.mpc);
idx_dec_full = local_idx_dec(cfg, out_full.mpc);

jc_red  = eval_policy_cost(out_red.mpc.n_log(:,idx_dec_red),   out_red.mpc.r_log(:,idx_dec_red), ...
                           out_red.mpc.E_log(:,[idx_dec_red, idx_dec_red(end)+1]), env.E_max, env.E_min, cfg);
jc_full = eval_policy_cost(out_full.mpc.n_log(:,idx_dec_full), out_full.mpc.r_log(:,idx_dec_full), ...
                           out_full.mpc.E_log(:,[idx_dec_full, idx_dec_full(end)+1]), env.E_max, env.E_min, cfg);

J_tot_red  = cfg.alpha*jc_red.J_DoD  + cfg.beta*jc_red.J_boot  + cfg.gamma*jc_red.J_energy  + cfg.w_standby*jc_red.J_standby;
J_tot_full = cfg.alpha*jc_full.J_DoD + cfg.beta*jc_full.J_boot + cfg.gamma*jc_full.J_energy + cfg.w_standby*jc_full.J_standby;

% Unmet/waste: gia' confrontabili direttamente dai log fisici (nessuna
% dipendenza da quale sottoinsieme e' stato passato al solver).
unmet_red_tot   = sum(out_red.mpc.unmet_log(idx_dec_red));
unmet_full_tot  = sum(out_full.mpc.unmet_log(idx_dec_full));
waste_red_tot   = sum(out_red.mpc.waste_Wh_log(idx_dec_red));
waste_full_tot  = sum(out_full.mpc.waste_Wh_log(idx_dec_full));

%% ---- Assemble output -------------------------------------------------
D2 = struct();
D2.kpi_red = kpi_red; D2.kpi_full = kpi_full;
D2.jc_red = jc_red; D2.jc_full = jc_full;
D2.J_tot_red = J_tot_red; D2.J_tot_full = J_tot_full;
D2.unmet_red_tot = unmet_red_tot; D2.unmet_full_tot = unmet_full_tot;
D2.waste_red_tot = waste_red_tot; D2.waste_full_tot = waste_full_tot;
D2.speedup_solvertime = kpi_full.solvertime_p50 / max(kpi_red.solvertime_p50, 1e-9);
D2.speedup_nodecount  = kpi_full.nodecount_p50  / max(kpi_red.nodecount_p50, 1e-9);

% Gate "morbido": il completo e' una restrizione MENO stretta del
% ridotto (piu' satelliti disponibili), quindi il suo ottimo VERO
% dovrebbe essere <= quello del ridotto. Se il completo e' pesantemente
% censurato (TimeLimit raggiunto ripetutamente), il suo incumbent puo'
% essere peggiore del vero ottimo -- quindi J_tot_full > J_tot_red e'
% PLAUSIBILE in presenza di censura pesante, non necessariamente un bug.
D2.full_worse_than_reduced = (J_tot_full > J_tot_red);
D2.full_censor_rate = kpi_full.censor_rate;

fprintf('\n========== D2: RIDOTTO vs COMPLETO ==========\n');
fprintf('Dimensione (n_bin mediana)   : ridotto=%.0f  completo=%.0f\n', kpi_red.n_bin_p50, kpi_full.n_bin_p50);
fprintf('solvertime mediano           : ridotto=%.3fs  completo=%.3fs  (speedup completo/ridotto=%.1fx)\n', ...
    kpi_red.solvertime_p50, kpi_full.solvertime_p50, D2.speedup_solvertime);
fprintf('censor rate                  : ridotto=%.1f%%  completo=%.1f%%\n', ...
    100*kpi_red.censor_rate, 100*kpi_full.censor_rate);
fprintf('Costo comune ricalcolato J_tot (yardstick su tutto S) : ridotto=%.4f  completo=%.4f\n', ...
    J_tot_red, J_tot_full);
fprintf('Unmet [VM-slot]               : ridotto=%.1f  completo=%.1f\n', unmet_red_tot, unmet_full_tot);
fprintf('Waste [Wh]                    : ridotto=%.1f  completo=%.1f\n', waste_red_tot, waste_full_tot);
if D2.full_worse_than_reduced
    fprintf(2, ['ATTENZIONE: il completo ha un J_tot PEGGIORE del ridotto (%.4f > %.4f).\n' ...
        'Plausibile se il completo e'' pesantemente censurato (censor_rate=%.1f%%): l''incumbent\n' ...
        'a time-limit puo'' essere peggiore del vero ottimo. Non e'' automaticamente un bug --\n' ...
        'controllare censor_rate prima di allarmarsi.\n'], J_tot_full, J_tot_red, 100*kpi_full.censor_rate);
else
    fprintf('OK: il completo ha J_tot <= ridotto, come atteso per costruzione (e'' una restrizione meno stretta).\n');
end
fprintf('===============================================\n');

save(outfile, 'D2', 'cfg');

% Traiettorie grezze, coerentemente con le altre campagne: qualunque
% figura su D2 deve essere ricostruibile senza rilanciare 10 ore di conto.
raw_dir = fullfile(out_dir, 'raw', 'd2');
if ~isfolder(raw_dir), mkdir(raw_dir); end
env_slim = struct('S', env.S, 'V_pool', env.V_pool(:,1:cfg.T_sim), ...
    'H_profile_pool', env.H_profile_pool(:,1:cfg.T_sim), ...
    'plane_id_pool', env.plane_id_pool, 'N_demand', env.N_demand, ...
    'lambda_t', env.lambda_t, 'E_max', env.E_max, 'E_min', env.E_min, ...
    'p_vm_t', env.p_vm_t, 'p_base', env.p_base);
if isfield(env,'shell_id_pool'), env_slim.shell_id_pool = env.shell_id_pool; end
sum_red  = summarize_run(cfg,      struct('mpc', out_red.mpc),  env);
sum_full = summarize_run(cfg_full, struct('mpc', out_full.mpc), env);
save(fullfile(raw_dir, 'D2_24h.mat'), 'out_red', 'out_full', 'env_slim', ...
     'cfg', 'cfg_full', 'sum_red', 'sum_full', '-v7.3');
fprintf('[run_opt_gap_D2] traiettorie grezze in raw/d2/D2_24h.mat\n');
fprintf('[run_opt_gap_D2] salvato in %s\n', outfile);
end


%% ==================================================================
function idx_dec = local_idx_dec(cfg, mpc)
T_sim = cfg.T_sim; t_stop = mpc.t_stop;
T_warmup = min(30, floor(T_sim/4));
idx_dec_full = (T_warmup+1):T_sim;
idx_dec = idx_dec_full(idx_dec_full <= t_stop);
end

function kpi = local_kpi(cfg, mpc)
idx_dec = local_idx_dec(cfg, mpc);
kpi = struct();
kpi.truncated = mpc.truncated; kpi.t_stop = mpc.t_stop;
kpi.solvertime_p50 = median(mpc.solvertime_log(idx_dec), 'omitnan');
kpi.solvertime_p95 = prctile(mpc.solvertime_log(idx_dec), 95);
kpi.solvertime_max = max(mpc.solvertime_log(idx_dec), [], 'omitnan');
kpi.censor_rate = mean(mpc.censored_log(idx_dec));
kpi.n_bin_p50 = median(mpc.n_bin_log(idx_dec), 'omitnan');
kpi.n_con_p50 = median(mpc.n_con_log(idx_dec), 'omitnan');
kpi.nodecount_p50 = median(mpc.nodecount_log(idx_dec), 'omitnan');
kpi.S_t_mean = mean(mpc.S_t_log(idx_dec));
end
