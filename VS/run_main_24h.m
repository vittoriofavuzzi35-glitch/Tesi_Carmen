function S = run_main_24h(outdir, cfg_over)
%% ================================================================
%  RUN_MAIN_24H -- Blocco B1: run principale a tre vie (quattro rami).
%
%  MPC vs Greedy(Hp=1) vs Round-Robin vs Round-Robin+standby, orizzonte
%  24h (T_sim=1440 a dt=60s), configurazione nominale.
%
%  A differenza del driver storico, che salvava solo layer1_output.mat e
%  perdeva le traiettorie alla chiusura di MATLAB, qui si persiste
%  TUTTO: traiettorie complete, serie per-slot e riassunti. E' il motivo
%  per cui rainflow, CDF del DoD, heatmap satellite x tempo e
%  diagnostica per shell diventano calcolabili a posteriori senza
%  rilanciare nulla.
%
%  USO:
%    S = run_main_24h();                       % 24h, nominale
%    S = run_main_24h('', struct('T_sim',240)) % prova rapida
%
%  OUTPUT su disco (in results_launched0210/):
%    raw/main/main_24h.mat      traiettorie + serie per-slot + env ridotto
%    main_24h_summary.mat       riassunti di summarize_run + meta
% ================================================================

if nargin < 1 || isempty(outdir),  outdir = 'results_launched0210'; end
if nargin < 2, cfg_over = struct(); end

raw_dir = fullfile(outdir, 'raw', 'main');
if ~isfolder(raw_dir), mkdir(raw_dir); end

%% ---- Configurazione ----------------------------------------------
cfg = exp_config();
cfg.T_sim   = 1440;          % 24 h esatte a dt_step = 60 s
cfg.Hp      = 30;            % nominale
cfg.verbose = false;         % niente fprintf per-slot: 1440 righe inutili
cfg.run_mpc = true; cfg.run_greedy = true;
cfg.run_rr  = true; cfg.run_rr_standby = true;
cfg.wall_budget_s = Inf;     % il run principale non va troncato

fn = fieldnames(cfg_over);
for i = 1:numel(fn), cfg.(fn{i}) = cfg_over.(fn{i}); end

%% ---- Fiducia nel ramo Greedy -------------------------------------
% Il flag viene LETTO dall'esito del gate A3, non deciso qui: cosi'
% nessuna figura puo' usare per sbaglio dati non validati.
greedy_trusted = false; gate_note = 'gate A3 non trovato';
gate_file = fullfile(outdir, 'gate_A3_solver_equiv_gap0.mat');
if ~isfile(gate_file)
    % outdir puo' essere una sottocartella di prova: il gate vive nella
    % radice della campagna.
    gate_file = fullfile('results_launched0210', 'gate_A3_solver_equiv_gap0.mat');
end
if isfile(gate_file)
    g = load(gate_file, 'G');
    if isfield(g,'G') && isfield(g.G,'pass')
        greedy_trusted = logical(g.G.pass);
        if greedy_trusted
            gate_note = 'gate A3 PASS a MIPGap=0: riformulazione esatta, differenze di allocazione = ottimi multipli';
        else
            gate_note = 'gate A3 FAIL: numeri del ramo Greedy NON utilizzabili';
        end
    end
end
fprintf('[run_main_24h] greedy_trusted = %d  (%s)\n', greedy_trusted, gate_note);
if ~greedy_trusted
    warning('run_main_24h:greedyUntrusted', ...
        'Il ramo Greedy viene comunque simulato e salvato, ma marcato NON validato.');
end

%% ---- Esecuzione ---------------------------------------------------
fprintf('[run_main_24h] T_sim=%d  Hp=%d  dt=%ds  (%.1f h simulate)\n', ...
    cfg.T_sim, cfg.Hp, cfg.dt_step, cfg.T_sim*cfg.dt_step/3600);

t_all = tic;
env = build_experiment(cfg);
t_build_env = toc(t_all);

t_run = tic;
out = run_layer2(cfg, env);
wall_run = toc(t_run);

fprintf('[run_main_24h] simulazione completata in %.1f min\n', wall_run/60);

%% ---- Metriche ------------------------------------------------------
t_sum = tic;
S = summarize_run(cfg, out, env);
S.greedy_trusted = greedy_trusted;
S.gate_note      = gate_note;
S.wall.env_s     = t_build_env;
S.wall.run_s     = wall_run;
S.wall.summarize_s = toc(t_sum);
S.wall.total_s   = toc(t_all);

%% ---- Salvataggio ---------------------------------------------------
% env ridotto: tutto cio' che serve a ricostruire qualunque figura
% (visibilita', appartenenza a piano/shell, domanda), senza portarsi
% dietro l'intero scenario master.
env_slim = struct();
env_slim.S = env.S;
env_slim.V_pool = env.V_pool(:, 1:cfg.T_sim);
env_slim.H_profile_pool = env.H_profile_pool(:, 1:cfg.T_sim);
env_slim.plane_id_pool = env.plane_id_pool;
if isfield(env,'shell_id_pool'), env_slim.shell_id_pool = env.shell_id_pool; end
env_slim.N_demand = env.N_demand;
env_slim.lambda_t = env.lambda_t;
env_slim.E_max = env.E_max; env_slim.E_min = env.E_min;
env_slim.p_vm_t = env.p_vm_t; env_slim.p_base = env.p_base;

raw_file = fullfile(raw_dir, 'main_24h.mat');
save(raw_file, 'out', 'env_slim', 'cfg', 'greedy_trusted', '-v7.3');

sum_file = fullfile(outdir, 'main_24h_summary.mat');
save(sum_file, 'S');

fprintf('[run_main_24h] salvati:\n  %s\n  %s\n', raw_file, sum_file);

%% ---- Report a schermo ----------------------------------------------
local_report(S, cfg);
end


%% ==================================================================
function local_report(S, cfg)
fprintf('\n');
fprintf('==================================================================\n');
fprintf('  RUN PRINCIPALE 24h -- MPC vs Greedy vs RR vs RR+standby\n');
fprintf('==================================================================\n');
fprintf('Orizzonte : %d slot da %ds = %.1f h\n', ...
    cfg.T_sim, cfg.dt_step, cfg.T_sim*cfg.dt_step/3600);
fprintf('Regime    : slot %d-%d (warmup %d)\n', ...
    S.mpc.idx_dec_first, S.mpc.idx_dec_last, S.T_warmup);
if ~S.greedy_trusted
    fprintf('ATTENZIONE: ramo Greedy NON validato (%s)\n', S.gate_note);
end

br = {'mpc','greedy','rr','rr_standby'};
lb = {'MPC','Greedy(Hp=1)','Round-Robin','RR+standby'};

fprintf('\n---- QUALITA'' DEL CONTROLLO ----\n');
fprintf('%-14s %12s %12s %10s %10s %10s\n', ...
    'schema','std(DoD)vis','std(DoD)all','Jain vis','DoD p95','DoD max');
for i = 1:numel(br)
    if ~isfield(S, br{i}), continue; end
    s = S.(br{i});
    fprintf('%-14s %12.4f %12.4f %10.4f %10.4f %10.4f\n', ...
        lb{i}, s.ctrl.std_dod_vis, s.ctrl.std_dod_all, s.ctrl.jain_vis, ...
        s.batt.dist.p95, s.ctrl.dod_max);
end

fprintf('\n---- SERVIZIO E COSTI OPERATIVI ----\n');
fprintf('%-14s %12s %10s %12s %12s %12s\n', ...
    'schema','unmet[VM-sl]','boot','standby','waste[Wh]','underflow[Wh]');
for i = 1:numel(br)
    if ~isfield(S, br{i}), continue; end
    s = S.(br{i});
    fprintf('%-14s %12.1f %10.0f %12.0f %12.1f %12.1f\n', ...
        lb{i}, s.svc.unmet_tot, s.ops.boot_count, s.ops.standby_tot, ...
        s.ops.waste_Wh_tot, s.ops.underflow_Wh_tot);
end

fprintf('\n---- SALUTE BATTERIA ----\n');
fprintf('%-14s %12s %12s %10s %12s %12s\n', ...
    'schema','danno k=2','danno max','Gini','EFC medio','deriva E[Wh]');
for i = 1:numel(br)
    if ~isfield(S, br{i}), continue; end
    s = S.(br{i});
    fprintf('%-14s %12.4f %12.4f %10.3f %12.3f %12.1f\n', ...
        lb{i}, s.batt.damage.k2.total, s.batt.damage.k2.max, ...
        s.batt.damage.k2.gini, s.batt.damage.efc_mean, s.batt.drift.total_Wh);
end
fprintf('(il danno rainflow e'' adimensionale: conta il RAPPORTO fra schemi,\n');
fprintf(' non il valore assoluto. Verificare k=1/1.5/2 in S.<ramo>.batt.damage)\n');

fprintf('\n---- COSTO COMPUTAZIONALE (solo rami con solver) ----\n');
fprintf('%-14s %9s %9s %9s %9s %9s %8s\n', ...
    'schema','solve p50','solve p95','solve max','build p50','par.ratio','cens%');
for i = 1:2
    if ~isfield(S, br{i}), continue; end
    k = S.(br{i}).comp;
    pr = NaN; if isfield(k,'parallel_ratio_p50'), pr = k.parallel_ratio_p50; end
    cr = NaN; if isfield(k,'censor_rate'), cr = 100*k.censor_rate; end
    fprintf('%-14s %9.3f %9.3f %9.3f %9.3f %9.2f %8.2f\n', ...
        lb{i}, k.solvertime_p50, k.solvertime_p95, k.solvertime_max, ...
        k.buildtime_p50, pr, cr);
end

% Confronti sintetici (solo se il riferimento esiste)
if isfield(S,'mpc') && isfield(S,'rr')
    imp_vis = 100*(1 - S.mpc.ctrl.std_dod_vis / S.rr.ctrl.std_dod_vis);
    imp_all = 100*(1 - S.mpc.ctrl.std_dod_all / S.rr.ctrl.std_dod_all);
    fprintf('\nMiglioramento MPC vs RR : %.1f%% (vis-only)  %.1f%% (globale)\n', imp_vis, imp_all);
end
if isfield(S,'mpc') && isfield(S,'greedy') && S.greedy_trusted
    val_ant = 100*(1 - S.mpc.ctrl.std_dod_vis / S.greedy.ctrl.std_dod_vis);
    fprintf('Valore anticipazione (MPC vs Greedy): %.1f%%\n', val_ant);
end
if isfield(S,'rr') && isfield(S,'rr_standby')
    d = S.rr_standby.ops.standby_tot;
    fprintf('Standby non conteggiato dall''RR storico: %.0f VM-slot\n', d);
end
fprintf('==================================================================\n');
end
