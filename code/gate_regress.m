function G = gate_regress(baseline_file)
%% ================================================================
%  GATE_REGRESS -- A1: invarianti esatti dell'ambiente e della
%  strumentazione.
%
%  Confronta le traiettorie prodotte dal codice ATTUALE con la baseline
%  in regress_baseline.mat (catturata il 29/9 dal driver monolitico,
%  quindi PRE-riformulazione del 30/9).
%
%  ATTENZIONE -- NON E' UN TEST DI CORRETTEZZA DEL SOLVER.
%  L'uguaglianza bit-a-bit delle traiettorie non e' un criterio valido
%  per i rami che passano dal MIQP. Con MIPGap=1e-3 Gurobi si ferma al
%  primo incumbent entro lo 0.1% dal bound: due formulazioni (o due
%  versioni) esplorano cammini di branching diversi e possono restituire
%  allocazioni diverse ma ugualmente ottime. Sotto degenerazione
%  l'ARGMIN non e' nemmeno ben definito, quindi confrontarlo non prova
%  nulla.
%
%  Verificato con gate_solver_equiv (gate A3) a MIPGap=0: la
%  formulazione attuale e quella pre-riformulazione danno lo STESSO
%  ottimo -- max|dobj|=2.0e-10 su MPC con 0 slot di differenza, 2.1e-14
%  sul greedy, dove l'unico slot con n diverso ha obiettivo identico.
%  Le differenze di traiettoria sono quindi degenerazione, non errori.
%
%  Questo gate verifica percio' solo cio' che DEVE valere esattamente:
%    - RR bit-a-bit (non passa dal solver: deterministico per costruzione)
%    - nessun fallimento del solver e nessun NaN (ambiente sano:
%      e' il controllo che ha intercettato la licenza Gurobi scaduta)
%    - coerenza della variante rr_standby (stessa allocazione dell'RR,
%      energia mai superiore perche' paga lo standby in piu')
%  I delta su MPC e Greedy restano stampati, ma come INFORMATIVI.
% ================================================================

if nargin < 1 || isempty(baseline_file), baseline_file = 'regress_baseline.mat'; end
assert(isfile(baseline_file), 'gate_regress: baseline %s non trovata.', baseline_file);

b = load(baseline_file);

cfg = exp_config();
cfg.T_sim   = b.T_sim;
cfg.Hp      = b.Hp;
cfg.dt_step = b.dt_step;
cfg.verbose = false;
cfg.run_mpc = true; cfg.run_greedy = true; cfg.run_rr = true;
cfg.run_rr_standby = true;

fprintf('[gate_regress] baseline: T_sim=%d Hp=%d dt=%d\n', cfg.T_sim, cfg.Hp, cfg.dt_step);

env = build_experiment(cfg);
out = run_layer2(cfg, env);

T = cfg.T_sim;
G = struct();

%% ---- MPC (informativo) -------------------------------------------
G.mpc.dn   = max(abs(out.mpc.n_log(:,1:T)   - b.n_log(:,1:T)),   [], 'all');
G.mpc.dr   = max(abs(out.mpc.r_log(:,1:T)   - b.r_log(:,1:T)),   [], 'all');
G.mpc.dE   = max(abs(out.mpc.E_log(:,1:T+1) - b.E_log(:,1:T+1)), [], 'all');
G.mpc.dJ   = max(abs(out.mpc.J_log(1:T)     - b.J_log(1:T)),     [], 'all');
G.mpc.dunmet  = max(abs(out.mpc.unmet_log(1:T) - b.unmet_log(1:T)), [], 'all');
G.mpc.dstatus = max(abs(out.mpc.solver_status(1:T) - b.solver_status(1:T)), [], 'all');
G.mpc.dS_t    = max(abs(out.mpc.S_t_log(1:T) - b.S_t_log(1:T)), [], 'all');

%% ---- GREEDY (informativo) ----------------------------------------
G.gr.dn = max(abs(out.greedy.n_log(:,1:T) - b.n_gr_log(:,1:T)), [], 'all');
G.gr.dr = max(abs(out.greedy.r_log(:,1:T) - b.r_gr_log(:,1:T)), [], 'all');
G.gr.dE = max(abs(out.greedy.E_log(:,1:T+1) - b.E_gr_log(:,1:T+1)), [], 'all');
G.gr.dunmet  = max(abs(out.greedy.unmet_log(1:T) - b.unmet_gr_log(1:T)), [], 'all');
G.gr.dstatus = max(abs(out.greedy.solver_status(1:T) - b.solver_status_gr(1:T)), [], 'all');

%% ---- ROUND-ROBIN (invariante esatto) ------------------------------
G.rr.dn = max(abs(out.rr.n_log(:,1:T) - b.n_rr_log(:,1:T)), [], 'all');
G.rr.dE = max(abs(out.rr.E_log(:,1:T+1) - b.E_rr_log(:,1:T+1)), [], 'all');
G.rr.dunmet = max(abs(out.rr.unmet_log(1:T) - b.unmet_rr_log(1:T)), [], 'all');

%% ---- Coerenza della variante RR+standby (nessuna baseline) --------
G.rrs.present = isfield(out, 'rr_standby');
if G.rrs.present
    G.rrs.dn_vs_rr     = max(abs(out.rr_standby.n_log - out.rr.n_log), [], 'all');
    G.rrs.max_E_excess = max(out.rr_standby.E_log - out.rr.E_log, [], 'all');
    G.rrs.standby_slots = sum(out.rr_standby.r_log - out.rr_standby.n_log, 'all');
end

%% ---- Verdetto ----------------------------------------------------
ok_rr     = (G.rr.dn == 0) && (G.rr.dE == 0) && (G.rr.dunmet == 0);
ok_nofail = (G.mpc.dstatus == 0) && (G.gr.dstatus == 0) && ~isnan(G.mpc.dJ);
ok_rrs    = ~G.rrs.present || (G.rrs.dn_vs_rr == 0 && G.rrs.max_E_excess <= 1e-9);

fprintf('\n========== GATE A1: invarianti esatti ==========\n');
fprintf('[info] MPC : dn=%g dr=%g dE=%g dJ=%.2e dunmet=%g dstatus=%g dS_t=%g\n', ...
    G.mpc.dn, G.mpc.dr, G.mpc.dE, G.mpc.dJ, G.mpc.dunmet, G.mpc.dstatus, G.mpc.dS_t);
fprintf('[info] GR  : dn=%g dr=%g dE=%.3g dunmet=%g dstatus=%g\n', ...
    G.gr.dn, G.gr.dr, G.gr.dE, G.gr.dunmet, G.gr.dstatus);
fprintf('       (differenze di allocazione attese: ottimi multipli entro MIPGap -- vedi gate_solver_equiv)\n\n');
fprintf('[INV] RR bit-a-bit        : %d   (dn=%g dE=%g dunmet=%g)\n', ...
    ok_rr, G.rr.dn, G.rr.dE, G.rr.dunmet);
fprintf('[INV] nessun fallimento   : %d   (dstatus MPC=%g GR=%g)\n', ...
    ok_nofail, G.mpc.dstatus, G.gr.dstatus);
if G.rrs.present
    fprintf('[INV] RR+standby coerente : %d   (dn_vs_rr=%g  max_E_excess=%.2e  standby=%g VM-slot)\n', ...
        ok_rrs, G.rrs.dn_vs_rr, G.rrs.max_E_excess, G.rrs.standby_slots);
end

G.pass = ok_rr && ok_nofail && ok_rrs;
if G.pass
    fprintf('\nPASS: invarianti esatti rispettati, ambiente sano.\n');
else
    fprintf('\nFAIL: un invariante esatto e'' violato. NON lanciare la campagna.\n');
end
fprintf('================================================\n');
end
