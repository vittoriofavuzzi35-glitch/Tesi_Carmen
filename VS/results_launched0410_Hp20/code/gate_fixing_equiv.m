function G = gate_fixing_equiv(T_test, outfile, mipgap, Hp)
%% ================================================================
%  GATE_FIXING_EQUIV -- D1 fatto correttamente: il fixing dei binari z
%  cambia la soluzione ottima?
%
%  IL FIXING. In solve_mpc_exact_emax, dove nemmeno la ricarica massima
%  puo' portare E a E_max, la saturazione e' impossibile e z viene
%  forzato a 0 (can_sat / idx_fix). Se la dimostrazione e' corretta, il
%  vincolo rimosso non e' mai attivo: l'ottimo deve restare IDENTICO,
%  cambiano solo numero di binari e tempo di soluzione.
%
%  PERCHE' NON SI PUO' USARE run_opt_gap_D1.m COSI' COM'E'. Quello
%  script lancia DUE run_layer2 indipendenti (con e senza fixing) e poi
%  confronta objval slot per slot. Ma appena i due run scelgono
%  allocazioni diverse -- cosa lecita sotto degenerazione -- gli stati E
%  divergono, e da li' in poi confronta l'obiettivo di PROBLEMI DIVERSI.
%  Il confronto e' valido solo finche' le traiettorie restano agganciate,
%  cioe' per caso. (Passava nel settembre '26 con 4e-10; dopo la
%  riformulazione della media del DoD dava 6.4e-02 relativo, che non e'
%  una regressione del fixing ma l'effetto di quella divergenza.)
%
%  TEST CORRETTO, come in gate_solver_equiv: STATO CONDIVISO. Ad ogni
%  slot entrambe le varianti ricevono gli stessi (E_cur, n_prev, r_prev,
%  n_hist) presi da UNA traiettoria di riferimento, e si confronta il
%  valore ottimo. E a MIPGap=0: col gap operativo (1e-3) due modelli
%  diversi possono fermarsi su incumbent diversi entro la tolleranza, e
%  qualunque differenza sotto il gap non prova nulla.
%
%  L'obiettivo e' ricostruito dalle componenti J_* restituite dal
%  solver, con gli stessi pesi dell'obiettivo interno.
% ================================================================

if nargin < 1 || isempty(T_test),  T_test  = 120; end
if nargin < 2 || isempty(outfile), outfile = ''; end
if nargin < 3 || isempty(mipgap),  mipgap  = 0; end
if nargin < 4 || isempty(Hp),      Hp      = 20; end   % nominale Hp20

cfg = exp_config();
cfg.T_sim = T_test; cfg.Hp = Hp; cfg.verbose = false;
cfg.MIPGap = mipgap;
cfg.run_mpc = false; cfg.run_greedy = false;
cfg.run_rr = false; cfg.run_rr_standby = false;
env = build_experiment(cfg);

S = env.S; w = cfg.w; n_max_s = cfg.n_max_s;
E_cur = env.E0_MPC_new;
n_prev = zeros(S,1); r_prev = zeros(S,1); n_hist = zeros(S, w-1);

dobj = nan(1,T_test); dn = nan(1,T_test);
obj_fix_log = nan(1,T_test);
nbin_fix = nan(1,T_test); nbin_nofix = nan(1,T_test);
st_fix = nan(1,T_test);   st_nofix = nan(1,T_test);
nodes_fix = nan(1,T_test); nodes_nofix = nan(1,T_test);
frac_fixed = nan(1,T_test);
nties = 0;

fprintf('[gate_fixing_equiv] Hp=%d, %d slot, stato condiviso, MIPGap=%g\n', Hp, T_test, mipgap);

for t = 1:T_test
    vis_idx = find(env.V_pool(:,t) == 1);
    S_t = numel(vis_idx);
    if S_t == 0, continue; end

    p_call = env.p;
    p_call.Hp     = Hp;
    p_call.E_min  = env.E_min(vis_idx);
    p_call.E_max  = env.E_max(vis_idx);
    p_call.p_base = env.p_base(vis_idx);
    p_call.p_vm   = env.p_vm_t(t)*ones(1, Hp);

    H_hor_t = env.H_profile_pool(vis_idx, t : t+Hp-1);
    V_hor_t = env.V_pool(vis_idx,        t : t+Hp-1);

    % --- CON fixing (operativo) ---
    p_fix = p_call; p_fix.no_fix = false;
    [nA, rA, dA, bA, eA, uA, ~, sA, stA, ~, dgA] = solve_mpc_exact_emax( ...
        E_cur(vis_idx), n_prev(vis_idx), r_prev(vis_idx), n_hist(vis_idx,:), ...
        H_hor_t, V_hor_t, env.N_demand(t), p_fix);

    % --- SENZA fixing, STESSO stato ---
    p_nofix = p_call; p_nofix.no_fix = true;
    [nB, ~, dB, bB, eB, uB, ~, sB, stB, ~, dgB] = solve_mpc_exact_emax( ...
        E_cur(vis_idx), n_prev(vis_idx), r_prev(vis_idx), n_hist(vis_idx,:), ...
        H_hor_t, V_hor_t, env.N_demand(t), p_nofix);

    objA = cfg.alpha*dA + cfg.beta*bA + cfg.gamma*eA + ...
           cfg.W_deficit*uA + cfg.w_short*sA + cfg.w_standby*stA;
    objB = cfg.alpha*dB + cfg.beta*bB + cfg.gamma*eB + ...
           cfg.W_deficit*uB + cfg.w_short*sB + cfg.w_standby*stB;

    dobj(t) = abs(objA - objB);
    dn(t)   = max(abs(round(nA) - round(nB)));
    obj_fix_log(t) = objA;
    if dn(t) > 0 && dobj(t) < 1e-6, nties = nties + 1; end

    nbin_fix(t) = dgA.n_bin; nbin_nofix(t) = dgB.n_bin;
    st_fix(t) = dgA.solvertime; st_nofix(t) = dgB.solvertime;
    nodes_fix(t) = dgA.nodecount; nodes_nofix(t) = dgB.nodecount;
    frac_fixed(t) = dgA.frac_fixed;

    % avanza la traiettoria di riferimento con la variante OPERATIVA
    n_val = zeros(S,1); r_val = zeros(S,1);
    n_val(vis_idx) = max(0, min(n_max_s, round(nA)));
    r_val(vis_idx) = max(n_val(vis_idx), min(n_max_s, round(rA)));
    nonvis = setdiff((1:S)', vis_idx);
    if ~isempty(nonvis)
        n_val(nonvis) = 0;
        if w > 1, r_val(nonvis) = max(n_hist(nonvis,:), [], 2); else, r_val(nonvis) = 0; end
    end
    E_cur = max(env.E_min, min(env.E_max, ...
        E_cur + env.H_profile_pool(:,t) - env.p_vm_t(t)*n_val ...
        - cfg.p_standby*(r_val-n_val) - env.p_base));
    n_prev = n_val; r_prev = r_val;
    if w > 1, n_hist = [n_hist(:,2:end), n_val]; end
end

G = struct();
G.Hp = Hp; G.mipgap = mipgap; G.T_test = T_test;
G.n_slot_valid = sum(~isnan(dobj));
G.dobj_max     = max(dobj, [], 'omitnan');
G.dobj_rel_max = max(dobj ./ max(abs(obj_fix_log), 1e-12), [], 'omitnan');
G.dobj_median  = median(dobj, 'omitnan');
G.dn_max       = max(dn, [], 'omitnan');
G.n_slot_diff  = sum(dn > 0);
G.n_ties       = nties;
G.dobj = dobj; G.dn = dn;

% Effetto del fixing su dimensione e sforzo: il beneficio da riportare
% in tesi, una volta accertata l'equivalenza.
G.nbin_fix_p50   = median(nbin_fix, 'omitnan');
G.nbin_nofix_p50 = median(nbin_nofix, 'omitnan');
G.frac_fixed_mean = mean(frac_fixed, 'omitnan');
G.solvertime_fix_p50   = median(st_fix, 'omitnan');
G.solvertime_nofix_p50 = median(st_nofix, 'omitnan');
G.speedup_p50 = G.solvertime_nofix_p50 / max(G.solvertime_fix_p50, eps);
G.nodes_fix_p50   = median(nodes_fix, 'omitnan');
G.nodes_nofix_p50 = median(nodes_nofix, 'omitnan');

if mipgap == 0, G.tol = 1e-6; else, G.tol = mipgap; end
G.pass = G.dobj_rel_max < G.tol;

fprintf('\n========== GATE D1 (fixing z, stato condiviso) ==========\n');
fprintf('  slot validi             : %d\n', G.n_slot_valid);
fprintf('  max |dobj|              : %.3e\n', G.dobj_max);
fprintf('  max |dobj| relativo     : %.3e   (tolleranza %g)\n', G.dobj_rel_max, G.tol);
fprintf('  slot con n diverso      : %d / %d  (max |dn| = %g)\n', ...
    G.n_slot_diff, G.n_slot_valid, G.dn_max);
fprintf('  di cui ottimi multipli  : %d\n', G.n_ties);
fprintf('  --- effetto del fixing ---\n');
fprintf('  binari (fix / no-fix)   : %.0f / %.0f   (fissati in media %.1f%%)\n', ...
    G.nbin_fix_p50, G.nbin_nofix_p50, 100*G.frac_fixed_mean);
fprintf('  solvertime p50          : %.3fs / %.3fs   (speedup %.2fx)\n', ...
    G.solvertime_fix_p50, G.solvertime_nofix_p50, G.speedup_p50);
fprintf('  nodi B&B p50            : %.0f / %.0f\n', G.nodes_fix_p50, G.nodes_nofix_p50);
if G.pass
    fprintf('  -> PASS: il fixing NON cambia l''ottimo. E'' dimostrabilmente esatto.\n');
else
    fprintf('  -> FAIL: il fixing cambia l''ottimo. Rivedere can_sat / big-M.\n');
    fprintf('     Primo slot colpevole: %d\n', ...
        find(dobj ./ max(abs(obj_fix_log),1e-12) >= G.tol, 1));
end
fprintf('=========================================================\n');

if ~isempty(outfile)
    d = fileparts(outfile);
    if ~isempty(d) && ~isfolder(d), mkdir(d); end
    save(outfile, 'G');
    fprintf('[gate_fixing_equiv] salvato in %s\n', outfile);
end
end
