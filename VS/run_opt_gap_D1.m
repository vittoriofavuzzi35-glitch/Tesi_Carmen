function D1 = run_opt_gap_D1(outfile)
%% ================================================================
%  RUN_OPT_GAP_D1  -- Gate di correttezza sul fixing dei binari z
%
%  Il fixing z(idx_fix)=0 in solve_mpc_exact_emax.m (can_sat) rimuove un
%  vincolo esplicito dove la saturazione a E_max e' DIMOSTRABILMENTE
%  impossibile (bound su E, vedi commenti nel solver). Se la dimostrazione
%  e' corretta, il vincolo rimosso non e' mai binding: l'obiettivo
%  ottimo deve restare IDENTICO con e senza il fixing (solo il numero di
%  binari e il tempo di soluzione cambiano).
%
%  Questo script confronta, slot per slot, lo stesso scenario/domanda
%  risolto con p.no_fix=false (operativo) e p.no_fix=true (senza
%  fixing), usando LO STESSO env (stessa realizzazione di N_demand,
%  stesso scenario orbitale) per un confronto ad armi pari.
%
%  Esito atteso: max|Delta objval| < 1e-6 su ogni slot con S_t>0.
%  Se non e' cosi', il fixing (o i big-M da cui e' derivato) e' SBAGLIATO
%  e l'intera formulazione "exact-Emax" va rivista prima di qualunque
%  sweep -- per questo va eseguito PRIMA degli sweep OFAT.
% ================================================================

if nargin < 1 || isempty(outfile), outfile = fullfile('results','opt_gap_D1.mat'); end
out_dir = fileparts(outfile);
if ~isempty(out_dir) && ~isfolder(out_dir), mkdir(out_dir); end

cfg = exp_config();
cfg.T_sim = 120;          % piu' corto: confronto per-step, non serve rappresentativita' estesa
cfg.verbose = false;
cfg.run_greedy = false;   % D1 riguarda solo il ramo MPC (Hp=30 nominale)
cfg.run_rr = false;
cfg.TimeLimit = 60;       % operativo -- se satura qui, il confronto e' inquinato dalla censura,
                           % vedi il controllo esplicito sotto

fprintf('[run_opt_gap_D1] costruzione scenario/domanda (condivisi tra i due run)...\n');
env = build_experiment(cfg);   % cfg.no_fix = false di default

fprintf('[run_opt_gap_D1] run CON fixing (operativo)...\n');
out_fix = run_layer2(cfg, env);

fprintf('[run_opt_gap_D1] run SENZA fixing (p.no_fix=true)...\n');
cfg_nofix = cfg;
env_nofix = env;
env_nofix.p.no_fix = true;   % stesso scenario/domanda, solo il fixing disattivato
out_nofix = run_layer2(cfg_nofix, env_nofix);

%% ---- Confronto per-step ------------------------------------------
mf  = out_fix.mpc;
mnf = out_nofix.mpc;

valid = (mf.S_t_log > 0) & ~isnan(mf.objval_log) & ~isnan(mnf.objval_log);
delta_obj = mnf.objval_log(valid) - mf.objval_log(valid);
rel_delta = abs(delta_obj) ./ max(abs(mf.objval_log(valid)), 1e-9);

D1 = struct();
D1.n_slots_valid = sum(valid);
D1.max_abs_delta_obj = max(abs(delta_obj));
D1.max_rel_delta_obj = max(rel_delta);
D1.median_abs_delta_obj = median(abs(delta_obj));
D1.censored_fix   = mean(mf.censored_log(valid));
D1.censored_nofix = mean(mnf.censored_log(valid));

D1.solvertime_fix_p50   = median(mf.solvertime_log(valid), 'omitnan');
D1.solvertime_nofix_p50 = median(mnf.solvertime_log(valid), 'omitnan');
D1.nodecount_fix_p50    = median(mf.nodecount_log(valid), 'omitnan');
D1.nodecount_nofix_p50  = median(mnf.nodecount_log(valid), 'omitnan');
D1.n_bin_fix_p50    = median(mf.n_bin_log(valid), 'omitnan');
D1.n_bin_nofix_p50  = median(mnf.n_bin_log(valid), 'omitnan');

D1.speedup_solvertime = D1.solvertime_nofix_p50 / max(D1.solvertime_fix_p50, 1e-9);
D1.speedup_nodecount  = D1.nodecount_nofix_p50 / max(D1.nodecount_fix_p50, 1e-9);

D1.gate_pass = (D1.max_abs_delta_obj < 1e-6);

D1.delta_obj_series = delta_obj;
D1.solvertime_fix_series   = mf.solvertime_log(valid);
D1.solvertime_nofix_series = mnf.solvertime_log(valid);
D1.nodecount_fix_series    = mf.nodecount_log(valid);
D1.nodecount_nofix_series  = mnf.nodecount_log(valid);

fprintf('\n========== GATE D1: fixing z esatto? ==========\n');
fprintf('Slot validi (S_t>0, objval disponibile) : %d\n', D1.n_slots_valid);
fprintf('max |Delta objval|                       : %.3e\n', D1.max_abs_delta_obj);
fprintf('max |Delta objval| relativo               : %.3e\n', D1.max_rel_delta_obj);
fprintf('censor rate (fix / no-fix)                : %.1f%% / %.1f%%\n', ...
    100*D1.censored_fix, 100*D1.censored_nofix);
fprintf('solvertime mediano (fix / no-fix)          : %.3fs / %.3fs  (speedup %.2fx)\n', ...
    D1.solvertime_fix_p50, D1.solvertime_nofix_p50, D1.speedup_solvertime);
fprintf('nodecount mediano  (fix / no-fix)          : %.0f / %.0f  (speedup %.2fx)\n', ...
    D1.nodecount_fix_p50, D1.nodecount_nofix_p50, D1.speedup_nodecount);
fprintf('n_bin mediano      (fix / no-fix)          : %.0f / %.0f\n', ...
    D1.n_bin_fix_p50, D1.n_bin_nofix_p50);
if D1.gate_pass
    fprintf('GATE: PASS (fixing dimostrabilmente esatto, |Delta|<1e-6)\n');
else
    fprintf(2, 'GATE: FAIL -- il fixing cambia la soluzione ottima. Rivedere can_sat/big-M prima di procedere.\n');
end
fprintf('================================================\n');

save(outfile, 'D1', 'cfg');
fprintf('[run_opt_gap_D1] salvato in %s\n', outfile);
end
