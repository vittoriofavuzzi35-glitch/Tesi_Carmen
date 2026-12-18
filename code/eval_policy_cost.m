function jc = eval_policy_cost(n_log, r_log, E_log, E_max, E_min, cfg)
%% ================================================================
%  EVAL_POLICY_COST
%  Ricalcola, sulle traiettorie REALIZZATE (n_log, r_log, E_log), i
%  termini di costo che nel solver (solve_mpc_exact_emax.m) sono
%  normalizzati su S_t (i satelliti passati al solver in quello step):
%  J_DoD (fairness), J_energy, J_boot, J_standby.
%
%  MOTIVAZIONE (D2 -- confronto ridotto vs completo): il ridotto passa
%  al solver solo i satelliti visibili (S_t~12), il completo tutti gli
%  S (qui S=80). Anche se la normalizzazione S_t*Hp si CANCELLA
%  algebricamente in ciascun termine (numeratore e denominatore scalano
%  allo stesso modo: non e' un artefatto), i due modelli calcolano la
%  fairness rispetto a POPOLAZIONI DI RIFERIMENTO diverse (S_t visibili
%  vs tutti gli S). Questa funzione ricalcola gli stessi termini con
%  una base di riferimento FISSA (sempre tutto S), sulle traiettorie
%  realizzate, per un confronto ad armi pari indipendentemente da quale
%  sottoinsieme il solver ha esplicitamente ottimizzato in ciascuno step.
%
%  NOTA: J_unmet e i termini di waste/short (J_waste, J_short) NON sono
%  ricalcolati qui -- sono gia' confrontabili direttamente dai log fisici
%  (unmet_log in VM-slot, waste_Wh_log/short_Wh_log in Wh), che non hanno
%  alcuna dipendenza da quale sottoinsieme di satelliti e' stato passato
%  al solver: sommarli direttamente da out.mpc e' gia' corretto.
%
%  INPUT:
%    n_log, r_log : [S x T]   VM attive / residenti, realizzate
%    E_log        : [S x T+1] energia batteria, realizzata
%    E_max, E_min : [S x 1]   capacita' batteria per satellite
%    cfg          : struct con C_boot, n_max_s, w (finestra residenza)
%
%  OUTPUT: jc.J_DoD, jc.J_energy, jc.J_boot, jc.J_standby (scalari,
%  stessa scala/unita' dei termini interni al solver).
% ================================================================

S = size(n_log, 1);
T = size(n_log, 2);

DoD_full = 1 - E_log ./ E_max;   % [S x T+1]
DoD      = DoD_full(:, 2:end);   % [S x T], allineato a n_log/r_log

DoD_max = 1 - E_min(1)/E_max(1);
nrm     = S * T;

w_avg    = (1/S) * ones(1, S);
DoD_mean = ones(S,1) * (w_avg * DoD);
DoD_dev  = DoD - DoD_mean;

jc = struct();
jc.J_DoD    = sum(sum(DoD_dev.^2)) / (nrm * DoD_max^2 / 4);
jc.J_energy = sum(sum(DoD.^2)) / (nrm * DoD_max^2);

% Boot: r che cresce rispetto allo step precedente. Il confine iniziale
% (r_prev vero, non nel log) e' trascurabile su T~100+ slot: si usa la
% diff interna al log (T-1 confronti), coerente con come boot_count e'
% gia' riportato altrove (run_sweep_ofat.m).
dboot = max(0, diff(r_log, 1, 2));
jc.J_boot = cfg.C_boot * sum(sum(dboot)) / (nrm * cfg.n_max_s/(cfg.w+1));

jc.J_standby = sum(sum(r_log - n_log)) / (nrm * cfg.n_max_s*(cfg.w-1)/cfg.w);

end
