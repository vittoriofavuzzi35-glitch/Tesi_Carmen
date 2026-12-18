%% RUN_ALL_PHASE2
%  Esegue in sequenza: la griglia 12h (Hp esteso a Hp=1, S_pool, lambda),
%  il confronto ridotto-vs-completo D2, e la generazione di tutte le
%  figure/tabelle di Fase 2 (vedi piano). Pensato per girare in
%  background senza supervisione. Il run finale a 24h sulla
%  configurazione scelta (punto 2.3 del piano) NON e' incluso qui:
%  richiede prima di leggere i risultati di questa griglia per scegliere
%  la configurazione, quindi resta un passo manuale successivo.

fprintf('\n############## FASE 2: GRIGLIA 12h (Hp, S_pool, lambda) ##############\n');
grid_opts = struct('T_sim', 720, 't0', 361, 'wall_budget_s', 3000, ...
                    'scenario_T_total', 1500, 'include_hp1', true);
run_sweep_ofat({'Hp','Spool','lambda'}, fullfile('results','sweep_fase2_12h.mat'), grid_opts);

fprintf('\n############## FASE 2: D2 (ridotto vs completo) ##############\n');
run_opt_gap_D2(fullfile('results','opt_gap_D2.mat'));

fprintf('\n############## FASE 2: FIGURE E TABELLE ##############\n');
sweepfile = fullfile('results','sweep_fase2_12h.mat');
fig_problem_size(sweepfile);
fig_time_vs_hp(sweepfile);
fig_quality_vs_hp(sweepfile);
fig_quality_vs_spool(sweepfile);
fig_quality_vs_lambda(sweepfile);
fig_reduced_vs_full(fullfile('results','opt_gap_D2.mat'));
make_tables(sweepfile, fullfile('results','tables_fase2.txt'));

fprintf('\n############## FASE 2 COMPLETA ##############\n');
fprintf('Prossimo passo MANUALE: scegliere la configurazione finale dai risultati\n');
fprintf('sopra e rilanciarla a T_sim=1440 (24h) per le statistiche complete.\n');
