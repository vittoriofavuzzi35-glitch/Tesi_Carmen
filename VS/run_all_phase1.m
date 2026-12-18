%% RUN_ALL_PHASE1
%  Esegue in sequenza il gate D1, lo sweep OFAT (Hp + MIPGap) e la
%  generazione di figure/tabelle della Fase 1 (vedi piano). Pensato per
%  girare in background senza supervisione: si ferma con un errore
%  esplicito se il gate D1 fallisce (la formulazione andrebbe rivista
%  prima di fidarsi di qualunque sweep).

fprintf('\n############## FASE 1: GATE D1 ##############\n');
D1 = run_opt_gap_D1(fullfile('results','opt_gap_D1.mat')); %#ok<NASGU>
d = load(fullfile('results','opt_gap_D1.mat'), 'D1');
if ~d.D1.gate_pass
    error('run_all_phase1: GATE D1 FALLITO (max|Delta objval|=%.3e >= 1e-6). Fermato.', ...
        d.D1.max_abs_delta_obj);
end

fprintf('\n############## FASE 1: SWEEP OFAT (Hp, MIPGap) ##############\n');
run_sweep_ofat({'Hp','mipgap'}, fullfile('results','sweep_incremental.mat'));

fprintf('\n############## FASE 1: FIGURE E TABELLE ##############\n');
fig_problem_size(fullfile('results','sweep_incremental.mat'));
fig_time_vs_hp(fullfile('results','sweep_incremental.mat'));
fig_mipgap_tradeoff(fullfile('results','sweep_incremental.mat'));
fig_fixing_effect(fullfile('results','opt_gap_D1.mat'));
make_tables(fullfile('results','sweep_incremental.mat'), fullfile('results','tables_computational.txt'));

fprintf('\n############## FASE 1 COMPLETA ##############\n');
