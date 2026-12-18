# Satellite Edge Computing: dimensionamento (Layer 1) e controllo MPC energy-aware (Layer 2)

Codice MATLAB e risultati della tesi magistrale su Satellite Edge Computing.
Il **Layer 1** (Cap. 3) dimensiona il pool di macchine virtuali con un modello a code e un vincolo di neutralita' energetica.
Il **Layer 2** (Cap. 4) e' un controllore MPC (Model Predictive Control) energy-aware formulato come MIQP con YALMIP e risolto con Gurobi: alloca le VM sui satelliti visibili su un orizzonte di predizione Hp.
La radice della repo contiene la campagna sperimentale finale con orizzonte nominale **Hp = 20** (24 h simulate, 1440 slot da 60 s, 80 satelliti).

## Requisiti

- MATLAB (usato R2025b).
- YALMIP e Gurobi (usato Gurobi 13.0.2, interfaccia MATLAB). Entrambi devono essere nel path di MATLAB (nessun `addpath` e' fatto dal codice); serve una licenza Gurobi valida.
- Il Layer 1 (`layer1/`) e gli script di sola analisi su dati gia' presenti non richiedono Gurobi.

## Struttura della repo

```
code/        Codice del Layer 2 e test (cwd = code/ per tutti gli script)
  exp_config.m                  configurazione dell'esperimento (Hp = 20, TimeLimit 60 s, MIPGap 1e-3, 4 thread)
  launch_Hp20.m                 punto di ingresso: gate di validazione + campagna di sweep
  run_campaign_C.m              orchestratore degli sweep (S_pool, lambda, MIPGap) e dell'esperimento D2
  run_sweep_ofat.m              sweep one-factor-at-a-time con salvataggio e ripresa dopo ogni punto
  run_opt_gap_D2.m              confronto ottimizzazione ridotta ai satelliti visibili vs estesa a tutti
  build_experiment.m, run_layer2.m, solve_mpc_exact_emax.m, eval_policy_cost.m,
  summarize_run.m, battery_health.m, pool_diag.m     costruzione scenario, MPC, Greedy/Round-robin, metriche
  ensure_scenario.m, generate_scenario_data_multishell.m   generazione dello scenario orbitale/energetico
  layer1_params.m, layer1_sizing.m, layer1_energy_cap.m, layer1_demand_series.m   motore Layer 1 usato dal Layer 2
  analyze_spool.m               analisi S_pool + lambda (Tab. §4.5.6)
  make_tables_mipgap_lambda.m   tabelle MIPGap e lambda
  gate_regress.m, gate_solver_equiv.m, gate_fixing_equiv.m, test_layer1_regression.m   test (vedi sotto)
  solve_mpc_prereform.m, layer1_sizing_reference.m   versioni di riferimento usate dai test
  scenario_data.mat, warm_E0.mat, regress_baseline.mat   dati di ingresso e baseline dei test
layer1/      Analisi parametrica del Layer 1 (Cap. 3)
  layer1_analysis.m             genera le figure del Cap. 3 (cwd = layer1/)
  scenario_data.mat             copia di code/scenario_data.mat (lo script la legge dalla cwd)
  figs_L1/                      figure del Cap. 3 usate in tesi
raw/         Risultati grezzi (.mat) e script di analisi del Layer 2
  hp/                           Hp_20_TL60.mat (run nominale) + confronto_tre_vie.m, figs_tre_vie/
  hp_sweep/                     Hp_{1,10,30,40}_TL60.mat + figs_Hp/ (figure e tab_Hp_sweep.csv)
  spool/, lambda/, mipgap/      risultati degli sweep S_pool, lambda, MIPGap
  d2/                           D2_24h.mat + compare_reduced_full.m, figs_D2/
  load_regime_analysis.m, underflow_localization.m, figs_load/   analisi del regime di carico
tables/      Tabelle degli sweep S_pool, lambda, MIPGap (.csv e .tex)
gate_A2_fixing_gap0.mat, gate_A3_solver_equiv_gap0.mat   esito dei gate di validazione (letti anche da run_sweep_ofat)
sweep_*_index.mat, opt_gap_D2_24h.mat                    indici di riepilogo degli sweep e di D2
```

## Come riprodurre

### (a) Campagna Layer 2

Con cwd = `code/` (YALMIP e Gurobi nel path):

```matlab
cd code
launch_Hp20
```
oppure da shell: `matlab -batch "launch_Hp20" -logfile ../campaign_Hp20.log`.

`launch_Hp20` esegue in ordine: (1) gate A3 (equivalenza delle formulazioni a MIPGap = 0) e gate A2 (equivalenza del fixing dei binari), a Hp = 20; se uno fallisce la campagna non parte (se i due `gate_*.mat` in radice esistono, i gate sono saltati); (2) `run_campaign_C('..')`: sweep di S_pool (20, 40, 60), lambda (0.6x, 0.8x), MIPGap, poi l'esperimento D2 (ridotto vs esteso). L'output e' scritto nella radice della repo (`raw/...`, `sweep_*_index.mat`, `opt_gap_D2_24h.mat`).
Ogni punto simula 24 h (1440 slot) con un MIQP per slot. La durata stimata della campagna e' di circa 4 h in totale (S_pool ~0.2 h, lambda ~0.5 h, MIPGap ~1.4 h, D2 ~1.7 h); per riferimento, i tempi misurati dello sweep su Hp sono 1.2, 2.7, 8.3, 65 e 320 minuti per Hp = 1, 10, 20, 30, 40 (colonna `wall_min` di `raw/hp_sweep/figs_Hp/tab_Hp_sweep.csv`). Il salvataggio avviene dopo ogni punto e una nuova esecuzione salta i punti gia' completati. I tempi dipendono dalla macchina; le work units Gurobi riportate nelle tabelle sono invece deterministiche.
Il run nominale (Hp = 20, TL = 60 s) e' gia' in `raw/hp/Hp_20_TL60.mat` e non viene rieseguito dalla campagna.

Attenzione: a differenza degli sweep, l'esperimento D2 viene **sempre** rieseguito da zero e sovrascrive `raw/d2/D2_24h.mat` e `opt_gap_D2_24h.mat`; i tempi misurati saranno quelli della nuova macchina, quindi diversi da quelli delle Tab. 4.7-4.8. Per conservare i risultati della tesi, copiare prima quei due file. Analogamente, se `ensure_scenario` rigenera lo scenario, sovrascrive `code/scenario_data.mat`.

### (b) Script di analisi (usano i dati gia' presenti, senza Gurobi)

| Script | cwd | Output |
|---|---|---|
| `analyze_spool` | `code/` | `tables/tab_spool*.csv/.tex`; crea anche `figs/fig_spool_rho.*` (figura ausiliaria, non usata in tesi) |
| `make_tables_mipgap_lambda` | `code/` | `tables/tab_mipgap.*`, `tables/tab_lambda.*` |
| `load_regime_analysis.m` | `raw/` | `raw/figs_load/LR_1*`, `LR_2*`, `tab_load_regime.csv` (richiede un solo .mat in `raw/hp/`) |
| `underflow_localization.m` | `raw/` | `raw/figs_load/tab_underflow_*.csv` |
| `confronto_tre_vie.m` | `raw/hp/` | `raw/hp/figs_tre_vie/` (figure e `tab_tre_vie.csv`) |
| `compare_reduced_full.m` | `raw/d2/` | `raw/d2/figs_D2/` (figure e `tab_D2_*.csv`) |
| `layer1_analysis.m` | `layer1/` | `layer1/figs_L1/L1_*` |

### (c) Test

Con cwd = `code/`:

- `gate_regress('regress_baseline.mat')`: invarianti esatti dell'ambiente e della strumentazione rispetto alla baseline pre-riformulazione (non e' un test di correttezza del solver).
- `gate_solver_equiv`: equivalenza dell'ottimo tra la formulazione attuale e quella pre-riformulazione (MIPGap = 0).
- `gate_fixing_equiv`: equivalenza con e senza fixing dei binari (MIPGap = 0).
- `test_layer1_regression`: il motore `layer1_sizing.m` riproduce `layer1_sizing_reference.m` (motore originale).

I due gate di equivalenza sono lunghi (richiedono Gurobi); i loro esiti per Hp = 20 sono gia' salvati in `gate_A2_fixing_gap0.mat` e `gate_A3_solver_equiv_gap0.mat`.

## Corrispondenza tesi -> file -> script

| Risultato in tesi | File | Script generatore |
|---|---|---|
| Tab. 3.1 (parametri Layer 1) | `code/layer1_params.m`, `layer1/layer1_analysis.m` | (valori definiti negli script) |
| Fig. 3.7-3.11 | `layer1/figs_L1/` (L1_1; L1_6 e L1_8; L1_11; L1_13; L1_3a-f) | `layer1/layer1_analysis.m` |
| Tab. 4.1, 4.2, 4.4, 4.5 (parametri) | `code/exp_config.m`, `code/scenario_data.mat`, `code/warm_E0.mat` | `code/exp_config.m`, `code/generate_scenario_data_multishell.m`, `code/build_experiment.m`, `code/solve_mpc_exact_emax.m` |
| Fig. 4.5-4.9 e §4.5.5 (sweep Hp) | `raw/hp_sweep/figs_Hp/` (A1_1-A1_6, B1a, B2, B3a, B3c, B4_1; `tab_Hp_sweep.csv`), dati `raw/hp_sweep/Hp_{1,10,30,40}_TL60.mat` e `raw/hp/Hp_20_TL60.mat` | script delle figure non incluso (vedi Limiti); dati prodotti da `code/run_sweep_ofat.m` |
| §4.5.6 (regime di carico) + Fig. 4.10 | `tables/tab_spool.csv`, `raw/figs_load/tab_underflow_localization.csv`, `raw/figs_load/LR_1*`, `LR_2*` | `code/analyze_spool.m`, `raw/underflow_localization.m`, `raw/load_regime_analysis.m` |
| Tab. 4.6 (MIPGap) | `tables/tab_mipgap.csv` / `.tex` | `code/make_tables_mipgap_lambda.m` |
| Tab. 4.7, 4.8 + Fig. 4.11, 4.12 (ridotto vs esteso) | `raw/d2/figs_D2/tab_D2_*.csv`, `D1_per_slot_time_distribution.*`, `D4_computational_scaling.*` | `raw/d2/compare_reduced_full.m` (dati da `code/run_opt_gap_D2.m`) |
| Tab. 4.9 + Fig. 4.13-4.16 (Round-robin / Greedy / MPC) | `raw/hp/figs_tre_vie/` (`tab_tre_vie.csv`; C1, C2, D1, S1a-c, S2a-c) | `raw/hp/confronto_tre_vie.m` |

## Limiti noti

- Le Fig. 3.1-3.6 (confronto Whitt/Allen-Cunneen, Taylor/partial freezing, regimi di Cs^2) non sono riproducibili da questa repo: ne' lo script ne' i file sono inclusi.
- Lo script che ha disegnato le figure dello sweep Hp (Fig. 4.5-4.9) non e' incluso; sono presenti le figure e i dati grezzi.
- Le Fig. 4.1-4.4 sono schemi, non prodotti dal codice.
- I dati dello sweep Hp per Hp = 1, 10, 30, 40 (`raw/hp_sweep/`) provengono da una campagna precedente identica a questa salvo Hp (analisi one-factor-at-a-time); `sweep_Hp_index_from0210.mat` ne e' l'indice. Rilanciando lo sweep con `run_sweep_ofat({'Hp'}, ...)` i file sarebbero scritti in `raw/hp/`: in quel caso, in `raw/load_regime_analysis.m` impostare `cfg_plot.baseline_file = 'Hp_20_TL60.mat'`, altrimenti lo script si ferma perche' trova piu' di un .mat in `raw/hp/`.
- `layer1/scenario_data.mat` e' una copia di `code/scenario_data.mat`.
- `ensure_scenario.m` usa una cache dello scenario in `%LOCALAPPDATA%` (Windows); su altri sistemi usa una cartella relativa `layer2_scenario_cache`.
- I file `.mat` conservano al loro interno percorsi del PC su cui sono stati generati (campo `raw_file`); non sono usati dal codice.
