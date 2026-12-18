# Campagna `results_launched0410_Hp20` — Hp nominale = 20

Aperta il 4 ottobre 2026. Gemella di `../results_launched0210/` (Hp=30), che resta **intatta e
riproducibile**: qui nessun file originale è stato modificato, tutto il codice è copiato.

## Perché
Il Pareto dello sweep Hp (p95 del solve contro la riduzione di std(DoD) rispetto al Greedy) indica
Hp=20 come ginocchio:

| Hp | p95 del solve | std(DoD) vis. | riduzione vs Greedy | J_total |
|---|---|---|---|---|
| 10 | 0.15 s | 0.0574 | 48.0% | 0.184 |
| 20 | 0.66 s | 0.0412 | 62.6% | 0.137 |
| 30 | 9.2 s | 0.0302 | 72.7% | 0.113 |
| 40 | 60 s (TL) | 0.0289 | 73.8% | 0.130 |

La scelta fra Hp=20 e Hp=30 **non è ancora definitiva**: per questo esistono due campagne parallele.

## Cosa è riusato da `results_launched0210`, senza rilanciarlo
- **Sweep Hp** → `sweep_Hp_index_from0210.mat`. È un OFAT: i cfg di Hp_20 e Hp_30 differiscono solo per `Hp`
  (e per il nome del checkpoint), quindi resta valido. Nei grafici va marcato come nominale Hp_20, non Hp_30.
- **Run principale a 4 rami** → `raw/hp/Hp_20_TL60.mat`. Contiene MPC, Greedy, RR e RR+standby a 24h, il
  summary completo (ctrl, svc, ops, obj, comp, batt, pool) e le traiettorie complete. Sostituisce
  `run_main_24h`.

## Codice (`code/`): copie con queste sole differenze
- `exp_config.m`: `cfg.Hp = 20`
- outdir `'results_launched0210'` → `'..'` (in `run_campaign_C`, `run_main_24h`, `run_sweep_ofat`); D2 →
  `../opt_gap_D2.mat`
- gate: valori di default a Hp=20; `run_sweep_ofat`: `is_nom = (lv == 20)`
- `run_opt_gap_D2`: `wall_budget_s` = 6h (prima 14h)
- `run_campaign_C`: niente asse Hp; guardia contro il codice stale (cwd e `which exp_config` devono stare
  in `code/`, e Hp deve valere 20)
- `launch_Hp20.m`: gate A3 e A2 a Hp=20 (MIPGap=0, stato condiviso, 120 slot), poi il Blocco C. Se un
  gate fallisce, la campagna non parte.

Lancio: `matlab -batch "launch_Hp20" -logfile ../campaign_Hp20.log` con cwd = `code/`.
Stima: circa 4h in totale (S_pool ~0.2h, lambda ~0.5h, MIPGap ~1.4h, D2 ~1.7h).

## D2 a Hp=30 in pausa (`resume_D2_Hp30/`)
D2 della campagna Hp=30 è stato fermato subito dopo il checkpoint t=800/1440 del ramo completo, per non
contaminare i tempi di solve della campagna Hp=20. Il ritmo misurato è ~43.7 s/slot, quindi i 640 slot
mancanti richiedono ~7.8h.
- Il checkpoint è in `../results_launched0210/ckpt_D2_full_mpc.mat`, con un backup `..._t800_backup.mat`.
  Il ramo ridotto è già su disco in `D2_stage_ridotto.mat`.
- `resume_D2_Hp30/` contiene una copia del codice Hp=30 originale, con il resume aggiunto **solo** a
  `run_layer2.m` (`cfg.resume_ckpt`) e a `run_opt_gap_D2.m`, che lo attiva da solo se il checkpoint esiste.
- Fedeltà: `test_resume_fidelity(60,30)` dà **PASS**, con differenza 0 su n, r, E e J rispetto alla run
  monolitica.
- Per riprendere, con cwd = `resume_D2_Hp30/`:
  `matlab -batch "D2 = run_opt_gap_D2('../../results_launched0210/opt_gap_D2_24h.mat');"`
  I tempi di solve degli slot 801–1440 verranno da una sessione diversa: va annotato.
