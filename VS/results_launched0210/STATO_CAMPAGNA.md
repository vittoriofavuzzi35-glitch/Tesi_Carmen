# Stato della campagna sperimentale — `results_launched0210`

Documento di stato della campagna per la sezione Risultati. Aggiornato: 3 ottobre 2026.
Serve a riprendere il lavoro senza dipendere dalla memoria di una conversazione.

---

## 0. Regola metodologica scoperta durante questa campagna (IMPORTANTE)

**Non si verifica l'equivalenza fra due varianti del solver confrontando le traiettorie.**

Appena due varianti scelgono allocazioni *equivalenti ma diverse*, gli stati `E` divergono e da
quel punto in poi si confrontano gli obiettivi di **problemi diversi**. Peggio: sotto degenerazione
(ottimi multipli) l'ARGMIN non è nemmeno ben definito, quindi confrontarlo non prova nulla.

Il test corretto ha **due** requisiti, entrambi necessari:

1. **Stato condiviso**: ad ogni slot entrambe le varianti ricevono gli stessi
   `(E_cur, n_prev, r_prev, n_hist)`, presi da *una* traiettoria di riferimento.
2. **`MIPGap = 0`**: con il gap operativo (1e-3) Gurobi si ferma al primo incumbent entro lo 0.1%
   dal bound; due formulazioni esplorano cammini diversi e possono legittimamente restituire
   soluzioni che differiscono *fino al gap*. Qualunque differenza sotto il gap non dimostra nulla.

Questo errore era presente in **due** gate su cui la tesi avrebbe poggiato (il confronto Greedy del
30/9 e `run_opt_gap_D1.m`). Entrambi sono stati riscritti. Il confronto a gap operativo misurato su
MPC dava `dobj` relativo 8.2e-04 — sotto il gap, cioè nessuna evidenza di errore, letto però come
fallimento.

---

## 1. Blocco A — gate di correttezza: **COMPLETATO, tutti PASS**

Girano su finestra corta (120 slot): sono test di correttezza, non di statistica.

| Gate | Script | File | Esito |
|---|---|---|---|
| A1 invarianti ambiente | `gate_regress.m` | — | **PASS** |
| A2 fixing binari z (D1) | `gate_fixing_equiv.m` | `gate_A2_fixing_gap0.mat` | **PASS** |
| A3 equivalenza riformulazione | `gate_solver_equiv.m` | `gate_A3_solver_equiv_gap0.mat` | **PASS** |

### A3 — la questione Greedy, aperta dal 30/9, è CHIUSA
A `MIPGap=0`, stato condiviso, 120 slot:
- MPC (Hp=30): `max|dobj|` = **2.018e-10**, **0/120** slot con allocazione diversa
- Greedy (Hp=1): `max|dobj|` = **2.143e-14**, 1 slot con `n` diverso (fino a 5 VM) ma **obiettivo identico**

**Conclusione: la riformulazione della media del DoD (variabile ausiliaria `m`) è ESATTA.**
La divergenza del Greedy è **degenerazione**, non un bug: a `Hp=1` l'assenza di orizzonte lascia
moltissime parità, e una riformulazione equivalente sposta il tie-break. **I numeri del Greedy sono
utilizzabili in tesi.** Il flag `greedy_trusted` viene letto da questo file dagli script di run.

### A2 — il fixing dei binari è esatto, ma rende poco alla taglia nominale
- `max|dobj|` = 2.763e-10, **0/120** slot diversi → il fixing non cambia mai l'ottimo
- 75.7% dei binari `z` fissati in media, ma **speedup di soli 1.10×** (p50 0.462s vs 0.509s)
- Nodi B&B p50: 138 (con fix) vs 115 (senza)

Da verificare se il beneficio sia maggiore nel caso "completo" di D2 (S=80), dove il modello è ~6×
più grande. Alla taglia ridotta (S_t≈12) il fixing è corretto ma quasi ininfluente sui tempi.

### A1 — invarianti esatti
RR bit-a-bit identico alla baseline, 0 fallimenti solver, variante RR+standby coerente
(stessa allocazione dell'RR, energia mai superiore, **819 VM-slot** di standby che l'RR storico non paga).

I delta su MPC/Greedy in questo gate sono **informativi, non diagnostici** (vedi §0).

---

## 2. Modifiche al codice (tutte additive, gate passati dopo)

| File | Modifica |
|---|---|
| `solve_mpc_exact_emax.m` | aggiunti `cpu_build`, `cpu_solve`, `work` (unità deterministiche Gurobi), `runtime` |
| `run_layer2.m` | Greedy non perde più i log `J_*`/`underflow`; RR logga `r_log`/`underflow`/`S_t`; nuovo ramo **RR+standby**; guardia fail-fast; checkpoint periodico |
| `build_experiment.m` | propagato `shell_id_pool` (serve a `pool_diag`) |
| `exp_config.m` | `run_rr_standby`, `checkpoint_every`, `checkpoint_file` |

### Guardia fail-fast — perché esiste
La licenza Gurobi è scaduta il 2/10. Con solver non raggiungibile, `run_layer2` ripiegava
sull'allocazione precedente e **tirava dritto**: produceva traiettorie complete, batterie che
evolvono e figure di aspetto normale, tutte prive di significato e indistinguibili da quelle buone.
Ora, se il tasso di fallimento *hard* (nessun incumbent) supera il 20% dopo almeno 20 slot, la run
si interrompe con errore. Un time limit **con** incumbent non è un fallimento e non conta.
Verificato: scatta al 20° slot con solver irraggiungibile, silente sui run normali.

### Nuovi moduli
- `summarize_run.m` — **unico** punto di calcolo delle metriche, usato sia dal run principale sia
  dagli sweep. Regola: ogni grandezza temporale è salvata anche come **serie per-slot**, così
  percentili/boxplot/CDF sono ricostruibili ovunque.
- `battery_health.m` — rainflow (k=1/1.5/2), CDF del DoD, percentili, frazioni sopra soglia,
  inviluppo temporale, equità cumulativa, **deriva energetica**.
- `pool_diag.m` — diagnostica per pool orbitale e per shell, eclissi, dati per heatmap satellite×tempo.
- `run_main_24h.m` — Blocco B1.
- `gate_regress.m`, `gate_solver_equiv.m`, `gate_fixing_equiv.m` — i tre gate.
- `solve_mpc_prereform.m` — copia del solver pre-riformulazione, solo per il gate A3.

---

## 3. Blocco B — run principale: **IN CORSO**

`run_main_24h.m`, lanciato 3/10 ~09:28, atteso ~1.5h.
MPC + Greedy + RR + RR+standby, `T_sim=1440`, `Hp=30`, `dt=60s`.

Output attesi:
- `raw/main/main_24h.mat` — traiettorie complete + serie per-slot + env ridotto
- `main_24h_summary.mat` — riassunti di `summarize_run`

**Attenzione**: è partito *prima* che il checkpoint fosse implementato, quindi è monolitico
(salva solo alla fine) e con `verbose=false` non mostra avanzamento nel log.

---

## 4. Blocco C — sweep: **DA FARE**

Tutti a `T_sim=1440`. `run_sweep_ofat.m` va ancora esteso con lo schema di salvataggio nuovo
(`raw/<campagna>/<key>.mat` + index) e la griglia `S20`.

| # | Campagna | Griglia | Costo stimato |
|---|---|---|---|
| C1 | Sweep `Hp` | 1, 10, 20, 30(nom), 40 | ~7.5h |
| C2 | D2 ridotto vs completo | Hp=30 | ~11h |
| C3 | Sweep `MIPGap` | 1e-2, 1e-3(nom), 1e-4, 0 × TL 60/600 | ~10h |
| C4 | Sweep `lambda` | 0.6×, 0.8× | ~3.7h |
| C5 | Sweep `S_pool` | 20, 40, 60, 80(nom) | ~1.5h |

**Decisioni prese con l'utente:**
- `Hp=50` **escluso** dal rilancio: già noto come oltre il ginocchio dai dati Fase 2
  (17.3% censura, `mipgap_p95`=0.034); 12h di calcolo non aggiungerebbero nulla.
- `S20` aggiunto: oggi `unmet=0` in *ogni* configurazione mai eseguita, il sistema non viene mai
  stressato fino al fallimento. `S20` dovrebbe dare i primi numeri di deficit reali.
- `lambda` può solo **scendere** (il picco nominale è già al 97% del tetto `L1.LambdaVET`).
  Lo stress *verso l'alto* si ottiene riducendo l'offerta, cioè su `S_pool`, non su λ.

**Protezioni per l'esecuzione non presidiata:**
- `TimeLimit=60` per risoluzione (già attivo)
- `cfg.wall_budget_s` per punto
- salvataggio dopo ogni punto + resume (già in `run_sweep_ofat.m`)
- `cfg.checkpoint_every` dentro il singolo punto lungo (nuovo)
- try/catch per campagna nello script di orchestrazione (**da aggiungere**)
- **disattivare la sospensione di Windows** (`powercfg /change standby-timeout-ac 0`):
  è già costata una notte in passato (42 slot di avanzamento in ~13h)

---

## 5. Da tenere a mente per la lettura dei risultati

- **Deriva energetica**: già nello smoke test differiva molto fra schemi (MPC +1991 Wh,
  RR +1230 Wh su 1h). L'MPC non ha costo terminale e può scaricare verso fine orizzonte. Se la
  deriva differisce anche a 24h, **i confronti sul DoD ne sono alterati e va dichiarato**.
- **RR non paga lo standby**: l'RR storico è avvantaggiato nel bilancio energetico. Per questo esiste
  la variante RR+standby; le claim sulla salute batteria vanno fatte contro quella.
- **Danno rainflow**: adimensionale, l'esponente `k` non è calibrato su una cella reale. Conta il
  **rapporto** fra schemi, non il valore assoluto, e va mostrato che l'ordinamento è stabile per
  k = 1, 1.5, 2.
- **Parallelismo**: rapporto CPU/wall nel solve ≈ 3.53 su 4 thread pinnati nello smoke test.

---

## 6. Corpus vecchio in `results/` — NON mescolare

Il fix di riformulazione del 30/9 13:22 taglia in due il corpus precedente. In `results/`:
- **post-fix, utilizzabili**: `sweep_fase2_12h.mat`, `opt_gap_D2.mat`, `sweep_incremental_postfix.mat` (solo asse Hp)
- **pre-fix**: `sweep_incremental.mat` (l'asse MIPGap non è mai stato rilanciato), `opt_gap_D1.mat`
- `../results.txt` (4/9) e le figure `fig_confronto_*` (29/9) sono entrambi pre-fix e su finestre
  diverse da 24h: **non usarli** come riferimento, vengono rigenerati da questa campagna.
