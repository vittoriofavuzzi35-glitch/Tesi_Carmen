%% ================================================================
%  TEST DI REGRESSIONE DEL MOTORE DI LAYER 1
% ------------------------------------------------------------------
%  Dimostra che l'estrazione del motore da funzione locale di
%  layer1_VM.m (run_model_energy_aware) a funzione riutilizzabile
%  (layer1_sizing.m) NON ha cambiato la matematica.
%
%  METODO
%    Si forzano in layer1_params i valori della versione precedente
%    (S_vis_max = 20, P_avg = 276 W, P_base = 170 W, P_idle = 80 W) e si
%    passa il cap energetico valutato sul Lambda corrente: in queste
%    condizioni layer1_sizing deve riprodurre esattamente l'output di
%    layer1_sizing_reference.m, che e' copia verbatim del motore
%    originale.
%
%  DIFFERENZA ATTESA E LEGITTIMA
%    Sui punti (Lambda, alpha) senza set ammissibile, l'originale
%    restituiva silenziosamente N_opt = 1 con Utility = -Inf (artefatto
%    di max(-inf) -> idxMax = 1). La nuova versione restituisce NaN e
%    feasible = false. Il confronto e' quindi fatto sui soli punti
%    ammissibili, e gli infeasible sono contati e riportati.
%% ================================================================

clear; clc;

fprintf('=== REGRESSIONE MOTORE LAYER 1 ===\n\n');

%% --- Parametri della versione precedente -----------------------
opts_legacy = struct( ...
    'S_pool',     20, ...  % nell'originale S_pool era il riferimento ai visibili
    'S_vis_max',  20, ...  % e coincideva col cap: N_VM_cap = n_max*20 = 100
    'S_vis_mean', 20, ...  % non separato nell'originale
    'P_avg',     276, ...  % P_harvesting(460) * p_harvesting(0.6)
    'P_base',    170, ...
    'P_idle',     80, ...
    'verbose', false);

L1 = layer1_params(60, 2.95, 1.333, 5, opts_legacy);

assert(L1.S_pool == 20 && L1.N_VM_cap == 100, 'Override legacy non applicati.');
fprintf('Parametri legacy applicati: S_pool=%d, N_VM_cap=%d, P_avg=%.0f, P_base=%.0f\n', ...
    L1.S_pool, L1.N_VM_cap, L1.P_avg, L1.P_base);
fprintf('Normalizzazione: Profit [%g, %g], Power [%g, %g]\n\n', ...
    L1.P_min_global, L1.P_max_global, L1.E_min_global, L1.E_max_global);

%% --- Sweep di confronto ----------------------------------------
AlphaVET  = [0, 0.2, 0.4, 0.6, 0.8, 1];
LambdaVET = L1.LambdaVET;

nA = numel(AlphaVET);
nL = numel(LambdaVET);

fields = {'N_opt', 'Profit_opt', 'Power_var_opt', 'Power_total_opt', ...
          'Utility_max', 'N_approx', 'Profit_cf', 'Power_var_cf', 'Power_total_cf'};

new = struct(); ref = struct();
for f = fields, new.(f{1}) = nan(nA, nL); ref.(f{1}) = nan(nA, nL); end
feas_new = false(nA, nL);
feas_ref = false(nA, nL);

for a = 1:nA
    for i = 1:nL
        Lambda = LambdaVET(i);
        alpha  = AlphaVET(a);

        N_cap = layer1_energy_cap(Lambda, L1);

        % --- nuovo motore ---
        r = layer1_sizing(Lambda, alpha, L1, N_cap);
        feas_new(a,i) = r.feasible;
        for f = fields, new.(f{1})(a,i) = r.(f{1}); end

        % --- motore di riferimento (verbatim pre-refactor) ---
        [rN, rP, rPv, rPt, rU, rNa, rPcf, rPvcf, rPtcf] = layer1_sizing_reference( ...
            L1.N_VM_cap, L1.S_pool, L1.r_vm, L1.p_task, L1.kappa0, L1.kappa1, ...
            L1.Dqueue, L1.tau_p, L1.sigma_p, Lambda, L1.P_base, L1.P_idle, ...
            L1.k_p, L1.f_core, alpha, L1.P_avg, L1.P_min_global, L1.P_max_global, ...
            L1.E_min_global, L1.E_max_global);

        ref.N_opt(a,i)           = rN;
        ref.Profit_opt(a,i)      = rP;
        ref.Power_var_opt(a,i)   = rPv;
        ref.Power_total_opt(a,i) = rPt;
        ref.Utility_max(a,i)     = rU;
        ref.N_approx(a,i)        = rNa;
        ref.Profit_cf(a,i)       = rPcf;
        ref.Power_var_cf(a,i)    = rPvcf;
        ref.Power_total_cf(a,i)  = rPtcf;

        % L'originale segnalava l'infeasibility solo con Utility = -Inf
        feas_ref(a,i) = isfinite(rU);
    end
end

%% --- Confronto --------------------------------------------------
n_tot = nA*nL;
fprintf('Punti valutati            : %d (%d alpha x %d Lambda)\n', n_tot, nA, nL);
fprintf('Ammissibili (nuovo)       : %d\n', sum(feas_new(:)));
fprintf('Ammissibili (riferimento) : %d\n', sum(feas_ref(:)));

ok_feas = isequal(feas_new, feas_ref);
fprintf('Maschera di ammissibilita'' identica : %s\n\n', string(ok_feas));

mask = feas_ref;   % confronto sui soli punti ammissibili
all_ok = ok_feas;

for f = fields
    A = new.(f{1})(mask);
    B = ref.(f{1})(mask);
    if isequal(A, B)
        fprintf('  %-16s : IDENTICO (bit-per-bit)\n', f{1});
    else
        d = max(abs(A - B));
        rel = d / max(1, max(abs(B)));
        fprintf('  %-16s : DIFFERISCE  max|diff| = %g  (rel %.3g)\n', f{1}, d, rel);
        all_ok = false;
    end
end

fprintf('\n');
if all_ok
    fprintf('*** REGRESSIONE SUPERATA: il refactor non ha cambiato la matematica. ***\n');
else
    error('REGRESSIONE FALLITA: il motore estratto non riproduce l''originale.');
end

%% --- Nota sugli infeasible -------------------------------------
n_infeas = sum(~feas_ref(:));
if n_infeas > 0
    fprintf('\nNota: %d punti (%.1f%%) senza set ammissibile.\n', ...
        n_infeas, 100*n_infeas/n_tot);
    fprintf('      L''originale vi restituiva N_opt = 1 silenziosamente;\n');
    fprintf('      la nuova versione restituisce NaN con feasible = false.\n');
    lam_min_infeas = min(LambdaVET(any(~feas_ref, 1)));
    fprintf('      Primo Lambda infeasible: %g tasks/s\n', lam_min_infeas);
end
