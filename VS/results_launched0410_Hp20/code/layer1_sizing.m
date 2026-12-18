function out = layer1_sizing(Lambda, alpha, L1, N_cap)
%% ================================================================
%  LAYER1_SIZING - motore di dimensionamento del Layer 1
% ------------------------------------------------------------------
%  Estratto verbatim dalla funzione locale run_model_energy_aware di
%  layer1_VM.m: la matematica (Allen-Cunneen per E[Wq], probabilita'
%  di completamento entro deadline, utility normalizzata profitto/
%  energia, soluzione in forma chiusa) e' invariata.
%
%  COSA CAMBIA rispetto alla funzione locale
%    1) I ~20 argomenti scalari sono raggruppati nella struct L1
%       (vedi layer1_params.m), cosi' la chiamata dentro un loop
%       temporale non e' posizionale e fragile.
%
%    2) N_cap (cap da energy-neutrality) e' passato DALL'ESTERNO
%       invece di essere ricalcolato qui su Lambda. E' questo che
%       permette di valutarlo una volta sola sulla media giornaliera
%       lambda_bar (l'energy-neutrality e' un'affermazione di lungo
%       periodo; la garanzia istantanea la da' il Block 2, che ha le
%       batterie) e di disattivarlo (N_cap = Inf) per l'ablation.
%       Passando N_cap = floor((S_pool*(P_avg-P_base) - P_dyn(Lambda))
%       /P_idle) il comportamento e' identico a quello originale.
%
%    3) out.feasible: nella versione originale, se il set ammissibile
%       era vuoto, max(-inf) restituiva idxMax = 1 silenziosamente.
%       Innocuo in uno sweep parametrico, produrrebbe un N_demand
%       privo di senso in un loop temporale. Ora e' esplicito e
%       N_opt = NaN: il chiamante decide il fallback.
%
%    4) out.cap_active: dice se il vincolo energetico e' davvero
%       attivo nella soluzione. Serve a misurare quanto morde (vedi
%       ablation in layer1_ablation.m).
% ------------------------------------------------------------------
%  INPUT
%    Lambda : [tasks/s] tasso di arrivo aggregato
%    alpha  : peso del tradeoff, 1 = solo profitto, 0 = solo energia
%    L1     : struct parametri (layer1_params.m)
%    N_cap  : cap superiore su N_VM da energy-neutrality (Inf = off)
%
%  OUTPUT (struct out)
%    N_opt, Profit_opt, Power_var_opt, Power_total_opt, Utility_max
%    N_approx, Profit_cf, Power_var_cf, Power_total_cf
%    feasible, cap_active, Nstab
%% ================================================================

N_VM = (1:L1.N_VM_cap).';

% REQUISITI DI STABILITA'
Nstab = floor(Lambda .* L1.tau_p ./ L1.r_vm) + 1;
rho   = (Lambda * L1.tau_p) ./ (L1.r_vm .* N_VM);

% MODELLO CODA (Allen-Cunneen per E[Wq])
Ewq  = inf(size(N_VM));
Cs2  = (L1.sigma_p / L1.tau_p)^2;
expo = sqrt(2*(L1.r_vm+1)) - 1;

idx_ok = (rho > 0) & (rho < 1);
Ewq(idx_ok) = ((1+Cs2)/2) .* (rho(idx_ok).^expo) ./ ((L1.r_vm/L1.tau_p) .* (1 - rho(idx_ok)));

% CALCOLO DEL PROFITTO
P_ok = zeros(size(N_VM));
idx_p = isfinite(Ewq) & (Ewq > 0);
P_ok(idx_p) = 1 - exp(-L1.Dqueue ./ Ewq(idx_p));
P_ok = min(1, max(0, P_ok));

T_eff   = Lambda .* P_ok;
Revenue = L1.p_task .* T_eff;
Cost    = L1.kappa0 + L1.kappa1 .* N_VM;      % kappa1: costo PER VM
Profit  = Revenue - Cost;

% CALCOLO DELL'ENERGIA
Power_dynamic = Lambda * L1.tau_p * L1.k_p * (L1.f_core^3);  % aggregata, indip. da N_VM
Power_var   = N_VM .* L1.P_idle + Power_dynamic;             % parte controllabile
Power_fixed = L1.S_pool * L1.P_base;                         % overhead sunk, costante
Power_total = Power_var + Power_fixed;

% ISOLAMENTO DEGLI STATI FATTIBILI
%   Lower bound  : stabilita' di coda, dipende da Lambda istantaneo.
%   Upper bound  : energy-neutrality aggregata, ora passato dall'esterno
%                  (vedi nota 2 in testa al file).
feas_prof = (N_VM >= Nstab) & (N_VM <= N_cap);

out.Nstab    = Nstab;
out.feasible = any(feas_prof);

if ~out.feasible
    % Nessuna intersezione fra stabilita' e budget energetico: non
    % esiste un dimensionamento ammissibile per questo (Lambda, N_cap).
    out.N_opt           = NaN;
    out.Profit_opt      = NaN;
    out.Power_var_opt   = NaN;
    out.Power_total_opt = NaN;
    out.Utility_max     = NaN;
    out.N_approx        = NaN;
    out.Profit_cf       = NaN;
    out.Power_var_cf    = NaN;
    out.Power_total_cf  = NaN;
    out.cap_active      = false;
    return;
end

% Normalizzazione (sulla parte controllabile: il termine fisso si
% cancellerebbe comunque algebricamente se incluso)
Profit_norm = zeros(size(N_VM));
Power_norm  = zeros(size(N_VM));

Profit_norm(feas_prof) = (Profit(feas_prof) - L1.P_min_global) ./ (L1.P_max_global - L1.P_min_global);
Power_norm(feas_prof)  = (Power_var(feas_prof) - L1.E_min_global) ./ (L1.E_max_global - L1.E_min_global);

% FUNZIONE OBIETTIVO
Utility = alpha .* Profit_norm - (1 - alpha) .* Power_norm;
Utility(~feas_prof) = -inf;

% RICERCA ESAUSTIVA DELL'OTTIMO
[Utility_max, idxMax] = max(Utility);

out.N_opt           = N_VM(idxMax);
out.Profit_opt      = Profit(idxMax);
out.Power_var_opt   = Power_var(idxMax);
out.Power_total_opt = Power_total(idxMax);
out.Utility_max     = Utility_max;

% Il vincolo energetico e' la leva che decide, non un bound inerte?
out.cap_active = isfinite(N_cap) && (out.N_opt == floor(N_cap));

% --- Soluzione in forma chiusa -----------------------------------
% dP_system/dN_VM = P_idle (NON piu' P_base+P_idle): P_base e' un
% offset costante rispetto a N_VM e si cancella nella derivata.
rho_fixed = 0.55;
a0 = (1-expo)*rho_fixed^expo;
a1 = expo*rho_fixed^(expo-1);
profit_weight = alpha / (L1.P_max_global - L1.P_min_global);
energy_weight = (1-alpha) / (L1.E_max_global - L1.E_min_global);

N_approx = (Lambda*L1.tau_p/L1.r_vm) + ...
    (((1+Cs2)*(a0+a1)*Lambda*L1.tau_p^2)/(2*L1.r_vm^2*L1.Dqueue)) * ...
    log((2*profit_weight*L1.p_task*L1.r_vm^2*L1.Dqueue) / ...
        ((profit_weight*L1.kappa1 + energy_weight*(L1.P_idle + L1.r_vm*L1.k_p*L1.f_core^3)) * ...
         (1+Cs2)*(a0+a1)*L1.tau_p^2));

N_approx = ceil(min(L1.N_VM_cap, max(Nstab, N_approx)));

out.N_approx       = N_approx;
out.Profit_cf      = Profit(N_approx);
out.Power_var_cf   = Power_var(N_approx);
out.Power_total_cf = Power_total(N_approx);

end
