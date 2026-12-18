% FIXTURE DI TEST - copia verbatim del motore locale run_model_energy_aware
% di layer1_VM.m PRIMA del refactor (backup: layer1_VM_original.m).
% Serve solo a test_layer1_regression.m per dimostrare che l'estrazione in
% layer1_sizing.m non ha cambiato la matematica. NON usare in produzione.
function [N_opt, Profit_opt, Power_var_opt, Power_total_opt, Utility_max, ...
          N_approx, Profit_cf, Power_var_cf, Power_total_cf] = layer1_sizing_reference(...
            N_VM_cap, S_pool, r_vm, p_task, kappa0, kappa1, Dqueue, tau_p, sigma_p, Lambda, ...
            P_base, P_idle, k_p, f_core, alpha, P_avg, P_min_global, P_max_global, ...
            E_min_global, E_max_global)

    N_VM = (1:N_VM_cap).';

    % REQUISITI DI STABILITA'
    Nstab = floor(Lambda .* tau_p ./ r_vm) + 1;
    rho = (Lambda * tau_p) ./ (r_vm .* N_VM);

    % MODELLO CODA (Allen-Cunneen per E[Wq])
    Ewq = inf(size(N_VM));
    Cs2  = (sigma_p / tau_p)^2;
    expo = sqrt(2*(r_vm+1)) - 1;

    idx_ok = (rho > 0) & (rho < 1);
    Ewq(idx_ok) = ((1+Cs2)/2) .* (rho(idx_ok).^expo) ./ ((r_vm/tau_p) .* (1 - rho(idx_ok)));

    % CALCOLO DEL PROFITTO
    P_ok = zeros(size(N_VM));
    idx_p = isfinite(Ewq) & (Ewq > 0);
    P_ok(idx_p) = 1 - exp(-Dqueue ./ Ewq(idx_p));
    P_ok = min(1, max(0, P_ok));

    T_eff   = Lambda .* P_ok;
    Revenue = p_task .* T_eff;
    Cost    = kappa0 + kappa1 .* N_VM;      % kappa1: costo PER VM
    Profit  = Revenue - Cost;

    % CALCOLO DELL'ENERGIA
    Power_dynamic = Lambda * tau_p * k_p * (f_core^3);   % aggregata, indip. da N_VM
    Power_var   = N_VM .* P_idle + Power_dynamic;        % parte controllabile
    Power_fixed = S_pool * P_base;                       % overhead sunk, costante
    Power_total = Power_var + Power_fixed;

    % ISOLAMENTO DEGLI STATI FATTIBILI (vincolo di energy-neutrality AGGREGATO)
    %   S_pool*P_avg >= S_pool*P_base + N_VM*P_idle + Power_dynamic
    N_VM_energy_cap = floor((S_pool*(P_avg - P_base) - Power_dynamic) / P_idle);
    feas_prof = (N_VM >= Nstab) & (N_VM <= N_VM_energy_cap);

    % Normalizzazione (sulla parte controllabile: il termine fisso si
    % cancellerebbe comunque algebricamente se incluso)
    Profit_norm = zeros(size(N_VM));
    Power_norm  = zeros(size(N_VM));

    Profit_norm(feas_prof) = (Profit(feas_prof) - P_min_global) ./ (P_max_global - P_min_global);
    Power_norm(feas_prof)  = (Power_var(feas_prof) - E_min_global) ./ (E_max_global - E_min_global);

    % FUNZIONE OBIETTIVO
    Utility = alpha .* Profit_norm - (1 - alpha) .* Power_norm;
    Utility(~feas_prof) = -inf;

    % RICERCA ESAUSTIVA DELL'OTTIMO
    [Utility_max, idxMax] = max(Utility);

    N_opt           = N_VM(idxMax);
    Profit_opt      = Profit(idxMax);
    Power_var_opt   = Power_var(idxMax);
    Power_total_opt = Power_total(idxMax);

    % --- Soluzione in forma chiusa -----------------------------------
    % dP_system/dN_VM = P_idle (NON piu' P_base+P_idle): P_base e' un
    % offset costante rispetto a N_VM e si cancella nella derivata.
    rho_fixed = 0.55;
    a0 = (1-expo)*rho_fixed^expo;
    a1 = expo*rho_fixed^(expo-1);
    profit_weight = alpha / (P_max_global - P_min_global);
    energy_weight = (1-alpha) / (E_max_global - E_min_global);

    N_approx = (Lambda*tau_p/r_vm) + ...
        (((1+Cs2)*(a0+a1)*Lambda*tau_p^2)/(2*r_vm^2*Dqueue)) * ...
        log((2*profit_weight*p_task*r_vm^2*Dqueue) / ...
            ((profit_weight*kappa1 + energy_weight*(P_idle + r_vm*k_p*f_core^3)) * ...
             (1+Cs2)*(a0+a1)*tau_p^2));

    N_approx = ceil(min(N_VM_cap, max(Nstab, N_approx)));

    Profit_cf      = Profit(N_approx);
    Power_var_cf   = Power_var(N_approx);
    Power_total_cf = Power_total(N_approx);

end
