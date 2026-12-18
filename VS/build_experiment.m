function env = build_experiment(cfg)
%% ================================================================
%  BUILD_EXPERIMENT
%  Estrazione delle Sezioni 2, 3 e 5 del driver originale
%  (NEWE0_MPC_Block2_reduced_visibility.m): carica/genera lo scenario
%  orbitale, esegue il Layer 1 per ottenere la domanda N_demand(t) e la
%  serie p_vm_t(t), costruisce le strutture statiche (ops, p) passate
%  ad ogni chiamata del solver, e risolve lo stato iniziale (warm start).
%
%  Puro rispetto alla cwd A PARTE l'invariante su scenario_data.mat
%  (nome fisso, imposto da layer1_params/layer1_demand_series): vedi
%  ensure_scenario.m.
% ================================================================

%% ---- Scenario orbitale (Sezione 2) --------------------------------
scen = ensure_scenario(cfg);

S               = scen.S_pool;
pool_rows       = setdiff(1:size(scen.V,1), scen.root_idx);
V_pool_full     = scen.V(pool_rows, :);
H_profile_full  = scen.H_profile_real(pool_rows, :);
plane_id_pool   = scen.plane_id_pool;
% shell_id_pool: presente in scenario_data.mat ma non propagato finora.
% Serve alla diagnostica per shell (pool_diag.m). Fallback a NaN se uno
% scenario vecchio in cache non lo contiene.
if isfield(scen, 'shell_id_pool')
    shell_id_pool = scen.shell_id_pool;
else
    shell_id_pool = nan(1, S);
end

% ---- Finestra [t0, t0+T_sim+Hp-1] dentro lo scenario master (Fase 2) --
% t0=1 (default) riproduce esattamente il comportamento Fase 1 (nessuna
% finestra: T_total_master == T_sim+Hp, win_idx = 1:T_total_master).
t0 = cfg.t0;
win_len = cfg.T_sim + cfg.Hp;
T_total_master = scen.T_total;
assert(t0 >= 1 && t0 + win_len - 1 <= T_total_master, ...
    ['build_experiment: finestra [t0=%d, %d] eccede lo scenario master ' ...
     '(T_total=%d). Aumentare cfg.scenario_T_total o ridurre t0/T_sim/Hp.'], ...
    t0, t0+win_len-1, T_total_master);
win_idx = t0 : (t0 + win_len - 1);

V_pool         = V_pool_full(:, win_idx);
H_profile_pool = H_profile_full(:, win_idx);
T_total        = win_len;   % lunghezza della finestra effettivamente usata a valle

E_max  = cfg.E_max_val * ones(S,1);
E_min  = cfg.E_min_val * ones(S,1);
p_base = cfg.p_base_val * ones(S,1);

fprintf('Visibilita'' media pool = %.2f su %d satelliti (min=%d, max=%d)\n', ...
    mean(sum(V_pool,1)), S, min(sum(V_pool,1)), max(sum(V_pool,1)));

%% ---- Layer 1: domanda N_demand(t), lambda(t), p_vm(t) (Sezione 3) --
L1 = layer1_params(cfg.dt_step, cfg.p_base_val, cfg.p_standby, cfg.n_max_s);

% IMPORTANTE: layer1_demand_series aggancia le fasce orarie a
% ds.sampleTimes(1:T_total) (ore reali dall'inizio scenario, t=1=ora 0).
% Va quindi chiamata sull'intero T_total_master (non sulla sola
% finestra win_len), altrimenti con t0>1 le fasce orarie verrebbero
% ricalcolate come se la finestra iniziasse a mezzanotte anziche' alla
% sua vera ora del giorno -- si ritaglia SOLO dopo la chiamata.
cfg_L1_scaled = cfg.cfg_L1;
cfg_L1_scaled.phases(:,3) = cfg_L1_scaled.phases(:,3) * cfg.lambda_scale;

[N_demand_full, lambda_t_full, l1log] = layer1_demand_series(T_total_master, cfg.dt_step, ...
    cfg.alpha_L1, L1, cfg_L1_scaled);

assert(numel(N_demand_full) == T_total_master, 'N_demand deve avere T_total_master elementi.');
assert(all(isfinite(N_demand_full)) && all(N_demand_full >= 1), 'N_demand non valido.');

N_demand = N_demand_full(win_idx);
lambda_t = lambda_t_full(win_idx);
% l1log resta sul master intero (non ritagliato): usato solo dal driver
% interattivo (Sezione 8, sempre a t0=1/T_sim=1440, dove coincide con la
% finestra), non dagli script di sweep di Fase 2.

rho_t  = lambda_t .* L1.tau_p ./ (L1.r_vm .* N_demand);
p_vm_t = (L1.P_idle + rho_t .* L1.r_vm .* L1.k_p .* L1.f_core^3) * cfg.dt_step/3600;

Power_var_W_check = N_demand .* (L1.P_idle + rho_t .* L1.r_vm .* L1.k_p .* L1.f_core^3);
Power_var_W_L1     = N_demand .* L1.P_idle + lambda_t .* L1.tau_p .* L1.k_p .* L1.f_core^3;
assert(max(abs(Power_var_W_check - Power_var_W_L1)) < 1e-6, ...
    'p_vm_t disallineato da Power_var del Layer 1: controllare la derivazione di rho_t.');

%% ---- Warm start (E0) ---------------------------------------------
switch cfg.E0_mode
    case 'file'
        d = load(cfg.E0_file, 'E0_MPC_new', 'E0_gr_new', 'E0_rr_new');
        E0_MPC_new = d.E0_MPC_new; E0_gr_new = d.E0_gr_new; E0_rr_new = d.E0_rr_new;
        for wname = {'E0_MPC_new', 'E0_gr_new', 'E0_rr_new'}
            wv = eval(wname{1});
            assert(numel(wv) == S, ...
                ['%s: %s ha %d elementi ma lo scenario ha S=%d satelliti.\n' ...
                 'Rigenerare %s per questo scenario (o usare cfg.E0_mode=''warmup'').'], ...
                 cfg.E0_file, wname{1}, numel(wv), S, cfg.E0_file);
            assert(all(wv >= cfg.E_min_val - 1e-9) && all(wv <= cfg.E_max_val + 1e-9), ...
                ['%s: %s esce da [E_min, E_max] = [%g, %g] (range trovato [%g, %g]).'], ...
                 cfg.E0_file, wname{1}, cfg.E_min_val, cfg.E_max_val, min(wv), max(wv));
        end

    case 'flat'
        E0_flat = 0.95 * cfg.E_max_val * ones(S,1);
        E0_MPC_new = E0_flat; E0_gr_new = E0_flat; E0_rr_new = E0_flat;

    case 'warmup'
        % Round-robin per cfg.E0_warmup_slots slot a partire da 0.95*E_max,
        % senza chiamare il solver (economico). Lo stato finale e' condiviso
        % dai tre rami: serve solo a smorzare il transiente iniziale, non a
        % differenziare le tre policy.
        E_w = 0.95 * cfg.E_max_val * ones(S,1);
        n_warm = min(cfg.E0_warmup_slots, T_total - 1);
        rr_pointer_w = 1;
        for tw = 1:n_warm
            vis_idx = find(V_pool(:,tw) == 1);
            n_vis   = numel(vis_idx);
            base = zeros(S,1);
            if n_vis > 0
                base_val = floor(N_demand(tw) / n_vis) * ones(n_vis,1);
                rem      = N_demand(tw) - sum(base_val);
                if rem > 0
                    order = mod((rr_pointer_w:rr_pointer_w+rem-1) - 1, n_vis) + 1;
                    base_val(order) = base_val(order) + 1;
                end
                base(vis_idx) = min(base_val, cfg.n_max_s);
                rr_pointer_w = mod(rr_pointer_w + rem - 1, max(n_vis,1)) + 1;
            end
            E_w = max(E_min, min(E_max, E_w + H_profile_pool(:,tw) - p_vm_t(tw)*base - p_base));
        end
        E0_MPC_new = E_w; E0_gr_new = E_w; E0_rr_new = E_w;

    otherwise
        error('build_experiment: cfg.E0_mode sconosciuto (%s).', cfg.E0_mode);
end

%% ---- YALMIP/Gurobi settings + struct parametri statici (Sezione 5) --
ops = sdpsettings( ...
    'solver', 'gurobi', ...
    'verbose', 0, ...
    'gurobi.TimeLimit', cfg.TimeLimit, ...
    'gurobi.MIPGap', cfg.MIPGap, ...
    'gurobi.Presolve', cfg.Presolve, ...
    'gurobi.Threads', cfg.Threads, ...
    'gurobi.Seed', cfg.gurobi_seed, ...
    'savesolveroutput', cfg.instrument, ...
    'savesolverinput', cfg.instrument);

p = struct( ...
    'p_standby', cfg.p_standby, ...
    'n_max_s', cfg.n_max_s, 'w', cfg.w, 'Hp', cfg.Hp, ...
    'C_boot', cfg.C_boot, ...
    'alpha', cfg.alpha, 'beta', cfg.beta, 'gamma', cfg.gamma, ...
    'W_deficit', cfg.W_deficit, 'ops', ops, 'w_short', cfg.w_short, ...
    'w_standby', cfg.w_standby, 'no_fix', cfg.no_fix);

%% ---- Output --------------------------------------------------------
env = struct();
env.S = S; env.T_total = T_total;
env.V_pool = V_pool; env.H_profile_pool = H_profile_pool;
env.plane_id_pool = plane_id_pool;
env.shell_id_pool = shell_id_pool;
env.E_max = E_max; env.E_min = E_min; env.p_base = p_base;
env.L1 = L1; env.N_demand = N_demand; env.lambda_t = lambda_t; env.l1log = l1log;
env.p_vm_t = p_vm_t;
env.E0_MPC_new = E0_MPC_new; env.E0_gr_new = E0_gr_new; env.E0_rr_new = E0_rr_new;
env.ops = ops; env.p = p;

end
