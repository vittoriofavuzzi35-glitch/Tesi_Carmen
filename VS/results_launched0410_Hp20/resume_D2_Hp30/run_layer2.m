function out = run_layer2(cfg, env)
%% ================================================================
%  RUN_LAYER2
%  Estrazione AS-IS delle Sezioni 4 (init), 6 (loop MPC), 6bis
%  (Round-Robin) e 6bis-2 (Greedy = MPC con Hp=1) del driver originale
%  (NEWE0_MPC_Block2_reduced_visibility.m). Nessuna logica cambiata:
%  stessa dinamica, stesso ordine delle operazioni, stessi fallback su
%  errcode~=0. L'unica aggiunta e' la strumentazione (build/wall time,
%  conteggio variabili/vincoli, mipgap/nodecount) gia' esposta da
%  solve_mpc_exact_emax.m in `dg`, qui semplicemente loggata.
%
%  n_prev/r_prev/n_hist sono variabili LOCALI a ciascun ramo (MPC vs
%  Greedy): non c'e' condivisione di stato tra i due loop, replicando
%  esattamente il comportamento del driver originale (dove il ramo
%  Greedy li reinizializza esplicitamente prima del proprio ciclo).
%
%  cfg.wall_budget_s (default Inf nel driver interattivo): se il tempo
%  totale del loop MPC lo supera, il loop si interrompe e
%  out.mpc.truncated=true, out.mpc.t_stop=ultimo slot completato. Usato
%  dagli script di sweep per non far esplodere il caso peggiore; il
%  driver interattivo non lo attiva mai (Inf).
% ================================================================

S = env.S; T_sim = cfg.T_sim; Hp = cfg.Hp; w = cfg.w; n_max_s = cfg.n_max_s;
V_pool = env.V_pool; H_profile_pool = env.H_profile_pool;
E_max = env.E_max; E_min = env.E_min; p_base = env.p_base;
p_vm_t = env.p_vm_t; N_demand = env.N_demand; p_standby = cfg.p_standby;
p = env.p;

out = struct();

%% ================================================================
%  RAMO MPC (Sezioni 4 + 6)
% ================================================================
if cfg.run_mpc
    mpc = local_init_logs(S, T_sim);
    E_cur = env.E0_MPC_new;
    n_prev = zeros(S,1); r_prev = zeros(S,1); n_hist = zeros(S, w-1);
    mpc.E_log(:,1) = E_cur; mpc.DoD_log(:,1) = 1 - E_cur ./ E_max;

    if cfg.verbose, fprintf('\n=== MPC: simulazione ===\n'); end
    rng(cfg.seed);

    t_wall_start = tic;
    mpc.truncated = false; mpc.t_stop = T_sim;
    n_hard_fail = 0;   % slot in cui il solver non ha dato ALCUN incumbent

    % RESUME (solo in questa copia, resume_D2_Hp30): riparte da un checkpoint
    % di local_checkpoint. Lo stato che il loop porta da uno slot al
    % successivo e' solo (E_cur, n_prev, r_prev, n_hist): tutto ricostruibile
    % dai log salvati. A parita' di stato il problema di ogni slot e'
    % identico, quindi le decisioni coincidono con quelle della run
    % monolitica (verificato da test_resume_fidelity.m).
    t_first = 1;
    if isfield(cfg, 'resume_ckpt') && ~isempty(cfg.resume_ckpt)
        ckd = load(cfg.resume_ckpt, 'ck'); ck = ckd.ck;
        assert(strcmp(ck.branch, 'mpc') && ck.cfg.Hp == cfg.Hp && ck.cfg.T_sim == T_sim && ...
            ck.cfg.reduced_visibility == cfg.reduced_visibility && ck.cfg.MIPGap == cfg.MIPGap && ...
            ck.cfg.TimeLimit == cfg.TimeLimit, 'run_layer2:resumeMismatch', ...
            'checkpoint %s incompatibile con cfg', cfg.resume_ckpt);
        tc = ck.t_done;
        mpc = ck.logs;
        mpc.truncated = false; mpc.t_stop = T_sim;
        E_cur  = mpc.E_log(:, tc+1);
        n_prev = mpc.n_log(:, tc); r_prev = mpc.r_log(:, tc);
        if w > 1, n_hist = mpc.n_log(:, tc-w+2:tc); end
        n_hard_fail = sum(~ismember(mpc.solver_status(1:tc), [0 3]));
        t_first = tc + 1;
        fprintf('[run_layer2] RESUME da %s: t_done=%d, riparto da t=%d\n', cfg.resume_ckpt, tc, t_first);
    end

    for t = t_first:T_sim
        if toc(t_wall_start) > cfg.wall_budget_s
            mpc.truncated = true; mpc.t_stop = t - 1;
            warning('run_layer2(MPC): wall_budget_s=%.0f superato a t=%d, run troncata.', ...
                cfg.wall_budget_s, t);
            break;
        end

        if cfg.reduced_visibility
            vis_idx = find(V_pool(:,t) == 1);
        else
            % Modello "completo" (D2): tutti gli S satelliti passati al
            % solver ad ogni step. V_hor_t forza comunque n=0 sui non
            % visibili per ogni k dell'orizzonte (vincolo 0<=n<=n_max*V_hor),
            % quindi e' una restrizione valida del completo, non
            % un'approssimazione diversa -- vedi run_opt_gap_D2.m.
            vis_idx = (1:S)';
        end
        nonvis_idx = setdiff((1:S)', vis_idx);
        S_t        = numel(vis_idx);
        mpc.S_t_log(t) = S_t;

        n_val = zeros(S,1); r_val = zeros(S,1);

        if S_t == 0
            JDoD=0; Jboot=0; Jenergy=0; Junmet=1; Jwaste=0; Jshort=0; Jstandby=0; errcode=0;
        else
            H_hor_t = H_profile_pool(vis_idx, t : t+Hp-1);
            V_hor_t = V_pool(vis_idx, t : t+Hp-1);

            p_call = p;
            p_call.E_min  = E_min(vis_idx);
            p_call.E_max  = E_max(vis_idx);
            p_call.p_base = p_base(vis_idx);
            p_call.p_vm   = p_vm_t(t)*ones(1, Hp);

            [n_sub, r_sub, JDoD, Jboot, Jenergy, Junmet, Jwaste, Jshort, Jstandby, errcode, dg] = ...
                solve_mpc_exact_emax(E_cur(vis_idx), n_prev(vis_idx), r_prev(vis_idx), ...
                    n_hist(vis_idx,:), H_hor_t, V_hor_t, N_demand(t), p_call);

            mpc = local_apply_diag(mpc, t, dg);

            n_candidate = round(n_sub(:,1));
            r_candidate = round(r_sub(:,1));
            has_incumbent = ~any(isnan(n_candidate)) && ~any(isnan(r_candidate));

            if errcode == 0 || (errcode == 3 && has_incumbent)
                n_val(vis_idx) = max(0, min(n_max_s, n_candidate));
                r_val(vis_idx) = max(n_val(vis_idx), min(n_max_s, r_candidate));
                if errcode == 3 && cfg.verbose
                    warning('t=%3d | Time limit (gap non chiuso), uso incumbent su S_t=%d.', t, S_t);
                end
            else
                if cfg.verbose
                    warning('t=%3d | Solver issue (code %d), nessun incumbent. Riuso allocazione precedente.', t, errcode);
                end
                n_val = n_prev; r_val = r_prev;
                n_hard_fail = n_hard_fail + 1;
                local_guard_fail(n_hard_fail, t, cfg, 'MPC', errcode);
            end
        end

        if ~isempty(nonvis_idx)
            n_val(nonvis_idx) = 0;
            if w > 1
                r_val(nonvis_idx) = max(n_hist(nonvis_idx, :), [], 2);
            else
                r_val(nonvis_idx) = 0;
            end
        end

        mpc.unmet_log(t) = max(0, N_demand(t) - sum(n_val));
        mpc.solver_status(t) = errcode;

        mpc.J_DoD_log(t) = JDoD; mpc.J_boot_log(t) = Jboot; mpc.J_energy_log(t) = Jenergy;
        mpc.J_unmet_log(t) = Junmet; mpc.J_waste_log(t) = Jwaste; mpc.J_short_log(t) = Jshort;
        mpc.J_standby_log(t) = Jstandby;
        mpc.J_log(t) = cfg.alpha*JDoD + cfg.beta*Jboot + cfg.gamma*Jenergy + ...
            cfg.W_deficit*Junmet + cfg.w_short*Jshort + cfg.w_standby*Jstandby;

        H_t = H_profile_pool(:, t);
        E_next_raw = E_cur + H_t - p_vm_t(t)*n_val - p_standby*(r_val-n_val) - p_base;
        E_next = max(E_min, min(E_max, E_next_raw));

        mpc.waste_log(t)     = sum(max(0, E_next_raw - E_max));
        mpc.underflow_log(t) = sum(max(0, E_min - E_next_raw));

        mpc.n_log(:,t) = n_val; mpc.r_log(:,t) = r_val;
        mpc.E_log(:,t+1) = E_next; mpc.DoD_log(:,t+1) = 1 - E_next ./ E_max;

        E_cur = E_next; n_prev = n_val; r_prev = r_val;
        if w > 1, n_hist = [n_hist(:,2:end), n_val]; end

        local_checkpoint(cfg, mpc, t, 'mpc');

        if cfg.verbose
            fprintf('t=%3d | J=%.4f | aDoD=%.2e bBoot=%.2e gEn=%.2e Wunmet=%.2e wWaste=%.2e wShort=%.2e wSb=%.2e\n', ...
                t, mpc.J_log(t), cfg.alpha*JDoD, cfg.beta*Jboot, cfg.gamma*Jenergy, ...
                cfg.W_deficit*Junmet, Jwaste, cfg.w_short*Jshort, cfg.w_standby*Jstandby);
        end
    end

    mpc.wall_total = toc(t_wall_start);
    if cfg.verbose
        fprintf('\n=== Simulation complete | Solver failures: %d/%d | Unmet totale: %.1f VM-slot ===\n', ...
            sum(mpc.solver_status ~= 0), T_sim, sum(mpc.unmet_log));
    end
    out.mpc = mpc;
end

%% ================================================================
%  RAMO ROUND-ROBIN (Sezione 6bis)
% ================================================================
if cfg.run_rr
    rng(cfg.seed);
    E_rr = env.E0_rr_new;
    rr = struct();
    rr.n_log = zeros(S, T_sim); rr.E_log = zeros(S, T_sim+1); rr.DoD_log = zeros(S, T_sim+1);
    rr.waste_log = zeros(1, T_sim); rr.unmet_log = zeros(1, T_sim);
    rr.E_log(:,1) = E_rr; rr.DoD_log(:,1) = 1 - E_rr ./ E_max;
    % Log aggiuntivi (additivi: non entrano nel bilancio energetico del
    % ramo RR storico, che resta bit-a-bit invariato).
    rr.r_log = zeros(S, T_sim); rr.underflow_log = zeros(1, T_sim);
    rr.S_t_log = zeros(1, T_sim);

    % ---- Variante RR con standby conteggiato -------------------------
    % Stessa identica allocazione n dell'RR storico (calcolata una sola
    % volta nel loop sotto), ma con il consumo di standby p_standby*(r-n)
    % addebitato come per MPC e Greedy. Serve perche' l'RR storico NON
    % paga lo standby: e' quindi avvantaggiato nel bilancio energetico, e
    % un confronto sulla salute della batteria contro MPC/Greedy sarebbe
    % viziato a favore del baseline.
    do_rrs = isfield(cfg,'run_rr_standby') && cfg.run_rr_standby;
    if do_rrs
        E_rrs = env.E0_rr_new;
        rrs = struct();
        rrs.n_log = zeros(S, T_sim); rrs.r_log = zeros(S, T_sim);
        rrs.E_log = zeros(S, T_sim+1); rrs.DoD_log = zeros(S, T_sim+1);
        rrs.waste_log = zeros(1, T_sim); rrs.unmet_log = zeros(1, T_sim);
        rrs.underflow_log = zeros(1, T_sim); rrs.S_t_log = zeros(1, T_sim);
        rrs.E_log(:,1) = E_rrs; rrs.DoD_log(:,1) = 1 - E_rrs ./ E_max;
    end
    n_hist_rr = zeros(S, max(w-1,0));   % finestra di residenza, come MPC/Greedy

    rr_pointer = 1;
    t_wall_start = tic;
    for t = 1:T_sim
        vis_idx = find(V_pool(:,t) == 1);
        n_vis   = numel(vis_idx);
        demand_t = N_demand(t);
        rr.S_t_log(t) = n_vis;

        base_local = zeros(n_vis,1);
        if n_vis > 0
            base_val = floor(demand_t / n_vis) * ones(n_vis,1);
            rem      = demand_t - sum(base_val);
            if rem > 0
                order = mod((rr_pointer:rr_pointer+rem-1) - 1, n_vis) + 1;
                base_val(order) = base_val(order) + 1;
            end
            base_local = min(base_val, n_max_s);
            rr_pointer = mod(rr_pointer + rem - 1, max(n_vis,1)) + 1;
        end

        served = sum(base_local);
        rr.unmet_log(t) = max(0, demand_t - served);

        base = zeros(S,1); base(vis_idx) = base_local;
        rr.n_log(:,t) = base;

        % Residenza r con la stessa regola a finestra w di MPC/Greedy.
        % Per il ramo RR storico e' SOLO contabilita' (non entra nel
        % bilancio sotto); per la variante rr_standby e' il termine che
        % genera il consumo di standby.
        if w > 1
            r_rr = max([n_hist_rr, base], [], 2);
        else
            r_rr = base;
        end
        rr.r_log(:,t) = r_rr;

        E_rr_raw = E_rr + H_profile_pool(:,t) - p_vm_t(t)*base - p_base;
        rr.waste_log(t)     = sum(max(0, E_rr_raw - E_max));
        rr.underflow_log(t) = sum(max(0, E_min - E_rr_raw));

        E_rr = max(E_min, min(E_max, E_rr_raw));
        rr.E_log(:,t+1) = E_rr; rr.DoD_log(:,t+1) = 1 - E_rr ./ E_max;

        if do_rrs
            rrs.n_log(:,t) = base; rrs.r_log(:,t) = r_rr;
            rrs.unmet_log(t) = rr.unmet_log(t); rrs.S_t_log(t) = n_vis;

            E_rrs_raw = E_rrs + H_profile_pool(:,t) - p_vm_t(t)*base ...
                        - p_standby*(r_rr - base) - p_base;
            rrs.waste_log(t)     = sum(max(0, E_rrs_raw - E_max));
            rrs.underflow_log(t) = sum(max(0, E_min - E_rrs_raw));

            E_rrs = max(E_min, min(E_max, E_rrs_raw));
            rrs.E_log(:,t+1) = E_rrs; rrs.DoD_log(:,t+1) = 1 - E_rrs ./ E_max;
        end

        if w > 1, n_hist_rr = [n_hist_rr(:,2:end), base]; end
    end
    rr.wall_total = toc(t_wall_start);
    out.rr = rr;
    if do_rrs
        rrs.wall_total = rr.wall_total;
        out.rr_standby = rrs;
    end
end

%% ================================================================
%  RAMO GREEDY = MPC con Hp=1 (Sezione 6bis-2)
% ================================================================
if cfg.run_greedy
    p_greedy = p; p_greedy.Hp = 1;
    Hp_greedy = 1;

    if cfg.verbose, fprintf('=== GREEDY (Hp=1): simulazione ===\n'); end
    rng(cfg.seed);
    E_gr = env.E0_gr_new;
    n_prev = zeros(S,1); r_prev = zeros(S,1); n_hist = zeros(S, w-1);

    gr = local_init_logs(S, T_sim);
    gr.E_log(:,1) = E_gr; gr.DoD_log(:,1) = 1 - E_gr ./ E_max;
    % NOTA: i log di obiettivo e underflow erano cancellati qui con una
    % rmfield. Il solver li calcola comunque ad ogni slot: buttarli
    % rendeva impossibile confrontare le componenti di costo fra MPC e
    % Greedy, e privava il Greedy della contabilita' delle violazioni di
    % E_min. Ora si conservano (vedi raccolta delle uscite J_* sotto).

    t_wall_start = tic;
    n_hard_fail_gr = 0;
    for t = 1:T_sim
        vis_idx    = find(V_pool(:,t) == 1);
        nonvis_idx = setdiff((1:S)', vis_idx);
        S_t        = numel(vis_idx);
        gr.S_t_log(t) = S_t;

        n_val = zeros(S,1); r_val = zeros(S,1); errcode = 0;
        JDoD=0; Jboot=0; Jenergy=0; Junmet=1; Jwaste=0; Jshort=0; Jstandby=0;

        if S_t > 0
            H_hor_t = H_profile_pool(vis_idx, t : t+Hp_greedy-1);
            V_hor_t = V_pool(vis_idx, t : t+Hp_greedy-1);

            p_call = p_greedy;
            p_call.E_min  = E_min(vis_idx);
            p_call.E_max  = E_max(vis_idx);
            p_call.p_base = p_base(vis_idx);
            p_call.p_vm   = p_vm_t(t)*ones(1, Hp_greedy);

            [n_sub, r_sub, JDoD, Jboot, Jenergy, Junmet, Jwaste, Jshort, Jstandby, errcode, dg] = ...
                solve_mpc_exact_emax(E_gr(vis_idx), n_prev(vis_idx), r_prev(vis_idx), ...
                    n_hist(vis_idx,:), H_hor_t, V_hor_t, N_demand(t), p_call);

            gr = local_apply_diag(gr, t, dg);

            n_candidate = round(n_sub(:,1));
            r_candidate = round(r_sub(:,1));
            has_incumbent = ~any(isnan(n_candidate)) && ~any(isnan(r_candidate));

            if errcode == 0 || (errcode == 3 && has_incumbent)
                n_val(vis_idx) = max(0, min(n_max_s, n_candidate));
                r_val(vis_idx) = max(n_val(vis_idx), min(n_max_s, r_candidate));
                if errcode == 3 && cfg.verbose
                    warning('t=%3d | Time limit (gap non chiuso), uso incumbent su S_t=%d.', t, S_t);
                end
            else
                if cfg.verbose
                    warning('t=%3d | Solver issue (code %d), nessun incumbent. Riuso allocazione precedente.', t, errcode);
                end
                n_val = n_prev; r_val = r_prev;
                n_hard_fail_gr = n_hard_fail_gr + 1;
                local_guard_fail(n_hard_fail_gr, t, cfg, 'GREEDY', errcode);
            end
        end

        gr.solver_status(t) = errcode;

        if ~isempty(nonvis_idx)
            n_val(nonvis_idx) = 0;
            if w > 1, r_val(nonvis_idx) = max(n_hist(nonvis_idx, :), [], 2);
            else,     r_val(nonvis_idx) = 0; end
        end

        gr.unmet_log(t) = max(0, N_demand(t) - sum(n_val));
        gr.n_log(:,t) = n_val; gr.r_log(:,t) = r_val;

        gr.J_DoD_log(t) = JDoD; gr.J_boot_log(t) = Jboot; gr.J_energy_log(t) = Jenergy;
        gr.J_unmet_log(t) = Junmet; gr.J_waste_log(t) = Jwaste; gr.J_short_log(t) = Jshort;
        gr.J_standby_log(t) = Jstandby;
        gr.J_log(t) = cfg.alpha*JDoD + cfg.beta*Jboot + cfg.gamma*Jenergy + ...
            cfg.W_deficit*Junmet + cfg.w_short*Jshort + cfg.w_standby*Jstandby;

        E_gr_raw = E_gr + H_profile_pool(:,t) - p_vm_t(t)*n_val - p_standby*(r_val-n_val) - p_base;
        gr.waste_log(t)     = sum(max(0, E_gr_raw - E_max));
        gr.underflow_log(t) = sum(max(0, E_min - E_gr_raw));

        E_gr = max(E_min, min(E_max, E_gr_raw));
        gr.E_log(:,t+1) = E_gr; gr.DoD_log(:,t+1) = 1 - E_gr ./ E_max;

        n_prev = n_val; r_prev = r_val;
        if w > 1, n_hist = [n_hist(:,2:end), n_val]; end
    end
    gr.wall_total = toc(t_wall_start);

    if cfg.verbose
        fprintf('=== Greedy complete | Solver failures: %d/%d | Unmet totale: %.1f VM-slot ===\n', ...
            sum(gr.solver_status ~= 0), T_sim, sum(gr.unmet_log));
    end
    out.greedy = gr;
end

end % function run_layer2


%% ==================================================================
%  Helper locali
%% ==================================================================
function local_checkpoint(cfg, logs, t, branch)
% Checkpoint periodico PER SALVATAGGIO, non per resume.
%
% I punti lunghi della campagna (D2-completo ~10h, Hp=40 ~5.5h) sono
% monolitici: senza questo, un'interruzione all'ora 9 butterebbe via 9
% ore di traiettoria gia' calcolata. Ogni cfg.checkpoint_every slot si
% scrive su disco quanto esiste finora, cosi' una run interrotta resta
% comunque analizzabile fino al punto raggiunto.
%
% Scrittura su file temporaneo + rename: 'save' non e' atomico, e
% un'interruzione a meta' scrittura lascerebbe un .mat corrotto AL POSTO
% del checkpoint precedente -- peggio che non averne affatto.
if ~isfield(cfg,'checkpoint_every') || cfg.checkpoint_every <= 0, return; end
if ~isfield(cfg,'checkpoint_file') || isempty(cfg.checkpoint_file), return; end
if mod(t, cfg.checkpoint_every) ~= 0, return; end

[d, nm, ex] = fileparts(cfg.checkpoint_file);
if ~isempty(d) && ~isfolder(d), mkdir(d); end
fin = fullfile(d, sprintf('%s_%s%s', nm, branch, ex));
tmp = [fin '.tmp'];
ck = struct('logs', logs, 't_done', t, 'cfg', cfg, 'branch', branch, ...
            'saved_at', datestr(now));
try
    save(tmp, 'ck', '-v7.3');
    movefile(tmp, fin, 'f');
catch ME
    warning('run_layer2:checkpointFailed', ...
        'Checkpoint a t=%d non riuscito (%s). La run prosegue.', t, ME.message);
end
end

function local_guard_fail(n_fail, t, cfg, branch, errcode)
% Guardia fail-fast sull'AMBIENTE, non sul problema.
%
% Quando il solver non restituisce alcun incumbent, il loop ripiega
% sull'allocazione precedente e TIRA DRITTO. E' il comportamento giusto
% per un fallimento sporadico, ma e' pericoloso se il fallimento e'
% sistematico: con la licenza Gurobi scaduta TUTTI gli slot fallivano e
% la simulazione produceva comunque traiettorie complete, batterie che
% evolvono e figure di aspetto perfettamente normale -- risultati privi
% di significato ma indistinguibili da quelli buoni.
%
% La soglia e' su un TASSO, non su un conteggio: un time limit con
% incumbent (errcode 3) non arriva nemmeno qui, e qualche fallimento
% isolato resta tollerato. Un ambiente rotto no.
max_rate = 0.20; min_slots = 20;
if isfield(cfg,'max_fail_rate'),  max_rate  = cfg.max_fail_rate;  end
if isfield(cfg,'fail_check_min'), min_slots = cfg.fail_check_min; end
if t >= min_slots && (n_fail / t) > max_rate
    error('run_layer2:solverFailureRate', ...
        ['[%s] tasso di fallimento del solver %.0f%% (%d slot su %d), oltre la soglia %.0f%%. ' ...
         'Ultimo errcode=%d. Run interrotta: un fallimento SISTEMATICO indica un ambiente ' ...
         'rotto (licenza scaduta, solver non raggiungibile) e proseguire produrrebbe ' ...
         'risultati plausibili ma privi di significato.'], ...
        branch, 100*n_fail/t, n_fail, t, 100*max_rate, errcode);
end
end

function s = local_init_logs(S, T_sim)
s.n_log = zeros(S, T_sim); s.r_log = zeros(S, T_sim);
s.E_log = zeros(S, T_sim+1); s.DoD_log = zeros(S, T_sim+1);
s.J_log = zeros(1, T_sim); s.J_DoD_log = zeros(1, T_sim); s.J_boot_log = zeros(1, T_sim);
s.J_energy_log = zeros(1, T_sim); s.J_unmet_log = zeros(1, T_sim); s.J_waste_log = zeros(1, T_sim);
s.J_short_log = zeros(1, T_sim); s.J_standby_log = zeros(1, T_sim);
s.waste_log = zeros(1, T_sim); s.underflow_log = zeros(1, T_sim); s.unmet_log = zeros(1, T_sim);
s.S_t_log = zeros(1, T_sim); s.solver_status = zeros(1, T_sim);
s.proj_err_log = zeros(1, T_sim); s.sat_frac_log = zeros(1, T_sim); s.fix_frac_log = zeros(1, T_sim);
s.solvertime_log = zeros(1, T_sim);
s.waste_Wh_log = zeros(1, T_sim); s.short_Wh_log = zeros(1, T_sim);
% Strumentazione additiva per l'analisi computazionale (NaN = non
% disponibile per quello slot, es. S_t=0 o cfg.instrument=false).
s.buildtime_log  = nan(1, T_sim); s.walltime_log = nan(1, T_sim);
s.yalmiptime_log = nan(1, T_sim); s.censored_log = false(1, T_sim);
s.n_var_log = nan(1, T_sim); s.n_bin_log = nan(1, T_sim); s.n_int_log = nan(1, T_sim);
s.n_cont_log = nan(1, T_sim); s.n_con_log = nan(1, T_sim); s.nnz_A_log = nan(1, T_sim);
s.mipgap_log = nan(1, T_sim); s.nodecount_log = nan(1, T_sim);
s.objval_log = nan(1, T_sim); s.objbound_log = nan(1, T_sim); s.itercount_log = nan(1, T_sim);
% CPU time per fase e work deterministico (Gurobi): vedi solve_mpc_exact_emax.m
s.cpu_build_log = nan(1, T_sim); s.cpu_solve_log = nan(1, T_sim);
s.work_log = nan(1, T_sim); s.runtime_log = nan(1, T_sim);
end

function s = local_apply_diag(s, t, dg)
% Trascrive nei log per-step tutti i campi di dg prodotti da
% solve_mpc_exact_emax.m (diagnostica di salute + strumentazione
% computazionale). MATLAB passa gli struct per valore: la funzione
% restituisce esplicitamente `s` aggiornato, il chiamante riassegna.
s.proj_err_log(t)   = dg.proj_err;
s.sat_frac_log(t)   = dg.sat_frac;
s.fix_frac_log(t)   = dg.frac_fixed;
s.solvertime_log(t) = dg.solvertime;
s.waste_Wh_log(t)   = dg.waste_Wh;
s.short_Wh_log(t)   = dg.short_Wh;

s.buildtime_log(t)  = dg.buildtime;
s.walltime_log(t)   = dg.walltime;
s.yalmiptime_log(t) = dg.yalmiptime;
s.censored_log(t)   = dg.censored;

s.n_var_log(t)  = dg.n_var;  s.n_bin_log(t)  = dg.n_bin;
s.n_int_log(t)  = dg.n_int;  s.n_cont_log(t) = dg.n_cont;
s.n_con_log(t)  = dg.n_con;  s.nnz_A_log(t)  = dg.nnz_A;

s.mipgap_log(t)    = dg.mipgap;
s.nodecount_log(t) = dg.nodecount;
s.objval_log(t)    = dg.objval;
s.objbound_log(t)  = dg.objbound;
s.itercount_log(t) = dg.itercount;

if isfield(dg,'cpu_build'), s.cpu_build_log(t) = dg.cpu_build; end
if isfield(dg,'cpu_solve'), s.cpu_solve_log(t) = dg.cpu_solve; end
if isfield(dg,'work'),      s.work_log(t)      = dg.work;      end
if isfield(dg,'runtime'),   s.runtime_log(t)   = dg.runtime;   end
end
