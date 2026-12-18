function G = gate_solver_equiv(Hp_test, T_test, outfile, mipgap)
%% ================================================================
%  GATE_SOLVER_EQUIV -- A3: la riformulazione della media del DoD
%  (variabile ausiliaria `m` invece di sostituzione diretta) e'
%  esattamente equivalente?
%
%  PERCHE' NON BASTA CONFRONTARE LE TRAIETTORIE (gate_regress / il
%  confronto fatto il 30/9): appena l'allocazione differisce allo slot t,
%  lo stato E diverge e da li' in poi le due versioni risolvono problemi
%  DIVERSI. Ogni differenza a valle e' conseguenza, non evidenza. E
%  soprattutto: le traiettorie confrontano l'ARGMIN, che sotto
%  degenerazione (ottimi multipli) non e' nemmeno ben definito.
%
%  TEST CORRETTO: a STATO CONDIVISO. Ad ogni slot si passano a entrambe
%  le versioni gli stessi (E_cur, n_prev, r_prev, n_hist) presi da UNA
%  traiettoria di riferimento, e si confronta il VALORE OTTIMO
%  dell'obiettivo. L'obiettivo e' ricostruito dalle componenti J_*
%  restituite da entrambe (stessa formula del solver), quindi il test non
%  dipende dalla strumentazione presente in una sola delle due versioni.
%
%  ESITO A: |dobj| ~ 0 ovunque, ma n puo' differire -> ottimi multipli,
%           riformulazione corretta. Atteso soprattutto a Hp=1 (greedy),
%           dove l'assenza di orizzonte lascia moltissime parita'.
%  ESITO B: |dobj| > tol da qualche parte -> la riformulazione NON e'
%           equivalente: e' un errore, va corretto prima di usare i
%           risultati di quel ramo.
% ================================================================

if nargin < 1 || isempty(Hp_test), Hp_test = [20, 1]; end   % 20 = MPC (nominale Hp20), 1 = Greedy
if nargin < 2 || isempty(T_test),  T_test  = 120; end
if nargin < 3 || isempty(outfile), outfile = ''; end
if nargin < 4 || isempty(mipgap),  mipgap  = 0; end
% mipgap=0 (default) e' l'UNICO regime in cui il confronto fra formulazioni
% ha senso come test di equivalenza esatta. Con il MIPGap operativo (1e-3)
% Gurobi si ferma al primo incumbent entro lo 0.1% dal bound: due
% formulazioni diverse esplorano cammini diversi e possono legittimamente
% restituire soluzioni che differiscono fino a ~1e-3 in obiettivo, senza
% che nessuna delle due sia sbagliata. Misurato in quel regime: 8.2e-4
% (Hp=30) e 3.5e-4 (Hp=1), entrambi sotto il gap richiesto.

G = struct();

for hi = 1:numel(Hp_test)
    Hp = Hp_test(hi);
    tag = sprintf('Hp%d', Hp);
    if Hp == 1, label = 'GREEDY (Hp=1)'; else, label = sprintf('MPC (Hp=%d)', Hp); end

    cfg = exp_config();
    cfg.T_sim = T_test; cfg.Hp = max(Hp, 1); cfg.verbose = false;
    cfg.MIPGap = mipgap;
    cfg.run_mpc = false; cfg.run_greedy = false; cfg.run_rr = false; cfg.run_rr_standby = false;
    env = build_experiment(cfg);

    S = env.S; w = cfg.w; n_max_s = cfg.n_max_s;
    E_cur = env.E0_MPC_new;
    n_prev = zeros(S,1); r_prev = zeros(S,1); n_hist = zeros(S, w-1);

    dobj = nan(1, T_test); dn = nan(1, T_test); S_t_log = nan(1, T_test);
    obj_new_log = nan(1, T_test); nties = 0;

    fprintf('\n[gate_solver_equiv] %s su %d slot, stato condiviso...\n', label, T_test);

    for t = 1:T_test
        vis_idx = find(env.V_pool(:,t) == 1);
        S_t = numel(vis_idx); S_t_log(t) = S_t;
        if S_t == 0, continue; end

        p_call = env.p;
        p_call.Hp     = Hp;
        p_call.E_min  = env.E_min(vis_idx);
        p_call.E_max  = env.E_max(vis_idx);
        p_call.p_base = env.p_base(vis_idx);
        p_call.p_vm   = env.p_vm_t(t)*ones(1, Hp);

        H_hor_t = env.H_profile_pool(vis_idx, t : t+Hp-1);
        V_hor_t = env.V_pool(vis_idx,        t : t+Hp-1);

        % --- versione ATTUALE (post-riformulazione) ---
        [nA, rA, dA, bA, eA, uA, ~, sA, stA] = solve_mpc_exact_emax( ...
            E_cur(vis_idx), n_prev(vis_idx), r_prev(vis_idx), n_hist(vis_idx,:), ...
            H_hor_t, V_hor_t, env.N_demand(t), p_call);

        % --- versione PRE-riformulazione, STESSO stato ---
        % Quella copia precede anche la vettorizzazione di p_vm e si
        % aspetta uno SCALARE. Qui e' indifferente: run_layer2 passa
        % p_vm_t(t)*ones(1,Hp), cioe' un vettore COSTANTE sull'orizzonte,
        % quindi lo scalare ha esattamente lo stesso significato. Resta
        % l'unica differenza di interfaccia fra le due versioni.
        p_call_old = p_call;
        p_call_old.p_vm = env.p_vm_t(t);
        [nB, ~, dB, bB, eB, uB, ~, sB, stB] = solve_mpc_prereform( ...
            E_cur(vis_idx), n_prev(vis_idx), r_prev(vis_idx), n_hist(vis_idx,:), ...
            H_hor_t, V_hor_t, env.N_demand(t), p_call_old);

        objA = cfg.alpha*dA + cfg.beta*bA + cfg.gamma*eA + ...
               cfg.W_deficit*uA + cfg.w_short*sA + cfg.w_standby*stA;
        objB = cfg.alpha*dB + cfg.beta*bB + cfg.gamma*eB + ...
               cfg.W_deficit*uB + cfg.w_short*sB + cfg.w_standby*stB;

        dobj(t) = abs(objA - objB);
        dn(t)   = max(abs(round(nA) - round(nB)));
        obj_new_log(t) = objA;
        if dn(t) > 0 && dobj(t) < 1e-6, nties = nties + 1; end

        % avanza la traiettoria di riferimento con la versione ATTUALE
        n_val = zeros(S,1); r_val = zeros(S,1);
        n_val(vis_idx) = max(0, min(n_max_s, round(nA)));
        r_val(vis_idx) = max(n_val(vis_idx), min(n_max_s, round(rA)));
        nonvis = setdiff((1:S)', vis_idx);
        if ~isempty(nonvis)
            n_val(nonvis) = 0;
            if w > 1, r_val(nonvis) = max(n_hist(nonvis,:), [], 2); else, r_val(nonvis) = 0; end
        end
        E_next = max(env.E_min, min(env.E_max, ...
            E_cur + env.H_profile_pool(:,t) - env.p_vm_t(t)*n_val ...
            - cfg.p_standby*(r_val-n_val) - env.p_base));
        E_cur = E_next; n_prev = n_val; r_prev = r_val;
        if w > 1, n_hist = [n_hist(:,2:end), n_val]; end
    end

    g = struct();
    g.Hp = Hp; g.label = label;
    g.dobj_max = max(dobj, [], 'omitnan');
    g.dobj_rel_max = max(dobj ./ max(abs(obj_new_log), 1e-12), [], 'omitnan');
    g.dn_max = max(dn, [], 'omitnan');
    g.n_slot_diff = sum(dn > 0);
    g.n_slot_valid = sum(~isnan(dobj));
    g.n_ties = nties;
    g.dobj = dobj; g.dn = dn; g.S_t = S_t_log;
    % A MIPGap=0 l'equivalenza va verificata stretta; altrimenti il
    % massimo scarto legittimo e' il gap stesso.
    if mipgap == 0
        g.tol = 1e-6; g.pass = g.dobj_rel_max < g.tol;
    else
        g.tol = mipgap; g.pass = g.dobj_rel_max <= mipgap;
    end

    fprintf('  slot validi            : %d\n', g.n_slot_valid);
    fprintf('  max |dobj|             : %.3e\n', g.dobj_max);
    fprintf('  max |dobj| relativo    : %.3e\n', g.dobj_rel_max);
    fprintf('  slot con n diverso     : %d / %d  (max |dn| = %g)\n', ...
        g.n_slot_diff, g.n_slot_valid, g.dn_max);
    fprintf('  di cui ottimi multipli : %d  (n diverso MA stesso obiettivo)\n', g.n_ties);
    if g.pass
        fprintf('  -> ESITO A: riformulazione ESATTA. Le differenze di n sono ottimi multipli.\n');
    else
        fprintf('  -> ESITO B: NON equivalente. Primo slot colpevole: %d\n', find(dobj >= 1e-6, 1));
    end

    G.(tag) = g;
end

G.pass = all(structfun(@(s) isstruct(s) && isfield(s,'pass') && s.pass, ...
    rmfield(G, intersect({'pass'}, fieldnames(G)))));

fprintf('\n========== GATE A3 (equivalenza riformulazione) ==========\n');
if G.pass
    fprintf('PASS: formulazione nuova e vecchia danno lo STESSO ottimo in ogni slot.\n');
    fprintf('Le differenze di allocazione sono degenerazione (ottimi multipli), non errori.\n');
else
    fprintf('FAIL: esiste almeno uno slot con ottimo diverso -> riformulazione da rivedere.\n');
end
fprintf('==========================================================\n');

if ~isempty(outfile)
    out_dir = fileparts(outfile);
    if ~isempty(out_dir) && ~isfolder(out_dir), mkdir(out_dir); end
    save(outfile, 'G');
    fprintf('[gate_solver_equiv] salvato in %s\n', outfile);
end
end
