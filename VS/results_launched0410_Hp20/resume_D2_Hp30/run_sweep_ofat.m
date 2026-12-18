function R = run_sweep_ofat(axes_to_run, outfile, grid_opts)
%% ================================================================
%  RUN_SWEEP_OFAT
%  Sweep One-Factor-At-a-Time per la sezione "analisi computazionale".
%  Ogni punto e' una run completa (MPC + greedy + RR + RR_standby) via
%  run_layer2.
%
%  SALVATAGGIO (campagna results_launched0210):
%    - dopo OGNI punto: traiettorie complete in
%      <outdir>/raw/<campagna>/<key>.mat  e indice aggiornato in <outfile>
%    - resume automatico: rilanciando, i punti gia' presenti sono saltati
%    - dentro il singolo punto lungo: checkpoint ogni cfg.checkpoint_every
%      slot (salvataggio, non resume) -- serve a Hp=40 e al completo di D2,
%      dove un'interruzione tardiva butterebbe via ore di calcolo
%
%  Le metriche NON sono calcolate qui: si usa summarize_run.m, lo stesso
%  modulo del run principale, cosi' due analisi non possono divergere.
%
%  USO (campagna C, tutto a 24h):
%    go = struct('T_sim',1440,'t0',1,'wall_budget_s',8*3600, ...
%                'scenario_T_total',1500,'outdir','results_launched0210');
%    R = run_sweep_ofat({'Hp'},     'results_launched0210/sweep_Hp_index.mat',     go);
%    R = run_sweep_ofat({'Spool'},  'results_launched0210/sweep_Spool_index.mat',  go);
%    R = run_sweep_ofat({'lambda'}, 'results_launched0210/sweep_lambda_index.mat', go);
%    R = run_sweep_ofat({'mipgap'}, 'results_launched0210/sweep_MIPGap_index.mat', go);
%
%  Griglie:
%    Hp     : 1, 10, 20, 30(nom), 40        -- TimeLimit=60 sempre
%             Hp=50 ESCLUSO per decisione: gia' noto come oltre il
%             ginocchio dai dati Fase 2 (17.3% censura, mipgap_p95=0.034),
%             12h di calcolo non aggiungerebbero nulla di qualitativo.
%             Hp=1 incluso: e' il greedy, ma misurato come punto MPC con
%             i suoi tempi, cosi' la curva Hp parte da zero anticipazione.
%    MIPGap : 1e-2, 1e-3(nom), 1e-4, 0      -- TimeLimit=60
%             1e-4, 0                       -- TimeLimit=600 (uncensored)
%    Spool  : S20 (1 shell, 20 sat), S40 (1 shell, 40 sat),
%             S60 (2 shell ridotte, 60 sat) -- nominale S=80 condiviso
%             con l'asse Hp. S20 serve a trovare il REGIME DI ROTTURA:
%             in ogni configurazione eseguita finora unmet=0, il sistema
%             non viene mai stressato fino al fallimento.
%    lambda : 0.6x, 0.8x -- solo verso il basso: il picco nominale e' gia'
%             al 97% del tetto L1.LambdaVET. Lo stress verso l'ALTO si fa
%             riducendo l'offerta (asse Spool), non alzando la domanda.
% ================================================================

if nargin < 1 || isempty(axes_to_run), axes_to_run = {'Hp'}; end
if nargin < 2 || isempty(outfile), outfile = fullfile('results_launched0210','sweep_index.mat'); end
if nargin < 3 || isempty(grid_opts), grid_opts = struct(); end

if ~isfield(grid_opts,'T_sim'),            grid_opts.T_sim = 1440; end
if ~isfield(grid_opts,'t0'),               grid_opts.t0 = 1; end
if ~isfield(grid_opts,'wall_budget_s'),    grid_opts.wall_budget_s = 8*3600; end
if ~isfield(grid_opts,'scenario_T_total'), grid_opts.scenario_T_total = []; end
if ~isfield(grid_opts,'outdir'),           grid_opts.outdir = 'results_launched0210'; end
if ~isfield(grid_opts,'checkpoint_every'), grid_opts.checkpoint_every = 200; end

out_dir = fileparts(outfile);
if ~isempty(out_dir) && ~isfolder(out_dir), mkdir(out_dir); end

% Cartella delle traiettorie grezze, una per campagna (= assi richiesti)
camp_tag = lower(strjoin(axes_to_run, '_'));
raw_dir = fullfile(grid_opts.outdir, 'raw', camp_tag);
if ~isfolder(raw_dir), mkdir(raw_dir); end

% Fiducia nel ramo Greedy: letta dall'esito del gate A3, mai decisa qui
greedy_trusted = local_greedy_trusted(grid_opts.outdir);

%% ---- Costruzione della lista di punti ------------------------------
points = struct('axis', {}, 'level', {}, 'TimeLimit', {}, 'is_nominal', {}, 'key', {});
nominal_added = false;

if any(strcmpi(axes_to_run, 'Hp'))
    for lv = [1, 10, 20, 30, 40]
        is_nom = (lv == 30);
        if is_nom && nominal_added, continue; end
        k = numel(points) + 1;
        points(k).axis = 'Hp'; points(k).level = lv; points(k).TimeLimit = 60;
        points(k).is_nominal = is_nom;
        points(k).key = sprintf('Hp_%d_TL60', lv);
        if is_nom, nominal_added = true; end
    end
end

if any(strcmpi(axes_to_run, 'mipgap'))
    for lv = [1e-2, 1e-3, 1e-4, 0]
        is_nom = (lv == 1e-3);
        if is_nom && nominal_added, continue; end
        k = numel(points) + 1;
        points(k).axis = 'MIPGap'; points(k).level = lv; points(k).TimeLimit = 60;
        points(k).is_nominal = is_nom;
        points(k).key = sprintf('MIPGap_%g_TL60', lv);
        if is_nom, nominal_added = true; end
    end
    % Variante uncensored solo sui due estremi, dove la censura a TL=60
    % e' piu' probabile: serve a riportare tempi non troncati.
    for lv = [1e-4, 0]
        k = numel(points) + 1;
        points(k).axis = 'MIPGap'; points(k).level = lv; points(k).TimeLimit = 600;
        points(k).is_nominal = false;
        points(k).key = sprintf('MIPGap_%g_TL600', lv);
    end
end

if any(strcmpi(axes_to_run, 'Spool'))
    spool_defs = struct( ...
        'label',   {'S20', 'S40', 'S60'}, ...
        'tag',     {'S20_1shell', 'S40_1shell', 'S60_2shell'}, ...
        'shells',  { ...
            struct('alt_km',540, 'inc_deg',50, 'P',4, 'satsPP',5, 'F',1), ...
            struct('alt_km',540, 'inc_deg',50, 'P',8, 'satsPP',5, 'F',1), ...
            struct('alt_km',{540,580}, 'inc_deg',{50,87}, 'P',{6,6}, 'satsPP',{5,5}, 'F',{1,1}) ...
        });
    for si = 1:numel(spool_defs)
        k = numel(points) + 1;
        points(k).axis = 'Spool'; points(k).level = spool_defs(si).label;
        points(k).TimeLimit = 60; points(k).is_nominal = false;
        points(k).key = sprintf('Spool_%s', spool_defs(si).label);
        points(k).shells = spool_defs(si).shells;
        points(k).scenario_tag = spool_defs(si).tag;
    end
end

if any(strcmpi(axes_to_run, 'lambda'))
    for lv = [0.6, 0.8]
        k = numel(points) + 1;
        points(k).axis = 'lambda'; points(k).level = lv; points(k).TimeLimit = 60;
        points(k).is_nominal = false;
        points(k).key = sprintf('lambda_%.1fx', lv);
    end
end

fprintf('[run_sweep_ofat] campagna "%s": %d punti, T_sim=%d t0=%d, budget %.1fh/punto.\n', ...
    camp_tag, numel(points), grid_opts.T_sim, grid_opts.t0, grid_opts.wall_budget_s/3600);
fprintf('[run_sweep_ofat] greedy_trusted = %d\n', greedy_trusted);

%% ---- Resume --------------------------------------------------------
R = struct('axis', {}, 'level', {}, 'TimeLimit', {}, 'is_nominal', {}, 'key', {}, ...
            'cfg', {}, 'sum', {}, 'meta', {}, 'raw_file', {});
done_keys = {};
if isfile(outfile)
    d = load(outfile, 'R');
    if isfield(d, 'R') && ~isempty(d.R)
        R = d.R; done_keys = {R.key};
        fprintf('[run_sweep_ofat] resume: %d punti gia'' presenti, verranno saltati.\n', numel(done_keys));
    end
end

%% ---- Loop principale -------------------------------------------------
for i = 1:numel(points)
    pt = points(i);
    if ismember(pt.key, done_keys)
        fprintf('[run_sweep_ofat] skip (gia'' presente): %s\n', pt.key);
        continue;
    end

    fprintf('\n===== [run_sweep_ofat] punto %d/%d: %s  (%s) =====\n', ...
        i, numel(points), pt.key, datestr(now, 'HH:MM:SS'));

    cfg = exp_config();
    cfg.T_sim = grid_opts.T_sim;
    cfg.t0    = grid_opts.t0;
    cfg.wall_budget_s = grid_opts.wall_budget_s;
    cfg.scenario_T_total = grid_opts.scenario_T_total;
    cfg.verbose = false;
    cfg.TimeLimit = pt.TimeLimit;
    cfg.run_mpc = true; cfg.run_greedy = true;
    cfg.run_rr = true;  cfg.run_rr_standby = true;
    cfg.checkpoint_every = grid_opts.checkpoint_every;
    cfg.checkpoint_file  = fullfile(raw_dir, ['ckpt_' pt.key '.mat']);

    switch pt.axis
        case 'Hp',     cfg.Hp = pt.level;
        case 'MIPGap', cfg.MIPGap = pt.level;
        case 'Spool'
            cfg.shells = pt.shells;
            cfg.scenario_tag = pt.scenario_tag;
            cfg.E0_mode = 'warmup';   % warm_E0.mat e' calibrato per S=80
        case 'lambda'
            cfg.lambda_scale = pt.level;
    end

    t_point = tic;
    try
        env = build_experiment(cfg);
        out = run_layer2(cfg, env);
    catch ME
        % Un punto che fallisce non deve abbattere la campagna: si
        % registra l'errore e si passa al successivo (il resume
        % permettera' di riprovarlo dopo aver capito il problema).
        fprintf(2, '[run_sweep_ofat] punto %s FALLITO: %s\n', pt.key, ME.message);
        warning('run_sweep_ofat:pointFailed', 'Punto %s saltato: %s', pt.key, ME.message);
        continue;
    end
    wall_point = toc(t_point);

    SUMM = summarize_run(cfg, out, env);
    SUMM.greedy_trusted = greedy_trusted;

    % ---- traiettorie grezze del punto ----
    env_slim = local_env_slim(env, cfg);
    raw_file = fullfile(raw_dir, [pt.key '.mat']);
    save(raw_file, 'out', 'env_slim', 'cfg', 'greedy_trusted', '-v7.3');

    % ---- indice ----
    rec = struct();
    rec.axis = pt.axis; rec.level = pt.level; rec.TimeLimit = pt.TimeLimit;
    rec.is_nominal = pt.is_nominal; rec.key = pt.key;
    rec.cfg = cfg; rec.sum = SUMM;
    rec.meta = local_meta(cfg, wall_point);
    rec.raw_file = raw_file;

    R(end+1) = rec; %#ok<AGROW>
    save(outfile, 'R');

    % Il checkpoint intermedio non serve piu': il punto e' completo.
    ck = fullfile(raw_dir, ['ckpt_' pt.key '_mpc.mat']);
    if isfile(ck), delete(ck); end

    fprintf('[run_sweep_ofat] %s completato in %.1f min | std(DoD)vis=%.4f solve_p50=%.3fs cens=%.1f%%\n', ...
        pt.key, wall_point/60, SUMM.mpc.ctrl.std_dod_vis, ...
        SUMM.mpc.comp.solvertime_p50, 100*SUMM.mpc.comp.censor_rate);
end

fprintf('\n[run_sweep_ofat] campagna "%s" completa: %d/%d punti in %s\n', ...
    camp_tag, numel(R), numel(points), outfile);
end


%% ==================================================================
function tr = local_greedy_trusted(outdir)
tr = false;
f = fullfile(outdir, 'gate_A3_solver_equiv_gap0.mat');
if ~isfile(f)
    % outdir puo' essere una sottocartella di prova: il gate vive nella
    % radice della campagna.
    f = fullfile('results_launched0210', 'gate_A3_solver_equiv_gap0.mat');
end
if isfile(f)
    g = load(f, 'G');
    if isfield(g,'G') && isfield(g.G,'pass'), tr = logical(g.G.pass); end
end
end

function env_slim = local_env_slim(env, cfg)
env_slim = struct();
env_slim.S = env.S;
env_slim.V_pool = env.V_pool(:, 1:cfg.T_sim);
env_slim.H_profile_pool = env.H_profile_pool(:, 1:cfg.T_sim);
env_slim.plane_id_pool = env.plane_id_pool;
if isfield(env,'shell_id_pool'), env_slim.shell_id_pool = env.shell_id_pool; end
env_slim.N_demand = env.N_demand;
env_slim.lambda_t = env.lambda_t;
env_slim.E_max = env.E_max; env_slim.E_min = env.E_min;
env_slim.p_vm_t = env.p_vm_t; env_slim.p_base = env.p_base;
end

function meta = local_meta(cfg, wall_point)
meta = struct();
meta.matlab_release = version('-release');
try, meta.gurobi_version = gurobi_version(); catch, meta.gurobi_version = 'n/a'; end
meta.hostname = getenv('COMPUTERNAME');
meta.numcores = feature('numcores');
meta.Threads = cfg.Threads;
meta.datetime = datestr(now);
meta.wall_point_s = wall_point;
try
    m = memory; meta.mem_used_MB = m.MemUsedMATLAB/1e6;
catch
    meta.mem_used_MB = NaN;
end
end
