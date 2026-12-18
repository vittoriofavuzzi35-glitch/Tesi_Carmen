function SUM = summarize_run(cfg, out, env, opts)
%% ================================================================
%  SUMMARIZE_RUN -- UNICO punto di calcolo delle metriche.
%
%  Usato sia dal run principale (run_main_24h) sia da ogni punto di
%  sweep (run_sweep_ofat): nessuna metrica viene calcolata in due posti
%  diversi, cosi' due analisi non possono divergere silenziosamente.
%
%  REGOLA NON NEGOZIABILE: ogni grandezza temporale e' conservata anche
%  come SERIE per-slot, non solo come aggregato. Percentili, boxplot e
%  CDF devono essere ricostruibili a posteriori in OGNI analisi, non
%  solo dove qualcuno ci ha pensato in anticipo.
%
%  Sezioni per ogni ramo (mpc / greedy / rr / rr_standby):
%    .ctrl  qualita' del controllo (std DoD vis-only e globale, Jain,
%           percentili DoD)
%    .svc   servizio (domanda non soddisfatta)
%    .ops   costi operativi (boot, standby, waste, short, underflow)
%    .obj   componenti dell'obiettivo, grezze e pesate
%    .comp  costo computazionale (tempi partizionati, dimensioni, nodi,
%           gap, CPU, work)
%    .batt  salute batteria (battery_health.m)
%    .pool  diagnostica per pool/shell (pool_diag.m)
% ================================================================

if nargin < 4, opts = struct(); end
if ~isfield(opts,'T_warmup'),     opts.T_warmup = min(30, floor(cfg.T_sim/4)); end
if ~isfield(opts,'with_battery'), opts.with_battery = true; end
if ~isfield(opts,'with_pool'),    opts.with_pool    = true; end

T_sim = cfg.T_sim;

SUM = struct();
SUM.cfg      = cfg;
SUM.meta     = local_meta(cfg);
SUM.T_warmup = opts.T_warmup;

branches = {'mpc','greedy','rr','rr_standby'};
for bi = 1:numel(branches)
    bname = branches{bi};
    if ~isfield(out, bname), continue; end
    b = out.(bname);

    % Finestra di regime, troncata all'ultimo slot effettivamente svolto
    if isfield(b,'t_stop'), t_stop = b.t_stop; else, t_stop = T_sim; end
    idx_dec_full = (opts.T_warmup+1):T_sim;
    idx_dec = idx_dec_full(idx_dec_full <= t_stop);
    idx_regime = idx_dec + 1;      % colonne su E_log/DoD_log

    s = struct();
    s.t_stop    = t_stop;
    s.truncated = isfield(b,'truncated') && b.truncated;
    s.idx_dec_first = idx_dec(1);
    s.idx_dec_last  = idx_dec(end);
    s.n_slot    = numel(idx_dec);

    s.ctrl = local_ctrl(b, env, idx_dec, idx_regime);
    s.svc  = local_svc(b, env, idx_dec);
    s.ops  = local_ops(b, idx_dec);
    s.obj  = local_obj(b, cfg, idx_dec);
    s.comp = local_comp(b, idx_dec);

    if opts.with_battery
        s.batt = battery_health(b.DoD_log, b.E_log, b.n_log, idx_regime, cfg);
    end
    if opts.with_pool
        if isfield(b,'r_log') && ~isempty(b.r_log)
            r_log = b.r_log;
        else
            r_log = zeros(size(b.n_log));
        end
        s.pool = pool_diag(b.DoD_log, b.n_log, r_log, b.E_log, idx_regime, env, cfg);
    end

    SUM.(bname) = s;
end

%% ---- Contesto condiviso ------------------------------------------
SUM.env_info.S        = env.S;
SUM.env_info.N_demand = env.N_demand(1:min(T_sim, numel(env.N_demand)));
SUM.env_info.lambda_t = env.lambda_t(1:min(T_sim, numel(env.lambda_t)));
SUM.env_info.S_t_vis  = sum(env.V_pool(:,1:T_sim), 1);
end


%% ==================================================================
function c = local_ctrl(b, env, idx_dec, idx_regime)
% std(DoD) e Jain, sia VIS-ONLY sia sull'intera costellazione.
% Servono entrambi: vis-only misura cio' su cui il controllore puo'
% davvero agire in quello slot, globale misura lo stato del sistema.
D     = b.DoD_log(:, idx_regime);
Efrac = 1 - D;
V     = logical(env.V_pool(:, idx_dec));
Nt    = numel(idx_dec);

std_vis = nan(1,Nt); jain_vis = nan(1,Nt);
std_all = nan(1,Nt); jain_all = nan(1,Nt);
for t = 1:Nt
    iv = find(V(:,t)); nv = numel(iv);
    if nv >= 2, std_vis(t) = std(D(iv,t)); end
    if nv >= 1
        ev = Efrac(iv,t);
        jain_vis(t) = (sum(ev))^2 / (nv * sum(ev.^2));
    end
    std_all(t) = std(D(:,t));
    ea = Efrac(:,t);
    jain_all(t) = (sum(ea))^2 / (numel(ea) * sum(ea.^2));
end

c.std_dod_vis_series = std_vis;
c.std_dod_all_series = std_all;
c.jain_vis_series    = jain_vis;
c.jain_all_series    = jain_all;
c.std_dod_vis = mean(std_vis, 'omitnan');
c.std_dod_all = mean(std_all, 'omitnan');
c.jain_vis    = mean(jain_vis, 'omitnan');
c.jain_all    = mean(jain_all, 'omitnan');
c.std_dod_vis_p95 = prctile(std_vis, 95);
c.std_dod_all_p95 = prctile(std_all, 95);
c.std_dod_vis_max = max(std_vis, [], 'omitnan');
c.dod_max = max(D, [], 'all');
end

function v = local_svc(b, env, idx_dec)
v.unmet_series = b.unmet_log(idx_dec);
v.unmet_tot    = sum(v.unmet_series);
v.n_slot_unmet = sum(v.unmet_series > 0);
v.frac_slot_unmet = mean(v.unmet_series > 0);
dem = env.N_demand(idx_dec);
v.demand_tot = sum(dem);
v.unmet_frac_of_demand = v.unmet_tot / max(v.demand_tot, eps);
end

function o = local_ops(b, idx_dec)
% Boot: incrementi di r. Standby: VM residenti ma non attive.
if isfield(b,'r_log') && ~isempty(b.r_log)
    dboot = max(0, diff(b.r_log(:, idx_dec), 1, 2));
    o.boot_series    = sum(dboot, 1);
    o.boot_count     = sum(dboot, 'all');
    o.standby_series = sum(b.r_log(:, idx_dec) - b.n_log(:, idx_dec), 1);
    o.standby_tot    = sum(o.standby_series);
else
    o.boot_series = []; o.boot_count = NaN;
    o.standby_series = []; o.standby_tot = NaN;
end
% Cambi di allocazione: per RR il "boot" non e' definito allo stesso
% modo, questo e' il conteggio confrontabile usato finora.
o.nchange_count = sum(abs(diff(b.n_log(:, idx_dec), 1, 2)), 'all');

o.waste_series = b.waste_log(idx_dec);
o.waste_Wh_tot = sum(o.waste_series);

if isfield(b,'underflow_log')
    o.underflow_series = b.underflow_log(idx_dec);
    o.underflow_Wh_tot = sum(o.underflow_series);
else
    o.underflow_series = []; o.underflow_Wh_tot = NaN;
end
if isfield(b,'short_Wh_log')
    o.short_series = b.short_Wh_log(idx_dec);
    o.short_Wh_tot = sum(o.short_series, 'omitnan');
else
    o.short_series = []; o.short_Wh_tot = NaN;
end
if isfield(b,'waste_Wh_log')
    o.waste_horizon_series = b.waste_Wh_log(idx_dec);
    o.waste_horizon_tot    = sum(o.waste_horizon_series, 'omitnan');
end
end

function j = local_obj(b, cfg, idx_dec)
% Componenti dell'obiettivo: grezze (come le restituisce il solver) e
% PESATE (col peso con cui entrano davvero). Le pesate rispondono a
% "quale termine conta davvero"; le grezze permettono di ripesare a
% posteriori senza rilanciare nulla.
terms = {'J_DoD','J_boot','J_energy','J_unmet','J_short','J_standby','J_waste'};
wts   = [cfg.alpha, cfg.beta, cfg.gamma, cfg.W_deficit, cfg.w_short, cfg.w_standby, 0];

j = struct(); j.terms = terms; j.weights = wts;
for i = 1:numel(terms)
    f = [terms{i} '_log'];
    if ~isfield(b, f), continue; end
    ser = b.(f)(idx_dec);
    j.([terms{i} '_series']) = ser;
    j.([terms{i} '_mean'])   = mean(ser, 'omitnan');
    j.([terms{i} '_w_mean']) = wts(i) * mean(ser, 'omitnan');
end

if isfield(b,'J_log')
    j.J_total_series = b.J_log(idx_dec);
    j.J_total_mean   = mean(j.J_total_series, 'omitnan');
    % Quota di ciascun termine sul costo totale: la lettura diretta di
    % quale componente domina l'obiettivo.
    shares = nan(1, numel(terms));
    for i = 1:numel(terms)
        fn = [terms{i} '_w_mean'];
        if isfield(j, fn), shares(i) = j.(fn) / max(j.J_total_mean, eps); end
    end
    j.weighted_share = shares;
end
end

function k = local_comp(b, idx_dec)
% Tempi PARTIZIONATI (build / solve / wall) con serie complete, piu'
% dimensioni del problema, sforzo del B&B e CPU.
k = struct();

time_fields = {'solvertime','buildtime','walltime','yalmiptime', ...
               'cpu_build','cpu_solve','runtime'};
for i = 1:numel(time_fields)
    f = [time_fields{i} '_log'];
    if ~isfield(b, f), continue; end
    x = b.(f)(idx_dec);
    k.([time_fields{i} '_series']) = x;
    k.([time_fields{i} '_p50'])  = median(x, 'omitnan');
    k.([time_fields{i} '_p75'])  = prctile(x, 75);
    k.([time_fields{i} '_p95'])  = prctile(x, 95);
    k.([time_fields{i} '_p99'])  = prctile(x, 99);
    k.([time_fields{i} '_max'])  = max(x, [], 'omitnan');
    k.([time_fields{i} '_mean']) = mean(x, 'omitnan');
    k.([time_fields{i} '_tot'])  = sum(x, 'omitnan');
end

% Parallelismo effettivo: CPU-secondi per secondo di wall nel solve.
% Con Threads=4: ~4 = thread saturi, ~1 = di fatto seriale.
if isfield(k,'cpu_solve_series') && isfield(k,'solvertime_series')
    ratio = k.cpu_solve_series ./ max(k.solvertime_series, eps);
    k.parallel_ratio_series = ratio;
    k.parallel_ratio_p50 = median(ratio, 'omitnan');
    k.parallel_ratio_p95 = prctile(ratio, 95);
end

% Quota del build sul tempo per slot: dice se il collo di bottiglia e'
% YALMIP (costruzione) o Gurobi (risoluzione).
if isfield(k,'buildtime_series') && isfield(k,'solvertime_series')
    tot = k.buildtime_series + k.solvertime_series;
    k.build_share_series = k.buildtime_series ./ max(tot, eps);
    k.build_share_p50 = median(k.build_share_series, 'omitnan');
end

size_fields = {'n_var','n_bin','n_int','n_cont','n_con','nnz_A', ...
               'nodecount','itercount','mipgap','work','S_t', ...
               'fix_frac','sat_frac','proj_err'};
for i = 1:numel(size_fields)
    f = [size_fields{i} '_log'];
    if ~isfield(b, f), continue; end
    x = b.(f)(idx_dec);
    k.([size_fields{i} '_series']) = x;
    k.([size_fields{i} '_p50'])  = median(x, 'omitnan');
    k.([size_fields{i} '_p95'])  = prctile(x, 95);
    k.([size_fields{i} '_max'])  = max(x, [], 'omitnan');
    k.([size_fields{i} '_mean']) = mean(x, 'omitnan');
end

if isfield(b,'censored_log')
    k.censored_series = b.censored_log(idx_dec);
    k.censor_rate     = mean(k.censored_series);
end
if isfield(b,'solver_status')
    k.status_series = b.solver_status(idx_dec);
    k.fail_rate     = mean(k.status_series ~= 0);
    k.n_timelimit   = sum(k.status_series == 3);
end
if isfield(b,'wall_total'), k.wall_total = b.wall_total; end
end

function meta = local_meta(cfg)
meta.matlab_release = version('-release');
try, meta.gurobi_version = gurobi_version(); catch, meta.gurobi_version = 'n/a'; end
meta.hostname = getenv('COMPUTERNAME');
meta.numcores = feature('numcores');
meta.Threads  = cfg.Threads;
meta.datetime = datestr(now);
try
    m = memory; meta.mem_used_MB = m.MemUsedMATLAB/1e6;
catch
    meta.mem_used_MB = NaN;
end
end
