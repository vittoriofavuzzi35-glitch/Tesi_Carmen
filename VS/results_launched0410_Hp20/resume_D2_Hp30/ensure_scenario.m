function meta = ensure_scenario(cfg)
%% ================================================================
%  ENSURE_SCENARIO
%  Garantisce che 'scenario_data.mat', nella cwd corrente, corrisponda
%  a cfg (dt_step, H_max_val, T_total=T_sim+Hp, shells/root_cfg), usando
%  una cache locale per evitare di rigenerare lo scenario orbitale
%  (satelliteScenario + propagazione) ad ogni run.
%
%  NOTA FISICA IMPORTANTE: lo scenario orbitale (V, H_profile_real)
%  dipende SOLO da (dt_step, H_max_val, T_total, shells, root_cfg), non
%  dalla suddivisione T_total = T_sim + Hp. Uno sweep su Hp a T_sim fisso
%  quindi NON richiede rigenerazione se T_total e' gia' in cache con
%  un'altra suddivisione -- e' esattamente il caso comune degli sweep.
%
%  La cache vive FUORI dalla cartella di lavoro (che e' dentro OneDrive):
%  copiare/salvare ripetutamente file da alcune decine di MB dentro una
%  cartella sincronizzata puo' dare lock/latenze transitorie durante uno
%  sweep lungo.
%
%  INPUT : cfg (da exp_config.m), campi usati: T_sim, Hp, dt_step,
%          H_max_val, shells, root_cfg, scenario_tag (opzionale)
%  OUTPUT: meta, i campi chiave riletti dal file EFFETTIVAMENTE in cwd
%          dopo l'operazione (mai assunti, sempre riverificati) + il
%          path della cache usata.
% ================================================================

% cfg.scenario_T_total (opzionale, Fase 2): forza uno scenario master piu'
% lungo di T_sim+Hp, cosi' piu' punti di sweep con finestre [t0,...]
% diverse condividono lo stesso scenario orbitale senza rigenerarlo. Se
% assente/vuoto, comportamento Fase 1 invariato (T_total = T_sim+Hp).
if isfield(cfg,'scenario_T_total') && ~isempty(cfg.scenario_T_total)
    T_total = cfg.scenario_T_total;
    Hp_arg  = cfg.Hp;
    T_sim_arg = T_total - Hp_arg;
    assert(T_sim_arg > 0, 'ensure_scenario: scenario_T_total (%d) <= Hp (%d).', T_total, Hp_arg);
else
    T_total = cfg.T_sim + cfg.Hp;
    T_sim_arg = cfg.T_sim; Hp_arg = cfg.Hp;
end

if isempty(cfg.shells) && isempty(cfg.root_cfg)
    shells_tag = 'default2shell';
else
    if ~isfield(cfg,'scenario_tag') || isempty(cfg.scenario_tag)
        error(['ensure_scenario: cfg.shells/root_cfg non default ma ' ...
               'cfg.scenario_tag assente. Assegnare un tag esplicito ' ...
               '(es. ''small1shell'') per non confondere le cache.']);
    end
    shells_tag = cfg.scenario_tag;
end

cache_dir = fullfile(getenv('LOCALAPPDATA'), 'layer2_scenario_cache');
if ~isfolder(cache_dir), mkdir(cache_dir); end

key = sprintf('scen_dt%d_H%s_T%d_%s.mat', cfg.dt_step, ...
    strrep(sprintf('%.4g', cfg.H_max_val), '.', 'p'), T_total, shells_tag);
cachefile = fullfile(cache_dir, key);

if ~isfile(cachefile)
    fprintf('[ensure_scenario] cache assente (%s): rigenero scenario orbitale...\n', key);
    generate_scenario_data_multishell(T_sim_arg, Hp_arg, cfg.dt_step, ...
        cfg.H_max_val, cfg.shells, cfg.root_cfg, false);
    % generate_scenario_data_multishell salva sempre 'scenario_data.mat'
    % nella cwd corrente (nome fisso, non parametrico): la copiamo in
    % cache subito dopo.
    copyfile('scenario_data.mat', cachefile);
else
    % SEMPRE copiato dalla cache, senza scorciatoie "tanto e' gia' giusto":
    % (T_total, dt_step, H_max_val) da SOLI non distinguono scenari con
    % `shells` diversi (es. S_pool=40 vs 80 possono avere lo stesso
    % T_total) -- un controllo "il file in cwd sembra gia' a posto"
    % basato solo su quei tre campi puo' riusare in silenzio lo scenario
    % SBAGLIATO (bug reale, trovato da uno smoke test: vedi cronologia).
    % Il costo di una copyfile in piu' (frazioni di secondo, anche su
    % OneDrive) e' trascurabile rispetto al rischio di uno scenario errato.
    fprintf('[ensure_scenario] uso cache esistente (%s)\n', key);
    copyfile(cachefile, 'scenario_data.mat');
end

% L'invariante "scenario_data.mat in cwd e' quello atteso" e' sempre
% RIVERIFICATA dopo l'operazione, mai assunta.
meta = load('scenario_data.mat', 'V', 'H_profile_real', 'S_pool', 'root_idx', ...
    'T_total', 'plane_id_pool', 'shell_id_pool', 'sampleTimes', 'dt_step', 'H_max_val');
assert(meta.T_total == T_total, ...
    'ensure_scenario: T_total in scenario_data.mat (%d) != atteso (%d).', meta.T_total, T_total);
assert(isequal(meta.dt_step, cfg.dt_step) && isequal(meta.H_max_val, cfg.H_max_val), ...
    'ensure_scenario: dt_step/H_max_val in scenario_data.mat non corrispondono a cfg.');

meta.cachefile = cachefile;
end
