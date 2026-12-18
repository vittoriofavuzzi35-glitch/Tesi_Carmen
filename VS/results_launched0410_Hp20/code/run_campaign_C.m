function run_campaign_C(outdir)
%% ================================================================
%  RUN_CAMPAIGN_C -- orchestratore del Blocco C (sweep).
%
%  Ordine scelto per VALORE PER ORA DI CALCOLO, non per numerazione:
%  prima le campagne che producono piu' risultati in meno tempo, cosi'
%  ci sono dati utilizzabili presto invece di aspettare D2.
%
%  Ogni campagna e' isolata in try/catch: una che fallisce non abbatte
%  la coda. Ogni punto dentro una campagna e' gia' protetto da
%  run_sweep_ofat (salvataggio dopo ogni punto + resume + checkpoint
%  intermedio), quindi un'interruzione costa al massimo un punto
%  parziale, mai l'intera notte.
%
%  Rilanciando lo script dopo un'interruzione, i punti gia' completati
%  vengono saltati automaticamente.
% ================================================================

if nargin < 1 || isempty(outdir), outdir = '..'; end

% CAMPAGNA Hp20 (copia in results_launched0410_Hp20/code): guardia contro il
% codice stale. Esistono piu' copie omonime di questi .m (NOPILOT/VS e altre):
% se MATLAB risolvesse exp_config fuori da questa cartella, la campagna
% girerebbe in silenzio a Hp=30 e mescolerebbe i risultati.
here = fileparts(mfilename('fullpath'));
if ~strcmpi(fileparts(which('exp_config')), here) || ~strcmpi(pwd, here)
    error('run_campaign_C:stalePath', 'cwd/exp_config fuori da %s (cwd=%s, exp_config=%s)', ...
        here, pwd, which('exp_config'));
end
c0 = exp_config();
if c0.Hp ~= 20, error('run_campaign_C:wrongHp', 'exp_config.Hp=%d, atteso 20', c0.Hp); end
fprintf('[run_campaign_C] guardia OK: codice in %s, Hp nominale=%d\n', here, c0.Hp);
if ~isfolder(outdir), mkdir(outdir); end

go = struct();
go.T_sim = 1440;                 % 24h per tutte le analisi
go.t0 = 1;
go.scenario_T_total = 1500;      % scenario master condiviso fra i punti
go.wall_budget_s = 8*3600;       % tetto per punto: nessun punto puo' divorare la notte
go.outdir = outdir;
go.checkpoint_every = 200;       % ~1 checkpoint ogni 200 slot

t_all = tic;
fprintf('\n################ BLOCCO C -- avvio %s ################\n', datestr(now));

% Asse Hp NON rilanciato: lo sweep OFAT di results_launched0210 resta valido
% (varia solo Hp) ed e' copiato in ../sweep_Hp_index_from0210.mat; il suo
% punto Hp_20_TL60 (4 rami, 24h) e' anche il run principale di questa campagna.
campaigns = { ...
    'Spool',  'sweep_Spool_index.mat',  '~0.2h -- include S20, regime di rottura'; ...
    'lambda', 'sweep_lambda_index.mat', '~0.5h -- sensibilita al carico'; ...
    'mipgap', 'sweep_MIPGap_index.mat', '~1.4h -- tolleranza del solver'};

for i = 1:size(campaigns,1)
    ax = campaigns{i,1}; fn = campaigns{i,2}; note = campaigns{i,3};
    fprintf('\n################ C%d: %s (%s) ################\n', i, ax, note);
    t_c = tic;
    try
        run_sweep_ofat({ax}, fullfile(outdir, fn), go);
        fprintf('################ C%d (%s) OK in %.1f h ################\n', i, ax, toc(t_c)/3600);
    catch ME
        fprintf(2, '################ C%d (%s) FALLITA: %s ################\n', i, ax, ME.message);
        fprintf(2, '%s\n', getReport(ME, 'extended', 'hyperlinks', 'off'));
    end
end

%% ---- D2: ridotto vs completo (il piu' costoso, per ultimo) --------
fprintf('\n################ C5: D2 ridotto vs completo (~1.7h a Hp=20) ################\n');
t_c = tic;
try
    D2 = run_opt_gap_D2(fullfile(outdir, 'opt_gap_D2_24h.mat')); %#ok<NASGU>
    fprintf('################ C5 (D2) OK in %.1f h ################\n', toc(t_c)/3600);
catch ME
    fprintf(2, '################ C5 (D2) FALLITA: %s ################\n', ME.message);
    fprintf(2, '%s\n', getReport(ME, 'extended', 'hyperlinks', 'off'));
end

fprintf('\n################ BLOCCO C concluso in %.1f h (%s) ################\n', ...
    toc(t_all)/3600, datestr(now));
end
