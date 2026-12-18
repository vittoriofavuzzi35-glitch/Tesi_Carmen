%% ================================================================
%  UNDERFLOW_LOCALIZATION - dove e quando cade l'energia sotto E_min (MPC)
%
%  Nei file out.mpc.underflow_log e' un aggregato (1 x T): per localizzare
%  l'energia persa servono i valori per satellite. Si ricostruiscono dal
%  bilancio energetico che il controllore usa per l'aggiornamento dello stato:
%
%     E_raw(s,t) = E(s,t) + H(s,t) - p_base(s) - p_vm(t) * n(s,t)
%                  - p_standby * max(r(s,t) - n(s,t), 0)
%
%     U(s,t)     = max(0, E_min(s) - E_raw(s,t))
%
%  Verifica integrata: sum_s U(s,t) deve coincidere con underflow_log(t).
%
%  Righe prodotte (quote % dell'energia totale sotto E_min):
%    - prime 6 h (possibile transitorio del warm-up)
%    - picco pomeridiano 12-18 h
%    - in slot in cui il satellite e' visibile
%    - in eclisse (H = 0)
%    - satelliti coinvolti / quota dei 5 peggiori
%    - sui satelliti visibili per piu' del 30% della giornata
%    - correlazione (Pearson) con la frazione di visibilita' del satellite
%% ================================================================

clear;
clc;
close all;


%% ================================================================
%  CONFIGURAZIONE
%% ================================================================

cfg_u = struct();

cfg_u.data_dir   = '.';
cfg_u.spool_dir  = 'spool';
cfg_u.out_dir    = 'figs_load';

cfg_u.hours_early = 6;          % transitorio iniziale: prime 6 h
cfg_u.hours_peak  = [12 18];    % picco pomeridiano
cfg_u.vis_thr     = 0.30;       % soglia frazione di visibilita'
cfg_u.n_top       = 5;          % quanti "peggiori" considerare
cfg_u.tol         = 1e-6;       % tolleranza numerica

%        etichetta   file
cases = { ...
    'S=40', 'Spool_S40.mat'; ...
    'S=20', 'Spool_S20.mat'};

nC = size(cases, 1);

if ~isfolder(cfg_u.out_dir)
    mkdir(cfg_u.out_dir);
end


%% ================================================================
%  ANALISI
%% ================================================================

R   = cell(1, nC);    % risultati numerici
SAT = cell(1, nC);    % tabelle per satellite

for c = 1:nC

    f = fullfile(cfg_u.data_dir, cfg_u.spool_dir, cases{c,2});

    if ~isfile(f)
        error('File non trovato: %s (cwd: %s)', f, pwd);
    end

    D   = load(f, 'cfg', 'out', 'env_slim');
    M   = D.out.mpc;
    env = D.env_slim;

    if isfield(M, 't_stop')
        T = double(M.t_stop);
    else
        T = double(D.cfg.T_sim);
    end

    spH = 3600 / double(D.cfg.dt_step);       % slot per ora

    % ------------------------------------------------------------
    % Ricostruzione dell'energia sotto E_min per satellite e slot
    % ------------------------------------------------------------

    E  = double(M.E_log(:, 1:T));
    n  = double(M.n_log(:, 1:T));
    r  = double(M.r_log(:, 1:T));
    H  = double(env.H_profile_pool(:, 1:T));
    V  = logical(env.V_pool(:, 1:T));

    pb   = double(env.p_base(:));              % S x 1
    pv   = double(env.p_vm_t(1:T));            % 1 x T
    Emin = double(env.E_min(:));               % S x 1
    ps   = double(D.cfg.p_standby);

    E_raw = E + H - pb - pv .* n - ps * max(r - n, 0);

    U = max(0, Emin - E_raw);                  % S x T

    % Verifica contro l'aggregato salvato
    u_log = double(M.underflow_log(:))';
    err   = max(abs(sum(U, 1) - u_log(1:T)));

    if err > cfg_u.tol * max(1, max(u_log))
        warning( ...
            '%s: ricostruzione non coerente con underflow_log (max err = %.3g).', ...
            cases{c,1}, err);
    else
        fprintf('%s: ricostruzione verificata (max err = %.2g).\n', cases{c,1}, err);
    end

    % ------------------------------------------------------------
    % Finestre e maschere
    % ------------------------------------------------------------

    S   = size(U, 1);
    tot = sum(U, 'all');

    w_early = false(1, T);
    w_early(1 : min(T, round(cfg_u.hours_early * spH))) = true;

    w_peak = false(1, T);
    w_peak(round(cfg_u.hours_peak(1) * spH) + 1 : ...
           min(T, round(cfg_u.hours_peak(2) * spH))) = true;

    ecl = (H <= 1e-9);                         % eclisse: nessuna raccolta

    sat     = sum(U, 2);                       % energia persa per satellite
    visfrac = mean(V, 2);                      % frazione di visibilita'

    sat_sorted = sort(sat, 'descend');
    n_top      = min(cfg_u.n_top, S);

    cc = corrcoef(visfrac, sat);

    % ------------------------------------------------------------
    % Quote [%]
    % ------------------------------------------------------------

    q = struct();

    q.tot_energy = tot;
    q.early      = 100 * sum(U(:, w_early), 'all') / tot;
    q.peak       = 100 * sum(U(:, w_peak),  'all') / tot;
    q.visible    = 100 * sum(U .* V,   'all') / tot;
    q.eclipse    = 100 * sum(U .* ecl, 'all') / tot;
    q.n_sat      = nnz(sat > cfg_u.tol);
    q.S          = S;
    q.top        = 100 * sum(sat_sorted(1:n_top)) / tot;
    q.vis_thr    = 100 * sum(sat(visfrac > cfg_u.vis_thr)) / tot;
    q.corr       = cc(1, 2);

    R{c} = q;

    SAT{c} = table( ...
        (1:S)', visfrac, sat, 100 * sat / tot, ...
        'VariableNames', {'sat', 'vis_frac', 'underflow', 'underflow_share_pct'});

    writetable(SAT{c}, fullfile(cfg_u.out_dir, ...
        sprintf('tab_underflow_per_sat_%s.csv', strrep(cases{c,1}, '=', ''))));

end


%% ================================================================
%  TABELLA
%% ================================================================

row_names = { ...
    sprintf('prime %d h (possibile transitorio del warm-up)', cfg_u.hours_early); ...
    sprintf('picco pomeridiano %d-%d h', cfg_u.hours_peak(1), cfg_u.hours_peak(2)); ...
    'in slot in cui il satellite e'' visibile'; ...
    'in eclisse'; ...
    sprintf('satelliti coinvolti / quota dei %d peggiori', cfg_u.n_top); ...
    sprintf('sui satelliti visibili per piu'' del %d%% della giornata', ...
            round(100 * cfg_u.vis_thr)); ...
    'correlazione con la frazione di visibilita'''};

cells = cell(numel(row_names), nC);

for c = 1:nC

    q = R{c};

    cells{1,c} = sprintf('%.1f%%', q.early);
    cells{2,c} = sprintf('%.0f%%',  q.peak);
    cells{3,c} = sprintf('%.0f%%',  q.visible);
    cells{4,c} = sprintf('%.0f%%',  q.eclipse);
    cells{5,c} = sprintf('%d di %d / %.0f%%', q.n_sat, q.S, q.top);
    cells{6,c} = sprintf('%.0f%%',  q.vis_thr);
    cells{7,c} = sprintf('%+.2f',   q.corr);

end

Tb = cell2table(cells, ...
    'RowNames', row_names, ...
    'VariableNames', matlab.lang.makeValidName(cases(:,1)'));

disp(Tb);

writetable(Tb, fullfile(cfg_u.out_dir, 'tab_underflow_localization.csv'), ...
    'WriteRowNames', true);

fprintf('\nTabelle salvate in "%s".\n', cfg_u.out_dir);