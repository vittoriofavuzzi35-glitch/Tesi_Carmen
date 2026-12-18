function generate_scenario_data_multishell(T_sim, Hp, dt_step, H_max_val, shells, root_cfg, plot_diagnostics)
%% ================================================================
%  GENERATE_SCENARIO_DATA_MULTISHELL
% ------------------------------------------------------------------
%  Scenario multi-shell Walker-Delta per satellite edge computing.
%
%  MOTIVAZIONE / REALISMO:
%   Le mega-costellazioni operative reali (Starlink, Amazon Leo/Kuiper,
%   OneWeb) sono organizzate in SHELL: ogni shell e' un insieme di
%   satelliti che condividono LA STESSA altitudine E LA STESSA
%   inclinazione (definizione operativa standard, usata anche per
%   identificare gli shell dai dati TLE reali). L'eterogeneita' e'
%   TRA shell, non dentro: ogni shell e' internamente omogeneo
%   (Walker-Delta), gli shell differiscono per altitudine/inclinazione.
%
%   Per ottenere eterogeneita' di PERCENTUALE DI ECLISSE tra shell in
%   modo realistico:
%     - inclinazioni DIVERSE tra shell -> diverso beta angle medio ->
%       diversa durata di eclisse (leva principale);
%     - altitudini VICINE tra shell (differenza di poche decine di km),
%       coerente con le costellazioni reali (shell a inclinazioni
%       diverse hanno piccole differenze di altitudine per facilitare
%       deployment/coordinamento) e necessario per mantenere gli ISL
%       inter-shell geometricamente gestibili.
%
%   ASSUNZIONE PROSPETTICA: il root raccoglie/decide su satelliti di
%   PIU' shell, quindi assume ISL inter-shell. Nella pratica attuale
%   gli ISL sono prevalentemente intra-shell; quelli inter-shell sono
%   piu' impegnativi e ancora prospettici. Va quindi presentato come
%   architettura avanzata/futura, non come deployment consolidato. La
%   scelta di altitudini vicine tra shell rende l'assunzione il piu'
%   plausibile possibile (distanze ISL contenute).
%
%  OUTPUT (compatibile con MPC_Block2_reduced_visibility_v2.m, piu'
%  shell_id_pool per la diagnostica per shell):
%    V, H_profile_real, S_pool, S, root_idx, plane_id, plane_id_pool,
%    shell_id_pool, sampleTimes, dt_step, T_sim, Hp, T_total, H_max_val
%
%  INPUT:
%    shells   : struct array, un elemento per shell, con campi:
%               .alt_km   (altitudine [km])
%               .inc_deg  (inclinazione [deg])
%               .P        (numero piani)
%               .satsPP   (satelliti per piano)
%               .F        (phasing Walker-Delta, 0<=F<P)
%    root_cfg : struct con .alt_km, .inc_deg, .raan_deg, .ta0_deg
%               (se assente, root a altitudine/inclinazione intermedia)
% ================================================================

if nargin < 1 || isempty(T_sim),           T_sim  = 180;  end
if nargin < 2 || isempty(Hp),               Hp     = 40;   end
if nargin < 3 || isempty(dt_step),          dt_step = 60;  end
if nargin < 4 || isempty(H_max_val),        H_max_val = 6.5; end

% --- Default: due shell ispirati a costellazioni reali -------------
%   Shell 1: 550 km / 53 deg  (tipo Starlink shell-1, inclinazione
%            moderata -> eclisse mediamente piu' alta e uniforme)
%   Shell 2: 570 km / 87 deg  (quasi-polare, altitudine vicina ->
%            forte escursione di beta tra piani, include regimi di
%            eclisse molto bassa / quasi full-sun)
if nargin < 5 || isempty(shells)
    shells = struct( ...
        'alt_km',  {540, 580}, ...
        'inc_deg', {50,  87 }, ...
        'P',       {8,   8  }, ...
        'satsPP',  {5,   5  }, ...
        'F',       {1,   1  });
end

if nargin < 6 || isempty(root_cfg)
    % root ad altitudine/inclinazione intermedia, per vedere entrambi gli shell
    root_cfg = struct('alt_km', 560, 'inc_deg', 70, 'raan_deg', 0, 'ta0_deg', 0);
end

if nargin < 7 || isempty(plot_diagnostics), plot_diagnostics = false; end

%% ================================================================
% SECTION 0 - SETUP SCENARIO E PARAMETRI TEMPORALI
% ================================================================
T_total   = T_sim + Hp;
startTime = datetime(2026,7,8,0,0,0);
stopTime  = startTime + seconds(dt_step * (T_total-1));

sc  = satelliteScenario(startTime, stopTime, dt_step);
%play(sc)
R_E = 6371;   % km

%% ================================================================
% SECTION 1 - ROOT (satellite di raccolta, NON parte di alcuno shell)
% ================================================================
sat_root = satellite(sc, ...
    (R_E + root_cfg.alt_km)*1e3, 0, root_cfg.inc_deg, ...
    root_cfg.raan_deg, 0, root_cfg.ta0_deg, ...
    'Name','Root','OrbitPropagator','two-body-keplerian');

%% ================================================================
% SECTION 2 - POOL: PIU' SHELL WALKER-DELTA CONCATENATI
% ================================================================
nShells       = numel(shells);
pool_sats     = [];     % array oggetti satellite
plane_id_pool = [];     % id piano GLOBALE (progressivo su tutti gli shell)
shell_id_pool = [];     % id shell di appartenenza
raan_nom_pool = [];     % RAAN nominale atteso del piano (per diagnostica)

plane_offset = 0;       % offset per numerare i piani globalmente

for s = 1:nShells
    sh       = shells(s);
    T_walker = sh.P * sh.satsPP;
    sma      = (R_E + sh.alt_km) * 1e3;

    if sh.F < 0 || sh.F >= sh.P
        error('Shell %d: F deve soddisfare 0 <= F < P (F=%d, P=%d).', s, sh.F, sh.P);
    end

    sats_s = walkerDelta(sc, sma, sh.inc_deg, T_walker, sh.P, sh.F, ...
        'Name', sprintf('Sh%d', s), ...
        'OrbitPropagator', 'two-body-keplerian');

    RAAN_expected = mod((0:sh.P-1) * (360/sh.P), 360);

    for k = 1:T_walker
        oe_k   = orbitalElements(sats_s(k));
        raan_k = mod(oe_k.RightAscensionOfAscendingNode, 360);
        [~, p_local] = min(abs(mod(raan_k - RAAN_expected + 180, 360) - 180));

        pool_sats     = [pool_sats, sats_s(k)];
        plane_id_pool = [plane_id_pool, plane_offset + p_local];
        shell_id_pool = [shell_id_pool, s];
        raan_nom_pool = [raan_nom_pool, RAAN_expected(p_local)];
    end

    plane_offset = plane_offset + sh.P;
end

S_pool   = numel(pool_sats);
S        = S_pool + 1;
root_idx = 1;
plane_id = [1, plane_id_pool + 1];   % +1 perche' root occupa indice 1

fprintf('\n================================================\n');
fprintf('Scenario MULTI-SHELL Walker-Delta (T_sim=%d, Hp=%d, T_total=%d, dt=%ds)\n', ...
    T_sim, Hp, T_total, dt_step);
for s = 1:nShells
    sh = shells(s);
    fprintf('  Shell %d: alt=%.0f km | inc=%.1f deg | P=%d | %d sat/piano | F=%d | tot=%d\n', ...
        s, sh.alt_km, sh.inc_deg, sh.P, sh.satsPP, sh.F, sh.P*sh.satsPP);
end
fprintf('  Root: alt=%.0f km | inc=%.1f deg\n', root_cfg.alt_km, root_cfg.inc_deg);
fprintf('  Pool totale: %d satelliti su %d shell\n', S_pool, nShells);
fprintf('================================================\n\n');

%% ================================================================
% SECTION 3 - VISIBILITA' ROOT -> POOL (access), DINAMICA
% ================================================================
V = zeros(S, T_total);
V(root_idx, :) = 1;
sampleTimes = startTime:seconds(dt_step):stopTime;

for i = 1:S_pool
    ac = access(sat_root, pool_sats(i));
    V(i+1, :) = double(accessStatus(ac));
end

visible_pool = sum(V(2:end,:), 1);
fprintf("Visibilita'' media pool = %.2f | min = %d | max = %d\n", ...
    mean(visible_pool), min(visible_pool), max(visible_pool));

% --- Visibilita' per shell: verifica che il root veda ENTRAMBI ---
fprintf("\n--- Visibilita'' media per shell (il root deve vedere entrambi) ---\n");
for s = 1:nShells
    idx_s = find(shell_id_pool == s);
    vis_s = mean(sum(V(idx_s+1, :), 1));   % +1 offset root
    frac_s = mean(V(idx_s+1, :), 'all');
    fprintf('  Shell %d: media sat visibili/slot = %.2f | frazione visibilita'' = %.3f\n', ...
        s, vis_s, frac_s);
end

if plot_diagnostics
    figure;
    histogram(visible_pool);
    xlabel('Numero satelliti pool visibili'); ylabel('Occorrenze');
    title('Distribuzione satelliti visibili dal root (multi-shell)'); grid on;
end



%% ================================================================
% SECTION 3bis - VISIBILITA' PER PIANO E POTERE DECISIONALE
% ================================================================
uplanes = unique(plane_id_pool);
nPlanes = numel(uplanes);

% Matrice [nPlanes x T_total]: 1 se il piano ha >=1 satellite visibile allo slot t
planeVisible = false(nPlanes, T_total);
fprintf("\n--- Visibilita'' per PIANO orbitale ---\n");
for pp = 1:nPlanes
    idx_p   = find(plane_id_pool == uplanes(pp));  % indici pool (1..S_pool)
    V_plane = V(idx_p+1, :);                        % +1 offset root
    s_of_p  = shell_id_pool(idx_p(1));

    planeVisible(pp, :) = any(V_plane, 1);          % piano "raggiungibile" allo slot t
    frac_any  = mean(planeVisible(pp, :));          % frazione slot con almeno 1 sat visibile
    mean_sats = mean(sum(V_plane, 1));              % media sat visibili/slot da quel piano
    frac_cell = mean(V_plane, 'all');               % visibilita' media del singolo sat

    fprintf(['  Piano %2d (shell %d, %d sat): raggiungibile %.1f%% del tempo | ', ...
             'sat visibili/slot = %.2f | vis. media singolo sat = %.1f%%\n'], ...
        uplanes(pp), s_of_p, numel(idx_p), 100*frac_any, mean_sats, 100*frac_cell);
end

% --- Potere decisionale: quanti piani distinti simultaneamente visibili ---
nPlanesPerSlot = sum(planeVisible, 1);   % [1 x T_total]

fprintf("\n--- Potere decisionale del root (piani distinti visibili per slot) ---\n");
fprintf('  Media piani simultanei = %.2f | min = %d | max = %d\n', ...
    mean(nPlanesPerSlot), min(nPlanesPerSlot), max(nPlanesPerSlot));
fprintf('  Slot con 0 piani  : %.1f%%\n', 100*mean(nPlanesPerSlot==0));
fprintf('  Slot con 1 piano  : %.1f%%  (nessuna scelta inter-piano)\n', 100*mean(nPlanesPerSlot==1));
fprintf('  Slot con >=2 piani: %.1f%%  (scelta inter-piano reale)\n', 100*mean(nPlanesPerSlot>=2));
fprintf('  Slot con >=3 piani: %.1f%%\n', 100*mean(nPlanesPerSlot>=3));

if plot_diagnostics
    figure('Name','Potere decisionale inter-piano','NumberTitle','off');
    subplot(2,1,1);
    imagesc(planeVisible); colormap(gray);
    xlabel('Timeslot'); ylabel('Piano'); title('Raggiungibilita'' piano \times slot (bianco = visibile)');
    subplot(2,1,2);
    histogram(nPlanesPerSlot, -0.5:1:(nPlanes+0.5));
    xlabel('Numero di piani distinti visibili nello slot'); ylabel('Occorrenze');
    title('Distribuzione del potere di scelta inter-piano'); grid on;
end

%% ================================================================
% SECTION 4 - HARVESTING PROFILE REALE (eclipse/illuminazione)
% ================================================================
ecl_root = eclipse(sat_root);
ecl_pool = eclipse(pool_sats);

illum_root = eclipseStatus(ecl_root);
illum_pool = eclipseStatus(ecl_pool);
pct_pool   = eclipsePercentage(ecl_pool);

fprintf("\n--- Eclipse pct medio per SHELL (eterogeneita'' inter-shell) ---\n");
for s = 1:nShells
    idx_s = find(shell_id_pool == s);
    fprintf('  Shell %d (inc=%.1f deg): eclipse pct medio = %.2f%%  [min=%.2f%% max=%.2f%%]\n', ...
        s, shells(s).inc_deg, mean(pct_pool(idx_s)), min(pct_pool(idx_s)), max(pct_pool(idx_s)));
end

fprintf("\n--- Eclipse pct per piano (dettaglio) ---\n");
uplanes = unique(plane_id_pool);
for pp = uplanes
    idx_p = find(plane_id_pool == pp);
    s_of_p = shell_id_pool(idx_p(1));
    fprintf('  Piano %2d (shell %d, RAAN~%.1f): eclipse pct medio = %.2f%%  (n_sat=%d)\n', ...
        pp, s_of_p, raan_nom_pool(idx_p(1)), mean(pct_pool(idx_p)), numel(idx_p));
end

% spread inter-shell (media per shell)
pct_shell_mean = arrayfun(@(s) mean(pct_pool(shell_id_pool==s)), 1:nShells);
spread_intershell = max(pct_shell_mean) - min(pct_shell_mean);
fprintf('\nSpread eclipse pct TRA shell (medie): %.2f%%\n', spread_intershell);
if spread_intershell < 5
    warning(['Spread inter-shell < 5%%: gli shell scelti non offrono ', ...
        'abbastanza eterogeneita'' di eclisse. Aumenta la differenza di ', ...
        'inclinazione tra shell o cambia epoca (startTime).']);
end

H_max = H_max_val * ones(S_pool+1, 1);
H_profile_real = zeros(S, T_total);
H_profile_real(1, :) = H_max(1) * illum_root;
for i = 1:S_pool
    H_profile_real(i+1, :) = H_max(i+1) * illum_pool(i, :);
end

%% ================================================================
% SECTION 5 - SALVATAGGIO DATI PER IL BLOCK 2
% ================================================================
save('scenario_data.mat', ...
    'V', 'H_profile_real', 'S_pool', 'S', 'root_idx', 'plane_id', ...
    'plane_id_pool', 'shell_id_pool', 'sampleTimes', 'dt_step', ...
    'T_sim', 'Hp', 'T_total', 'H_max_val');

fprintf("\nDati salvati in scenario_data.mat (V, H_profile_real, shell_id_pool, ...)\n");

end