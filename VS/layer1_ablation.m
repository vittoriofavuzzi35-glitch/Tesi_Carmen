%% ================================================================
%  LAYER1_ABLATION - il vincolo energetico di Layer 1 conta davvero?
% ------------------------------------------------------------------
%  Confronta le tre modalita' di valutazione del cap di energy-neutrality
%  (vedi layer1_energy_cap.m e cfg.l1_energy in layer1_demand_series.m):
%
%    'lambda_bar' : un solo cap di progetto, calcolato sulla media
%                   giornaliera. E' il default del workflow: la
%                   neutralita' energetica e' un'affermazione di lungo
%                   periodo, e la garanzia istantanea la da' la batteria
%                   modellata nel Block 2.
%    'lambda_t'   : cap ricalcolato a ogni slot sul lambda istantaneo,
%                   cioe' neutralita' imposta istante per istante.
%    'off'        : nessun cap energetico, resta solo N >= Nstab
%                   (stabilita' di coda).
%
%  A parita' di seed le tre modalita' condividono la STESSA realizzazione
%  di lambda(t), quindi ogni differenza osservata su N_demand e'
%  attribuibile unicamente al vincolo.
%
%  PERCHE' E' UNO SCRIPT A SE'
%  Questo e' uno studio di puro Layer 1: gira in pochi secondi e non ha
%  bisogno del MIQP. Tenerlo dentro il driver avrebbe significato
%  rieseguire ore di simulazione per rifare un'analisi che ne richiede
%  cinque. Serve solo scenario_data.mat.
%
%  Prerequisito: scenario_data.mat presente (lo genera il driver, oppure
%  generate_scenario_data_multishell direttamente).
%% ================================================================

clear; clc;

[~, here_dir] = fileparts(pwd);
if ~strcmp(here_dir, 'VS')
    error(['Eseguire da NOPILOT/VS (cwd attuale: %s).\n' ...
           'Altrove MATLAB risolverebbe copie piu'' vecchie degli stessi file.'], pwd);
end
if ~isfile('scenario_data.mat')
    error(['scenario_data.mat assente: eseguire prima ' ...
           'NEWE0_MPC_Block2_reduced_visibility (o il generatore di scenario).']);
end

%% --- Configurazione: la stessa del driver -----------------------
% Per non reintrodurre la divergenza fra due punti di configurazione che
% e' stata appena eliminata, i parametri si leggono da layer1_output.mat,
% salvato dal driver con cio' che ha EFFETTIVAMENTE usato. I default qui
% sotto sono solo un ripiego, ed e' segnalato quando vengono usati.
if isfile('layer1_output.mat')
    src = load('layer1_output.mat', 'cfg_L1', 'alpha_L1', 'T_total');
    cfg_L1   = src.cfg_L1;
    alpha_L1 = src.alpha_L1;
    T_total  = src.T_total;
    fprintf(['Configurazione letta da layer1_output.mat ' ...
             '(coerente con l''ultima simulazione).\n']);
else
    warning(['layer1_output.mat assente: uso i default. Potrebbero non ' ...
             'coincidere con quelli del driver - eseguire prima il driver ' ...
             'per un confronto pienamente coerente.']);
    T_sim    = 1440;
    Hp       = 30;
    T_total  = T_sim + Hp;
    alpha_L1 = 0.5;
    cfg_L1   = struct( ...
        'seed',      42, ...
        'l1_energy', 'lambda_bar', ...
        'phases',    [ 0,  6,  500; ...
                       6, 12, 1100; ...
                      12, 18, 1550; ...
                      18, 24,  800]);
end

dt_step    = 60;
p_base_val = 2.95;
p_standby  = 1.333;
n_max_s    = 5;

%% --- Parametri di Layer 1 --------------------------------------
L1 = layer1_params(dt_step, p_base_val, p_standby, n_max_s);

%% --- Le tre modalita' ------------------------------------------
fprintf('\n########## ABLATION DEL VINCOLO ENERGETICO DI LAYER 1 ##########\n');

modes  = {'lambda_bar', 'lambda_t', 'off'};
N_abl  = zeros(numel(modes), T_total);
logs   = cell(1, numel(modes));

for m = 1:numel(modes)
    cfg_m           = cfg_L1;
    cfg_m.l1_energy = modes{m};
    cfg_m.verbose   = false;

    [N_abl(m,:), lambda_t, logs{m}] = layer1_demand_series( ...
        T_total, dt_step, alpha_L1, L1, cfg_m);

    fprintf('  %-11s : N in [%2d, %2d] media %5.2f | cap attivo %4d slot | infeasible %4d slot\n', ...
        modes{m}, min(N_abl(m,:)), max(N_abl(m,:)), mean(N_abl(m,:)), ...
        logs{m}.n_cap_active, logs{m}.n_infeasible);
end

%% --- Esito ------------------------------------------------------
n_diff = sum(N_abl(1,:) ~= N_abl(3,:));
fprintf('\n  Slot in cui ''lambda_bar'' e ''off'' danno N_demand diverso: %d su %d\n', ...
    n_diff, T_total);

if n_diff == 0
    fprintf(['  => Nel regime operativo dello scenario il vincolo energetico di\n' ...
             '     Layer 1 NON e'' attivo: il tradeoff profitto/energia e'' portato\n' ...
             '     interamente dall''obiettivo alpha*Profit_norm-(1-alpha)*Power_norm.\n' ...
             '     Il vincolo resta un bound di sanita'', non la leva che decide.\n']);
else
    fprintf('  => Il vincolo morde in %d slot: vedi logs{m}.cap_active per le fasce.\n', n_diff);
end

n_diff_bar_t = sum(N_abl(1,:) ~= N_abl(2,:));
fprintf(['  Slot in cui ''lambda_bar'' e ''lambda_t'' differiscono: %d su %d\n' ...
         '     (se 0, la scelta fra cap medio e cap istantaneo e'' di principio,\n' ...
         '      non di risultato, e va argomentata come tale.)\n'], ...
         n_diff_bar_t, T_total);

%% --- Figura -----------------------------------------------------
t_axe = 1:T_total;

figure('Name','Ablation vincolo energetico Layer 1','Color','w', ...
       'NumberTitle','off','Position',[120 120 1000 600]);

subplot(2,1,1);
plot(t_axe, logs{1}.lambda_nom, 'k-', 'LineWidth', 1.8); hold on;
plot(t_axe, lambda_t, 'Color', [0.6 0.6 0.6], 'LineWidth', 0.5);
yline(max(L1.LambdaVET), 'r--', 'max LambdaVET', 'LineWidth', 1.2);
yline(min(L1.LambdaVET), 'r--', 'min LambdaVET', 'LineWidth', 1.2);
grid on; ylabel('\Lambda [tasks/s]');
legend('livello nominale', 'realizzazione Poisson', 'Location','best');
title('Domanda di traffico e range di normalizzazione di Layer 1');

subplot(2,1,2);
stairs(t_axe, N_abl(1,:), 'b-',  'LineWidth', 2); hold on;
stairs(t_axe, N_abl(2,:), 'g--', 'LineWidth', 1.4);
stairs(t_axe, N_abl(3,:), 'r:',  'LineWidth', 1.4);
plot(t_axe, logs{1}.N_cap, 'k-.', 'LineWidth', 1.2);
grid on; xlabel('timeslot [min]'); ylabel('# VM');
legend('N_{demand} (lambda\_bar)', 'N_{demand} (lambda\_t)', ...
       'N_{demand} (off)', 'cap energetico', 'Location','best');
title(sprintf('Sizing sotto le tre modalita'' (differenze bar-vs-off: %d slot)', n_diff));

exportgraphics(gcf, 'fig_layer1_ablation.png', 'Resolution', 200);

save('layer1_ablation_results.mat', 'modes', 'N_abl', 'logs', 'n_diff', ...
     'n_diff_bar_t', 'lambda_t', 'cfg_L1', 'alpha_L1');

fprintf('\nSalvati: layer1_ablation_results.mat, fig_layer1_ablation.png\n');
