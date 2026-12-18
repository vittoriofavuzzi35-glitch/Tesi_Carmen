clear; clc; close all;

%% ================================================================
%  LAYER 1 - ENERGY/PROFIT TRADEOFF - ARCHITETTURA MULTI-VM
% ------------------------------------------------------------------
%  MODIFICHE rispetto alla versione monolitica (satellite = server):
%
%   1) Variabile di decisione: N -> N_VM (VM totali attive nella
%      costellazione, non più "satelliti attivi"). Ogni satellite
%      puo' ospitare fino a n_max VM, ciascuna delle quali e' una
%      coda M/G/r_vm identica per struttura al "server" del Layer 1
%      originale (stesso ruolo, r_vm core PER VM anziche' per
%      satellite).
%
%   2) P_base (housekeeping/ADCS/EPS) e' pagato INCONDIZIONATAMENTE
%      da tutti gli S_pool satelliti del pool, indipendentemente da
%      N_VM (il bus non si spegne a grana fine). Non e' quindi piu'
%      moltiplicato per la variabile di decisione: diventa un offset
%      additivo COSTANTE (S_pool*P_base), escluso dalla leva di
%      ottimizzazione (non sposta l'argmax; la normalizzazione
%      globale lo cancella comunque algebricamente). Viene pero'
%      tenuto separato per il reporting realistico del budget di
%      potenza totale.
%
%   3) Vincolo di energy-neutrality: da "per satellite" (valido solo
%      quando satellite=server, rapporto 1:1) ad AGGREGATO su tutto
%      il pool, perche' Layer 1 non ha visibilita' su come Layer 2
%      distribuira' le N_VM VM sui singoli satelliti:
%         S_pool*P_avg >= S_pool*P_base + N_VM*P_idle + Power_dynamic
%      Nota sulla direzione: essendo N_VM ora legato solo a P_idle
%      (non piu' a P_base+P_idle), il vincolo energetico diventa un
%      UPPER bound su N_VM (troppe VM idle esauriscono il budget di
%      harvesting residuo), mentre la stabilita' di coda resta un
%      lower bound separato. E' l'opposto della logica originale, in
%      cui aumentare N abbassava rho E il costo per satellite era
%      comunque incrementale.
%
%   4) Cap superiore: E (satelliti attivi) -> n_max*S_pool (VM totali
%      disponibili nel pool).
%
%   5) kappa1: da costo di leasing "per satellite" a costo di leasing
%      "per VM" (il valore numerico ereditato andrebbe ricalibrato,
%      vedi commento sotto).
%
%   6) Closed form: dP_system/dN_VM = P_idle (non piu' P_base+P_idle),
%      perche' P_base e' ora un offset costante che si cancella nella
%      derivata.
%
%   NOTA: la potenza dinamica aggregata
%      Power_dynamic = Lambda*tau_p*k_p*f_core^3
%   resta INVARIATA in forma: dipende solo dal carico totale Lambda,
%   non da N (ne' prima da r_core ne' ora da r_vm, che si cancellano
%   algebricamente in rho*N*P_dyn). Nessuna modifica necessaria qui.
% ================================================================

%% === PARAMETERS ===
%  I parametri e la normalizzazione globale sono ora prodotti da
%  layer1_params.m, condiviso con il workflow gerarchico (Section 3 di
%  NEWE0_MPC_Block2_reduced_visibility.m). Cosi' l'analisi parametrica
%  di questo script e il raccordo con il Layer 2 non possono divergere:
%  un solo modello, un solo insieme di costanti.
%
%  Rispetto alla versione precedente di questo file cambiano tre cose,
%  tutte correzioni di disallineamento con lo scenario / il Block 2:
%
%   a) S_pool e S_vis sono ora GRANDEZZE DISTINTE. Il vecchio S_pool=20
%      hardcoded era in realta' un riferimento ai satelliti VISIBILI (e
%      come tale sopravvive in S_vis_max, misurato sullo scenario: il
%      cap sul numero di VM usa il massimo, non la media, perche' e' un
%      soffitto fisico "mai superabile", non un vincolo di capacita' -
%      quello lo gestisce lo slack del Block 2). Il budget di
%      energy-neutrality va invece scritto sull'intero pool:
%      ogni satellite raccoglie e paga P_base il 100% del tempo, ma
%      ospita VM solo mentre e' visibile -- accumula in batteria e
%      spende quando entra in visibilita'.
%
%   b) P_avg non e' piu' P_harvesting*p_harvesting (due numeri assunti)
%      ma la media del profilo di harvesting reale dello scenario, che
%      incorpora H_max_val e il duty cycle da eclipseStatus.
%
%   c) P_base e P_idle sono derivati dai parametri del Block 2
%      (p_base_val, p_standby in Wh/slot), che diventa la sorgente di
%      verita' unica per la fisica dei consumi.
%
%  Il motore di ottimizzazione e' in layer1_sizing.m: matematica
%  invariata (Allen-Cunneen, P_ok, utility normalizzata, closed form).

% Parametri del Block 2 che il Layer 1 rispecchia (vedi Section 1 di
% NEWE0_MPC_Block2_reduced_visibility.m).
dt_step    = 60;      % [s]
p_base_val = 2.95;    % [Wh/slot] housekeeping per satellite
p_standby  = 1.333;   % [Wh/slot] consumo statico di una VM
n_max_s    = 5;       % [#] VM massime per satellite

L1 = layer1_params(dt_step, p_base_val, p_standby, n_max_s);

% --- Alias locali: il codice di analisi e plotting piu' sotto e' rimasto
%     invariato e continua a riferirsi a questi nomi.
S_pool   = L1.S_pool;
S_vis_max  = L1.S_vis_max;
S_vis_mean = L1.S_vis_mean;
n_max    = L1.n_max;
N_VM_cap = L1.N_VM_cap;

r_vm     = L1.r_vm;
f_core   = L1.f_core;
tau_p    = L1.tau_p;
sigma_p  = L1.sigma_p;

kappa0   = L1.kappa0;
kappa1   = L1.kappa1;
p_task   = L1.p_task;

P_base   = L1.P_base;
P_idle   = L1.P_idle;
P_avg    = L1.P_avg;
k_p      = L1.k_p;

Dbudget_satcom = L1.Dqueue;
LambdaVET      = L1.LambdaVET;

P_min_global = L1.P_min_global;
P_max_global = L1.P_max_global;
E_min_global = L1.E_min_global;
E_max_global = L1.E_max_global;

% Grandezze di coda usate dagli overlay analitici piu' sotto
Cs2  = (sigma_p / tau_p)^2;
expo = sqrt(2*(r_vm+1)) - 1;

% === OPTIMIZATION PARAMETERS ===
AlphaVET  = [0,0.2,0.4,0.6,0.8,1];
alpha_ref = 0.5;

%% === SIMULATION ===
N_opt_matrix          = NaN(length(AlphaVET), length(LambdaVET));
Profit_opt_matrix     = NaN(length(AlphaVET), length(LambdaVET));
Power_var_opt_matrix  = NaN(length(AlphaVET), length(LambdaVET));
Power_total_opt_matrix= NaN(length(AlphaVET), length(LambdaVET));
Utility_opt_matrix    = NaN(length(AlphaVET), length(LambdaVET));
N_approx_matrix       = NaN(length(AlphaVET), length(LambdaVET));
Profit_cf_matrix      = NaN(length(AlphaVET), length(LambdaVET));
Power_var_cf_matrix   = NaN(length(AlphaVET), length(LambdaVET));
Power_total_cf_matrix = NaN(length(AlphaVET), length(LambdaVET));

[~, idx_alpha_ref] = min(abs(AlphaVET - alpha_ref));

for a = 1:length(AlphaVET)
    alpha = AlphaVET(a);

    for i = 1:length(LambdaVET)
        Lambda = LambdaVET(i);

        % Analisi parametrica: il cap energetico e' valutato sul Lambda
        % corrente dello sweep, come nella versione originale. (Nel
        % workflow temporale e' invece valutato una volta su lambda_bar:
        % vedi layer1_demand_series.m.)
        N_cap = layer1_energy_cap(Lambda, L1);

        res = layer1_sizing(Lambda, alpha, L1, N_cap);

        N_opt_matrix(a, i)           = res.N_opt;
        Profit_opt_matrix(a, i)      = res.Profit_opt;
        Power_var_opt_matrix(a, i)   = res.Power_var_opt;
        Power_total_opt_matrix(a, i) = res.Power_total_opt;
        Utility_opt_matrix(a, i)     = res.Utility_max;
        N_approx_matrix(a, i)        = res.N_approx;
        Profit_cf_matrix(a,i)        = res.Profit_cf;
        Power_var_cf_matrix(a,i)     = res.Power_var_cf;
        Power_total_cf_matrix(a,i)   = res.Power_total_cf;
    end
end
N_star_ref   = N_opt_matrix(idx_alpha_ref, :);
N_approx_ref = N_approx_matrix(idx_alpha_ref, :);

Profit_Loss_CF = Profit_opt_matrix - Profit_cf_matrix;
% Il delta e' identico usando var o total (il termine costante si cancella
% nella differenza); si usa 'total' per coerenza con la grandezza fisica reale.
Power_Loss_CF  = Power_total_opt_matrix - Power_total_cf_matrix;

%% === ANALISI COSTO MARGINALE E PERCENTUALI ===
[~, idx_ref] = max(AlphaVET); % Riferimento: scenario Maximum Profit (alpha = 1)

% Due metriche distinte (matematicamente diverse, entrambe legittime):
%  - "ctrl"  : risparmio % sulla sola leva controllabile (N_VM*P_idle+dinamica)
%  - "total" : risparmio % sul budget di potenza REALE (overhead P_base incluso)
Energy_Saving_Pct_ctrl  = zeros(length(AlphaVET), length(LambdaVET));
Energy_Saving_Pct_total = zeros(length(AlphaVET), length(LambdaVET));
Profit_Loss_Pct         = zeros(length(AlphaVET), length(LambdaVET));

for a = 1:length(AlphaVET)
    if a == idx_ref, continue; end

    P_ref    = Profit_opt_matrix(idx_ref, :);
    Evar_ref = Power_var_opt_matrix(idx_ref, :);
    Etot_ref = Power_total_opt_matrix(idx_ref, :);

    P_curr    = Profit_opt_matrix(a, :);
    Evar_curr = Power_var_opt_matrix(a, :);
    Etot_curr = Power_total_opt_matrix(a, :);

    Energy_Saving_Pct_ctrl(a, :)  = max(0, (Evar_ref - Evar_curr) ./ Evar_ref * 100);
    Energy_Saving_Pct_total(a, :) = max(0, (Etot_ref - Etot_curr) ./ Etot_ref * 100);
    Profit_Loss_Pct(a, :)         = max(0, (P_ref - P_curr) ./ (abs(P_ref) + eps) * 100);
end

%% === PLOTTING ===
colori = {'b', 'g', 'r', 'm', 'y', 'black'};

% 1. Optimal Number of VM vs Lambda
figure('Name', 'Optimal VM (N_{VM}^*)');
hold on; grid on;
for a = 1:length(AlphaVET)
    plot(LambdaVET, N_opt_matrix(a, :), 'LineWidth', 2, 'Color', colori{mod(a-1,length(colori))+1});
end
xlabel('\Lambda [tasks/s]', 'FontSize', 14);
ylabel('N_{VM}^* [# VM Attive]', 'FontSize', 14);
legend(arrayfun(@(x) sprintf('\\alpha = %.1f', x), AlphaVET, 'UniformOutput', false), 'Location', 'NorthWest', 'FontSize', 12);
title('Tradeoff N_{VM}^* in base ad \alpha', 'FontSize', 14);
ylim([1 N_VM_cap]);
exportgraphics(gcf, 'fig_N_opt_vs_lambda.png', 'Resolution', 300);

%% Closed form vs Exaustive search
figure('Name','Closed-form validation (alpha = 0.5)');
hold on; grid on;

plot(LambdaVET, N_star_ref, 'b-', 'LineWidth', 2);
plot(LambdaVET, N_approx_ref, 'r--', 'LineWidth', 2);

xlabel('\Lambda [tasks/s]');
ylabel('N_{VM}^*');
legend('Optimal (exhaustive search)', 'Closed-form approximation');
title('Validation of closed-form solution for \alpha = 0.5');
exportgraphics(gcf, 'fig_closed_form_validation_alpha0.5.png', 'Resolution', 300);

%% Closed-form validation for all alpha
for a = 1:length(AlphaVET)

    figure('Color','w');
    hold on; grid on;

    plot(LambdaVET, N_opt_matrix(a,:), 'b-', 'LineWidth', 2);
    plot(LambdaVET, N_approx_matrix(a,:), 'r--', 'LineWidth', 2);

    xlabel('\Lambda [tasks/s]');
    ylabel('N_{VM}^*');
    title(sprintf('\\alpha = %.1f', AlphaVET(a)));

    ylim([1 N_VM_cap]);
    xlim([200 1600]);

    legend('Exhaustive', 'Closed-form', 'Location', 'best');

    exportgraphics(gcf, sprintf('closed_form_alpha_%.1f.png', AlphaVET(a)), 'Resolution', 300);

end

%% loss profitto closed form vs exaustive search
figure;
hold on; grid on;

for a = 1:length(AlphaVET)
    plot(LambdaVET, Profit_Loss_CF(a,:) * 3600*24*30/1000, 'LineWidth', 2);
end

xlabel('\Lambda');
ylabel('Profit Deviation [k€/month]');
title('Profit Deviation: Exhaustive vs Closed-form');

legend(arrayfun(@(x) sprintf('\\alpha=%.1f',x),AlphaVET,'UniformOutput',false));
exportgraphics(gcf, 'fig_profit_deviation_cf.png', 'Resolution', 300);

%% loss power closed form vs exaustive search
figure;
hold on; grid on;

for a = 1:length(AlphaVET)
    plot(LambdaVET, Power_Loss_CF(a,:), 'LineWidth', 2);
end

xlabel('\Lambda');
ylabel('Power Deviation [W]');
title('Power Deviation: Exhaustive vs Closed-form (totale, overhead incluso)');

legend(arrayfun(@(x) sprintf('\\alpha=%.1f',x),AlphaVET,'UniformOutput',false));
exportgraphics(gcf, 'fig_power_deviation_cf.png', 'Resolution', 300);

%% 2. Profitto Netto Mensile vs Lambda
figure('Name', 'Monthly Profit');
hold on; grid on;
for a = 1:length(AlphaVET)
    plot(LambdaVET, Profit_opt_matrix(a, :) * 3600*24*30/1000, 'LineWidth', 2, 'Color', colori{mod(a-1,length(colori))+1});
end
xlabel('\Lambda [tasks/s]', 'FontSize', 14);
ylabel('Profitto Netto \Pi [k€/mese]', 'FontSize', 14);
legend(arrayfun(@(x) sprintf('\\alpha = %.1f', x), AlphaVET, 'UniformOutput', false), 'Location', 'NorthWest', 'FontSize', 12);
exportgraphics(gcf, 'fig_monthly_profit.png', 'Resolution', 300);

figure('Name', 'Monthly Profit semilogy');
for a = 1:length(AlphaVET)
    MonthlyProfit = Profit_opt_matrix(a, :) * 3600*24*30/1000;
    semilogy(LambdaVET, MonthlyProfit, 'LineWidth', 2, 'Color', colori{mod(a-1,length(colori))+1});
    hold on; grid on;
end
xlabel('\Lambda [tasks/s]', 'FontSize', 14);
ylabel('Profitto Netto \Pi [k€/mese]', 'FontSize', 14);
legend(arrayfun(@(x) sprintf('\\alpha = %.1f', x), AlphaVET, 'UniformOutput', false), 'Location', 'SouthEast', 'FontSize', 12);
title('Profitto Netto (Scala Logaritmica)', 'FontSize', 14);
exportgraphics(gcf, 'fig_monthly_profit_semilogy.png', 'Resolution', 300);

%% 3. Consumo Energetico vs Lambda (totale, overhead incluso: grandezza fisica reale)
figure('Name', 'Total Power Consumption');
hold on; grid on;
for a = 1:length(AlphaVET)
    plot(LambdaVET, Power_total_opt_matrix(a, :), 'LineWidth', 2, 'Color', colori{mod(a-1,length(colori))+1});
end
xlabel('\Lambda [tasks/s]', 'FontSize', 14);
ylabel('Potenza Totale [W] (incl. overhead piattaforma)', 'FontSize', 14);
legend(arrayfun(@(x) sprintf('\\alpha = %.1f', x), AlphaVET, 'UniformOutput', false), 'Location', 'NorthWest', 'FontSize', 12);
title('Consumo Energetico Totale (S_{pool}\cdotP_{base} + N_{VM}\cdotP_{idle} + dinamica)', 'FontSize', 12);
exportgraphics(gcf, 'fig_total_power_consumption.png', 'Resolution', 300);

%% 3bis. Decomposizione: parte controllabile vs overhead fisso (alpha di riferimento)
figure('Name', 'Power breakdown (controllable vs fixed overhead)');
hold on; grid on;
plot(LambdaVET, Power_var_opt_matrix(idx_alpha_ref, :), 'b-', 'LineWidth', 2, 'DisplayName', 'Parte controllabile (N_{VM}\cdotP_{idle}+dinamica)');
yline(S_pool*P_base, 'r--', 'LineWidth', 2, 'DisplayName', sprintf('Overhead fisso S_{pool}\\cdotP_{base} = %.0f W', S_pool*P_base));
xlabel('\Lambda [tasks/s]', 'FontSize', 14);
ylabel('Potenza [W]', 'FontSize', 14);
title(sprintf('Scomposizione del budget di potenza (\\alpha = %.1f)', AlphaVET(idx_alpha_ref)), 'FontSize', 14);
legend('Location','best');
exportgraphics(gcf, 'fig_power_breakdown.png', 'Resolution', 300);

%% 4. Profit Loss vs Lambda
[~, idx_max_alpha] = max(AlphaVET);
Profit_Benchmark = Profit_opt_matrix(idx_max_alpha, :);
figure('Name', 'Profit Loss for Sustainability');
hold on; grid on;
for a = 1:length(AlphaVET)
    Profit_Loss = (Profit_Benchmark - Profit_opt_matrix(a, :)) * 3600*24*30/1000;
    plot(LambdaVET, Profit_Loss, 'LineWidth', 2, 'Color', colori{mod(a-1,length(colori))+1});
end
xlabel('\Lambda [tasks/s]', 'FontSize', 14);
ylabel('Perdita di Profitto [k€/mese]', 'FontSize', 14);
title('Costo Opportunità della scelta Energy-Aware', 'FontSize', 14);
legend(arrayfun(@(x) sprintf('\\alpha = %.1f', x), AlphaVET, 'UniformOutput', false));
exportgraphics(gcf, 'fig_profit_loss_sustainability.png', 'Resolution', 300);

%% === HEATMAP ===

Energy_Saving_Pct_ctrl(idx_ref,:)  = NaN;
Energy_Saving_Pct_total(idx_ref,:) = NaN;
Profit_Loss_Pct(idx_ref,:)         = NaN;

%% 1a. ENERGY SAVING HEATMAP - parte controllabile
figure('Name','Energy Saving Percentage (controllable only)', 'Color','w');
imagesc(LambdaVET, AlphaVET, Energy_Saving_Pct_ctrl);
set(gca,'YDir','normal');
xlabel('\Lambda [tasks/s]', 'FontSize',12);
ylabel('\alpha', 'FontSize',12);
title('Energy Saving % (solo leva controllabile: N_{VM}\cdotP_{idle}+dinamica)', 'FontSize',13);
cb = colorbar;
cb.Label.String = 'Energy Saving [%]';
colormap turbo;
exportgraphics(gcf, 'fig_heatmap_energy_saving_ctrl.png', 'Resolution', 300);

%% 1b. ENERGY SAVING HEATMAP - budget totale (overhead incluso)
figure('Name','Energy Saving Percentage (total, overhead included)', 'Color','w');
imagesc(LambdaVET, AlphaVET, Energy_Saving_Pct_total);
set(gca,'YDir','normal');
xlabel('\Lambda [tasks/s]', 'FontSize',12);
ylabel('\alpha', 'FontSize',12);
title('Energy Saving % (budget totale, overhead P_{base} incluso)', 'FontSize',13);
cb = colorbar;
cb.Label.String = 'Energy Saving [%]';
colormap turbo;
exportgraphics(gcf, 'fig_heatmap_energy_saving_total.png', 'Resolution', 300);

%% 2. PROFIT LOSS HEATMAP
figure('Name','Profit Loss Percentage', 'Color','w');
imagesc(LambdaVET, AlphaVET, Profit_Loss_Pct);
clim([0 50])
set(gca,'YDir','normal');
xlabel('\Lambda [tasks/s]', 'FontSize',12);
ylabel('\alpha', 'FontSize',12);
title('Profit Loss Percentage', 'FontSize',14);
cb = colorbar;
cb.Label.String = 'Profit Loss [%]';
colormap turbo;
exportgraphics(gcf, 'fig_heatmap_profit_loss.png', 'Resolution', 300);
