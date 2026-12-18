function fig_reduced_vs_full(d2file)
%% FIG_REDUCED_VS_FULL -- F11: ridotto vs completo (analogo Fig. 11 Petrosino)
%  Sei pannelli separati (mai unita' diverse nello stesso asse). Ogni
%  barra porta un'etichetta numerica esplicita: con valori che
%  differiscono di uno o due ordini di grandezza (es. n_bin 360 vs 2400),
%  un asse log puo' auto-scalarsi in un range che TAGLIA FUORI le barre
%  piu' piccole (bug scoperto dall'utente su una versione precedente di
%  questa figura) -- le etichette di testo garantiscono che i valori
%  restino leggibili indipendentemente da come l'asse si auto-scala.
if nargin < 1 || isempty(d2file), d2file = fullfile('results','opt_gap_D2.mat'); end
d = load(d2file, 'D2', 'cfg'); D2 = d.D2; cfg = d.cfg;

figure('Name','F11 - Ridotto vs Completo','Color','w','Position',[80 80 1500 750]);

%% ---- (1,1) Scomposizione del costo comune (yardstick fisso) --------
subplot(2,3,1);
comp_red  = [cfg.alpha*D2.jc_red.J_DoD,  cfg.beta*D2.jc_red.J_boot, ...
             cfg.gamma*D2.jc_red.J_energy, cfg.w_standby*D2.jc_red.J_standby];
comp_full = [cfg.alpha*D2.jc_full.J_DoD, cfg.beta*D2.jc_full.J_boot, ...
             cfg.gamma*D2.jc_full.J_energy, cfg.w_standby*D2.jc_full.J_standby];
bar(categorical({'ridotto','completo'}), [comp_red; comp_full], 'stacked');
legend({'\alphaJ_{DoD}','\betaJ_{boot}','\gammaJ_{energy}','w_{standby}J_{standby}'}, 'Location','eastoutside');
ylabel('Costo comune ricalcolato (yardstick su tutto S)');
title(sprintf('J_{tot}: ridotto=%.4f  completo=%.4f', D2.J_tot_red, D2.J_tot_full));
grid on;

%% ---- (1,2) Solvertime (log, con etichette esplicite) ----------------
subplot(2,3,2);
vals = [D2.kpi_red.solvertime_p50, D2.kpi_full.solvertime_p50; ...
        D2.kpi_red.solvertime_p95, D2.kpi_full.solvertime_p95]';  % righe=ridotto/completo, col=p50/p95
bh = bar(categorical({'ridotto','completo'}), vals);
set(gca,'YScale','log');
ylim([min(vals(:))*0.3, max(vals(:))*3]);   % margine esplicito: niente barre tagliate
legend({'p50','p95'}, 'Location','eastoutside');
ylabel('solvertime [s] (scala log)');
title(sprintf('Speedup p50 (completo/ridotto): %.1fx', D2.speedup_solvertime));
local_label_bars(bh, vals);
grid on;

%% ---- (1,3) Dimensione del problema: n_bin (log, con etichette) -------
subplot(2,3,3);
vals3 = [D2.kpi_red.n_bin_p50, D2.kpi_full.n_bin_p50];
bh3 = bar(categorical({'ridotto','completo'}), vals3);
set(gca,'YScale','log');
ylim([min(vals3)*0.3, max(vals3)*3]);
ylabel('n_{bin} mediana (scala log)');
title(sprintf('Dimensione del MIQP: ridotto=%.0f  completo=%.0f  (nodecount mediano: %.0f vs %.0f)', ...
    D2.kpi_red.n_bin_p50, D2.kpi_full.n_bin_p50, D2.kpi_red.nodecount_p50, D2.kpi_full.nodecount_p50));
local_label_bars(bh3, vals3);
grid on;

%% ---- (2,1) Censor rate ------------------------------------------
subplot(2,3,4);
vals4 = 100*[D2.kpi_red.censor_rate, D2.kpi_full.censor_rate];
bh4 = bar(categorical({'ridotto','completo'}), vals4);
ylim([0, max(max(vals4)*1.3, 1)]);
ylabel('Censor rate [%] (TimeLimit raggiunto)');
title('Frazione di slot troncati dal TimeLimit');
local_label_bars(bh4, vals4, '%.1f%%');
grid on;

%% ---- (2,2) Unmet ----------------------------------------------
subplot(2,3,5);
vals5 = [D2.unmet_red_tot, D2.unmet_full_tot];
bh5 = bar(categorical({'ridotto','completo'}), vals5);
ylim([0, max(max(vals5)*1.3, 1)]);
ylabel('Unmet totale [VM-slot]');
title('Domanda non servita (finestra di regime)');
local_label_bars(bh5, vals5);
grid on;

%% ---- (2,3) Waste (log, con etichette esplicite) ----------------------
subplot(2,3,6);
vals6 = [D2.waste_red_tot, D2.waste_full_tot];
bh6 = bar(categorical({'ridotto','completo'}), vals6);
set(gca,'YScale','log');
ylim([min(vals6)*0.3, max(vals6)*3]);
ylabel('Waste totale [Wh] (scala log)');
title(sprintf('Energia sprecata per saturazione: ridotto=%.0f Wh  completo=%.0f Wh  (%.0fx)', ...
    vals6(1), vals6(2), vals6(2)/max(vals6(1),1e-9)));
local_label_bars(bh6, vals6);
grid on;

sgtitle(sprintf('Ridotto (S_t\\approx%.0f) vs Completo (S=%d), H_p=%d, %s', ...
    D2.kpi_red.S_t_mean, D2.kpi_full.S_t_mean, cfg.Hp, ...
    ternary(D2.full_worse_than_reduced, ...
        sprintf('ATTENZIONE: completo peggiore del ridotto (censor=%.0f%%)', 100*D2.full_censor_rate), ...
        'completo <= ridotto, come atteso')), ...
    'FontSize', 10);

apply_thesis_style(gcf);
exportgraphics(gcf, 'fig_reduced_vs_full.png', 'Resolution', 300);
fprintf('[fig_reduced_vs_full] salvato fig_reduced_vs_full.png.\n');
end

function s = ternary(cond, a, b)
if cond, s = a; else, s = b; end
end

function local_label_bars(bh, vals, fmt)
% Scrive il valore numerico sopra (o dentro, su scala log) ogni barra,
% indipendentemente da come l'asse si auto-scala -- garantisce che i
% numeri restino leggibili anche quando una barra e' molto piu' piccola
% dell'altra (il bug che ha causato la versione precedente di questa figura).
if nargin < 3 || isempty(fmt), fmt = '%.2f'; end
if isvector(vals) && ~isrow(vals), vals = vals(:)'; end
if isscalar(bh)
    xt = bh.XEndPoints; yt = bh.YEndPoints;
    for i = 1:numel(xt)
        text(xt(i), yt(i), [' ' sprintf(fmt, vals(i))], ...
            'VerticalAlignment','bottom', 'HorizontalAlignment','center', 'FontSize', 9);
    end
else
    for s = 1:numel(bh)
        xt = bh(s).XEndPoints; yt = bh(s).YEndPoints;
        for i = 1:numel(xt)
            text(xt(i), yt(i), [' ' sprintf(fmt, vals(i,s))], ...
                'VerticalAlignment','bottom', 'HorizontalAlignment','center', 'FontSize', 8);
        end
    end
end
end
