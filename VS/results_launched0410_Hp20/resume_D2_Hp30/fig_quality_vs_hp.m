function fig_quality_vs_hp(sweepfile)
%% FIG_QUALITY_VS_HP -- trade-off tempo di soluzione / qualita' vs Hp
%  Analogo a fig_mipgap_tradeoff.m ma sull'asse Hp: mostra il valore
%  dell'anticipazione (qualita' della soluzione, vis-only) a fronte del
%  suo costo computazionale. Il punto Hp=50 e' TRONCATO (wall_budget_s
%  superato, t_stop<T_sim): i suoi KPI di qualita' sono calcolati su una
%  finestra di regime piu' corta (~17 slot invece di ~210) e vanno letti
%  con piu' cautela -- marcato esplicitamente in figura.
if nargin < 1 || isempty(sweepfile), sweepfile = fullfile('results','sweep_incremental.mat'); end
d = load(sweepfile, 'R'); R = d.R;

idx = find(strcmp({R.axis}, 'Hp') & [R.TimeLimit] == 60);
[~, ord] = sort([R(idx).level]);
idx = idx(ord);
hp = [R(idx).level];

st_p95   = arrayfun(@(k) R(k).kpi.solvertime_p95, idx);
std_dod  = arrayfun(@(k) R(k).kpi.std_dod_vis, idx);
jain     = arrayfun(@(k) R(k).kpi.jain_vis, idx);
boot     = arrayfun(@(k) R(k).kpi.boot_count, idx);
trunc    = arrayfun(@(k) R(k).kpi.truncated, idx);

figure('Name','Qualita'' vs Hp: il valore dell''anticipazione','Color','w','Position',[100 100 950 420]);

subplot(1,2,1);
yyaxis left
semilogy(hp, st_p95, 'o-', 'LineWidth', 1.6); ylabel('solvertime p95 [s] (scala log)');
yyaxis right
plot(hp, std_dod, 's-', 'LineWidth', 1.6); ylabel('std(DoD) vis-only (piu'' basso = piu'' equo)');
xlabel('H_p [slot]');
title('Costo computazionale vs fairness energetica');
grid on; hold on;
for k = 1:numel(hp)
    if trunc(k)
        text(hp(k), std_dod(k), '  troncato*', 'FontSize', 8, 'Color', [0.7 0 0]);
    end
end

subplot(1,2,2);
yyaxis left
plot(hp, jain, 'o-', 'LineWidth', 1.6); ylabel('Jain fairness index');
yyaxis right
plot(hp, boot, 's-', 'LineWidth', 1.6); ylabel('# eventi di boot (regime)');
xlabel('H_p [slot]');
title('Equita'' e stabilita'' dell''allocazione vs H_p');
grid on;

sgtitle('* Hp=50: run troncata dal tetto di sicurezza (wall\_budget\_s), KPI su finestra di regime ridotta (~17 vs ~210 slot)');

apply_thesis_style(gcf);
exportgraphics(gcf, 'fig_quality_vs_hp.png', 'Resolution', 300);
fprintf('[fig_quality_vs_hp] salvato fig_quality_vs_hp.png (%d punti Hp, Hp=50 marcato come troncato).\n', numel(idx));
end
