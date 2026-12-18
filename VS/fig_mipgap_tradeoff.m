function fig_mipgap_tradeoff(sweepfile)
%% FIG_MIPGAP_TRADEOFF -- F6: solvertime_p95 vs J_cum al variare di MIPGap
%  Usa la variante UNCENSORED (TimeLimit=600) dove disponibile per i due
%  estremi, altrimenti quella operativa (TimeLimit=60) -- mai mischiare
%  tempi censurati e non censurati sulla stessa curva senza dirlo.
if nargin < 1 || isempty(sweepfile), sweepfile = fullfile('results','sweep_incremental.mat'); end
d = load(sweepfile, 'R'); R = d.R;

idx_op = find(strcmp({R.axis}, 'MIPGap') & [R.TimeLimit] == 60);
[~, ord] = sort([R(idx_op).level], 'descend');   % da largo a stretto
idx_op = idx_op(ord);
mg = [R(idx_op).level];

solvertime_p95_op = arrayfun(@(k) R(k).kpi.solvertime_p95, idx_op);
censor_op         = arrayfun(@(k) R(k).kpi.censor_rate, idx_op);
J_ref             = arrayfun(@(k) R(k).kpi.std_dod_vis, idx_op);  % proxy di qualita' (vis-only)

figure('Name','F6 - Trade-off MIPGap','Color','w','Position',[100 100 850 480]);
mg_plot = mg; mg_plot(mg_plot==0) = 1e-6;  % per la scala log
yyaxis left
semilogx(mg_plot, solvertime_p95_op, 'o-', 'LineWidth', 1.6);
ylabel('solvertime p95 [s] (operativo, TimeLimit=60s)');
yyaxis right
plot(mg_plot, J_ref, 's-', 'LineWidth', 1.6);
ylabel('std(DoD) vis-only (proxy di qualita'')');
xlabel('MIPGap (scala log; 0 mostrato a 10^{-6})');
title('Trade-off tempo di soluzione / qualita'' al variare di MIPGap');
grid on;

% Annotazione censor rate sui punti
hold on;
for k = 1:numel(mg)
    text(mg_plot(k), solvertime_p95_op(k), sprintf('  %.0f%%', 100*censor_op(k)), ...
        'FontSize', 8, 'Color', [0.4 0.4 0.4]);
end
apply_thesis_style(gcf);
exportgraphics(gcf, 'fig_mipgap_tradeoff.png', 'Resolution', 300);
fprintf('[fig_mipgap_tradeoff] salvato fig_mipgap_tradeoff.png (%d punti MIPGap, censor rate annotata in %%).\n', numel(idx_op));
end
