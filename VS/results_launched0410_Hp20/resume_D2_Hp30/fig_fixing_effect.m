function fig_fixing_effect(d1file)
%% FIG_FIXING_EFFECT -- F10: effetto del fixing dei binari z (gate D1)
%  Tre pannelli separati (nodecount, solvertime, correttezza): unita' di
%  misura diverse (conteggio vs secondi) non vanno mai sulla stessa
%  scala di un bar chart raggruppato, nemmeno in log.
if nargin < 1 || isempty(d1file), d1file = fullfile('results','opt_gap_D1.mat'); end
d = load(d1file, 'D1'); D1 = d.D1;

figure('Name','F10 - Effetto del fixing z (gate D1)','Color','w','Position',[100 100 1200 400]);

subplot(1,3,1);
bar(categorical({'con fixing','senza fixing'}), [D1.nodecount_fix_p50, D1.nodecount_nofix_p50]);
ylabel('nodecount (mediana, B&B)');
title(sprintf('Nodi esplorati (speedup %.2fx)', D1.speedup_nodecount));
grid on;

subplot(1,3,2);
bar(categorical({'con fixing','senza fixing'}), [D1.solvertime_fix_p50, D1.solvertime_nofix_p50]);
ylabel('solvertime (mediana) [s]');
title(sprintf('Tempo di soluzione (speedup %.2fx)', D1.speedup_solvertime));
grid on;

subplot(1,3,3);
plot(abs(D1.delta_obj_series), 'k.-');
yline(1e-6, 'r--', '1e-6 (soglia gate)');
xlabel('slot (regime)'); ylabel('|\Delta objval|  (no-fix - fix)');
title(sprintf('Correttezza: max|\\Delta|=%.2e -> %s', ...
    D1.max_abs_delta_obj, ternary(D1.gate_pass, 'PASS', 'FAIL')));
set(gca, 'YScale', 'log');
grid on;

sgtitle(sprintf('n_{bin} dichiarati identici (fix=%.0f, no-fix=%.0f): riduzione via bound, non via rimozione variabile', ...
    D1.n_bin_fix_p50, D1.n_bin_nofix_p50), 'FontSize', 10);

apply_thesis_style(gcf);
exportgraphics(gcf, 'fig_fixing_effect.png', 'Resolution', 300);
fprintf('[fig_fixing_effect] salvato fig_fixing_effect.png (gate %s, speedup nodecount %.2fx / solvertime %.2fx).\n', ...
    ternary(D1.gate_pass, 'PASS', 'FAIL'), D1.speedup_nodecount, D1.speedup_solvertime);
end

function s = ternary(cond, a, b)
if cond, s = a; else, s = b; end
end
