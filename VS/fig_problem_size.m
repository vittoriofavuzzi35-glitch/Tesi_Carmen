function fig_problem_size(sweepfile)
%% FIG_PROBLEM_SIZE -- F1: dimensione del problema (n_bin/n_int/n_con) vs Hp
if nargin < 1 || isempty(sweepfile), sweepfile = fullfile('results','sweep_incremental.mat'); end
d = load(sweepfile, 'R'); R = d.R;

idx = find(strcmp({R.axis}, 'Hp') & [R.TimeLimit] == 60);
[~, ord] = sort([R(idx).level]);
idx = idx(ord);

hp = [R(idx).level];
n_bin = arrayfun(@(k) R(k).kpi.n_bin_p50, idx);
n_int = 2*arrayfun(@(k) R(k).kpi.S_t_mean, idx) .* hp;   % n,r interi: 2*S_t*Hp attesi
n_con = arrayfun(@(k) R(k).kpi.n_con_p50, idx);
S_t   = arrayfun(@(k) R(k).kpi.S_t_mean, idx);

figure('Name','F1 - Dimensione del problema vs Hp','Color','w','Position',[100 100 800 480]);
semilogy(hp, n_bin, 'o-', 'LineWidth', 1.6, 'DisplayName','# binari z (mediana)'); hold on;
semilogy(hp, n_con, 's-', 'LineWidth', 1.6, 'DisplayName','# vincoli (mediana)');
xlabel('H_p [slot]'); ylabel('Dimensione (scala log)');
title(sprintf('Dimensione del MIQP vs orizzonte H_p  (S_t medio \\approx %.1f)', mean(S_t)));
legend('Location','northwest'); grid on;

apply_thesis_style(gcf);
exportgraphics(gcf, 'fig_problem_size.png', 'Resolution', 300);
fprintf('[fig_problem_size] salvato fig_problem_size.png (%d punti Hp).\n', numel(idx));
end
