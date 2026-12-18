function fig_time_vs_hp(sweepfile)
%% FIG_TIME_VS_HP -- F2 (boxplot solvertime vs Hp + censor_rate) e
%%                   F3 (barre impilate build vs solve time vs Hp)
if nargin < 1 || isempty(sweepfile), sweepfile = fullfile('results','sweep_incremental.mat'); end
d = load(sweepfile, 'R'); R = d.R;

idx = find(strcmp({R.axis}, 'Hp') & [R.TimeLimit] == 60);
[~, ord] = sort([R(idx).level]);
idx = idx(ord);
hp = [R(idx).level];

%% ---- F2: boxplot solvertime + censor_rate -------------------------
groups = []; values = [];
for k = 1:numel(idx)
    st = R(idx(k)).ts.solvertime;
    st = st(~isnan(st));
    values = [values, st]; %#ok<AGROW>
    groups = [groups, repmat(hp(k), 1, numel(st))]; %#ok<AGROW>
end
censor_rate = arrayfun(@(k) R(k).kpi.censor_rate, idx);

figure('Name','F2 - Tempo di soluzione vs Hp','Color','w','Position',[100 100 850 480]);
yyaxis left
boxchart(categorical(groups), values, 'MarkerStyle','none'); hold on;
% whisker a min/max (non 1.5*IQR): dichiarato esplicitamente in caption
ylabel('Tempo di soluzione per step [s]  (mediana / 25-75° perc. / min-max)');
yyaxis right
plot(1:numel(hp), 100*censor_rate, 'r^-', 'LineWidth', 1.5);
ylabel('Censor rate [%] (TimeLimit=60s raggiunto)');
xlabel('H_p [slot]');
title('Tempo di soluzione per step vs orizzonte H_p (boxplot: min/25°/mediana/75°/max)');
grid on;
apply_thesis_style(gcf);
exportgraphics(gcf, 'fig_time_vs_hp.png', 'Resolution', 300);

%% ---- F3: barre impilate build vs solve time -----------------------
buildtime = arrayfun(@(k) R(k).kpi.buildtime_p50, idx);
solvetime = arrayfun(@(k) R(k).kpi.solvertime_p50, idx);

figure('Name','F3 - Build vs solve time vs Hp','Color','w','Position',[100 620 800 420]);
bar(hp, [buildtime; solvetime]', 'stacked');
xlabel('H_p [slot]'); ylabel('Tempo mediano per step [s]');
legend('build (YALMIP: clear+ricostruzione modello)', 'solve (Gurobi, incl. overhead optimize())', ...
    'Location', 'northwest');
title('Decomposizione build vs solve del costo per-step');
grid on;
apply_thesis_style(gcf);
exportgraphics(gcf, 'fig_build_vs_solve.png', 'Resolution', 300);

fprintf('[fig_time_vs_hp] salvati fig_time_vs_hp.png e fig_build_vs_solve.png (%d punti Hp).\n', numel(idx));
end
