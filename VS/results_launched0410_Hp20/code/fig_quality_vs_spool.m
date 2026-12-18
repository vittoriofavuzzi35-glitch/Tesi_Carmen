function fig_quality_vs_spool(sweepfile)
%% FIG_QUALITY_VS_SPOOL -- trade-off costo/qualita' vs densita' costellazione
%  Analogo a fig_quality_vs_hp.m ma sull'asse S_pool. Il punto nominale
%  (S_pool=80) e' condiviso con l'asse Hp (key='Hp_30_TL60'): incluso
%  qui per dare i 3 punti del trend richiesti (40,60,80).
if nargin < 1 || isempty(sweepfile), sweepfile = fullfile('results','sweep_fase2_12h.mat'); end
d = load(sweepfile, 'R'); R = d.R;

spool_map = containers.Map({'S40','S60','NOMINAL'}, {40,60,80});
idx = [];
Sp  = [];
for i = 1:numel(R)
    if strcmp(R(i).axis,'Spool')
        idx(end+1) = i; Sp(end+1) = spool_map(R(i).level); %#ok<AGROW>
    elseif strcmp(R(i).axis,'Hp') && R(i).level == 30
        idx(end+1) = i; Sp(end+1) = 80; %#ok<AGROW>
    end
end
[Sp, ord] = sort(Sp); idx = idx(ord);

st_p95  = arrayfun(@(k) R(k).kpi.solvertime_p95, idx);
n_bin   = arrayfun(@(k) R(k).kpi.n_bin_p50, idx);
std_dod = arrayfun(@(k) R(k).kpi.std_dod_vis, idx);
jain    = arrayfun(@(k) R(k).kpi.jain_vis, idx);
S_t     = arrayfun(@(k) R(k).kpi.S_t_mean, idx);

figure('Name','Qualita'' vs densita'' costellazione (S\_pool)','Color','w','Position',[100 100 950 420]);

subplot(1,2,1);
yyaxis left
plot(Sp, n_bin, 'o-', 'LineWidth', 1.6); ylabel('n_{bin} mediana');
yyaxis right
plot(Sp, st_p95, 's-', 'LineWidth', 1.6); ylabel('solvertime p95 [s]');
xlabel('S_{pool} [# satelliti]');
title(sprintf('Dimensione/costo vs densita'' costellazione (S_t medio segue S_{pool})'));
grid on;

subplot(1,2,2);
yyaxis left
plot(Sp, std_dod, 'o-', 'LineWidth', 1.6); ylabel('std(DoD) vis-only');
yyaxis right
plot(Sp, jain, 's-', 'LineWidth', 1.6); ylabel('Jain fairness index');
xlabel('S_{pool} [# satelliti]');
title('Qualita'' vs densita'' costellazione');
grid on;

sgtitle(sprintf('S_t medio: %s (per S_{pool} = %s)', ...
    strjoin(compose('%.1f', S_t), ', '), strjoin(compose('%d', Sp), ', ')));

apply_thesis_style(gcf);
exportgraphics(gcf, 'fig_quality_vs_spool.png', 'Resolution', 300);
fprintf('[fig_quality_vs_spool] salvato fig_quality_vs_spool.png (%d punti S_pool).\n', numel(idx));
end
