function fig_quality_vs_lambda(sweepfile)
%% FIG_QUALITY_VS_LAMBDA -- trade-off costo/qualita' vs scaling del carico
%  Analogo a fig_quality_vs_hp.m ma sull'asse lambda_scale. Il punto
%  nominale (1.0x) e' condiviso con l'asse Hp (key='Hp_30_TL60').
if nargin < 1 || isempty(sweepfile), sweepfile = fullfile('results','sweep_fase2_12h.mat'); end
d = load(sweepfile, 'R'); R = d.R;

idx = []; lam = [];
for i = 1:numel(R)
    if strcmp(R(i).axis,'lambda')
        idx(end+1) = i; lam(end+1) = R(i).level; %#ok<AGROW>
    elseif strcmp(R(i).axis,'Hp') && R(i).level == 30
        idx(end+1) = i; lam(end+1) = 1.0; %#ok<AGROW>
    end
end
[lam, ord] = sort(lam); idx = idx(ord);

st_p95   = arrayfun(@(k) R(k).kpi.solvertime_p95, idx);
unmet    = arrayfun(@(k) R(k).kpi.unmet_tot, idx);
std_dod  = arrayfun(@(k) R(k).kpi.std_dod_vis, idx);
jain     = arrayfun(@(k) R(k).kpi.jain_vis, idx);

figure('Name','Qualita'' vs scaling del carico (lambda)','Color','w','Position',[100 100 950 420]);

subplot(1,2,1);
yyaxis left
plot(lam, st_p95, 'o-', 'LineWidth', 1.6); ylabel('solvertime p95 [s]');
yyaxis right
plot(lam, unmet, 's-', 'LineWidth', 1.6); ylabel('unmet totale [VM-slot]');
xlabel('scala \lambda (1.0 = profilo nominale)');
title('Costo computazionale e domanda insoddisfatta vs carico');
grid on;

subplot(1,2,2);
yyaxis left
plot(lam, std_dod, 'o-', 'LineWidth', 1.6); ylabel('std(DoD) vis-only');
yyaxis right
plot(lam, jain, 's-', 'LineWidth', 1.6); ylabel('Jain fairness index');
xlabel('scala \lambda (1.0 = profilo nominale)');
title('Fairness energetica vs carico');
grid on;

apply_thesis_style(gcf);
exportgraphics(gcf, 'fig_quality_vs_lambda.png', 'Resolution', 300);
fprintf('[fig_quality_vs_lambda] salvato fig_quality_vs_lambda.png (%d punti lambda).\n', numel(idx));
end
