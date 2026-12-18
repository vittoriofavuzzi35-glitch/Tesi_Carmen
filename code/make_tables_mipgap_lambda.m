function make_tables_mipgap_lambda(root)
%% ================================================================
%  MAKE_TABLES_MIPGAP_LAMBDA -- tabelle per la tesi degli sweep MIPGap
%  e lambda della campagna Hp=20 (results_launched0410_Hp20).
%
%  USO (cwd = code/):   make_tables_mipgap_lambda()
%
%  OUTPUT in <root>/tables/:
%    tab_mipgap.csv / tab_mipgap.tex
%    tab_lambda.csv / tab_lambda.tex     (.tex = tabular booktabs)
%
%  SCELTE:
%  - Costo computazionale in WORK UNITS Gurobi, non in secondi: i tempi
%    wall di questa campagna non sono confrontabili con lo sweep Hp
%    (stessa configurazione, stesse work units, tempo x2 per il carico
%    della macchina). Le work units sono deterministiche.
%  - Qualita' in valori assoluti dell'MPC. La riduzione vs Greedy e'
%    riportata solo nella tabella lambda (dove e' il punto), sapendo che
%    il Greedy a Hp=1 oscilla di ~±2 punti per ottimi multipli.
%  - Il punto lambda = 1.0x e' il nominale Hp_20_TL60 dello sweep Hp
%    (configurazione identica, non rieseguito).
% ================================================================
if nargin < 1 || isempty(root), root = '..'; end
outdir = fullfile(root, 'tables');
if ~isfolder(outdir), mkdir(outdir); end

%% ---- MIPGap -------------------------------------------------------
R = load(fullfile(root, 'sweep_MIPGap_index.mat'), 'R'); R = R.R;
[~, ord] = sortrows([[R.TimeLimit]', -[R.level]']); R = R(ord);   % TL60 prima, gap decrescente
ref = R([R.level] == 1e-3 & [R.TimeLimit] == 60);

% I punti TL=600 entrano in tabella solo se differiscono dai gemelli TL=60:
% senza censura il solver chiude prima del limite e le run sono identiche.
R600 = R([R.TimeLimit] == 600); R = R([R.TimeLimit] == 60);
for i = 1:numel(R600)
    twin = R([R.level] == R600(i).level);
    same = R600(i).sum.mpc.obj.J_total_mean == twin.sum.mpc.obj.J_total_mean && ...
           R600(i).sum.mpc.comp.work_p50 == twin.sum.mpc.comp.work_p50;
    if same
        fprintf('[make_tables] MIPGap=%g: TL=600 identico a TL=60 (censura %.1f%%), omesso.\n', ...
            R600(i).level, 100*twin.sum.mpc.comp.censor_rate);
    else
        R(end+1) = R600(i); %#ok<AGROW>
    end
end

T = table();
for i = 1:numel(R)
    m = R(i).sum.mpc;
    T = [T; table( ...
        local_gap_str(R(i).level), R(i).TimeLimit, ...
        m.ctrl.std_dod_vis, m.obj.J_total_mean, ...
        100*(m.obj.J_total_mean/ref.sum.mpc.obj.J_total_mean - 1), ...
        m.ops.boot_count, m.comp.work_p50, m.comp.work_p95, ...
        m.comp.nodecount_p50, 100*m.comp.censor_rate, ...
        'VariableNames', {'MIPGap','TL_s','std_DoD_vis','J_tot','dJ_pct', ...
                          'boot','work_p50','work_p95','nodi_p50','censura_pct'})]; %#ok<AGROW>
end
disp(T);
writetable(T, fullfile(outdir, 'tab_mipgap.csv'));

hdr = {'MIPGap','TL [s]','$\sigma_{\mathrm{DoD}}^{\mathrm{vis}}$','$J_{\mathrm{tot}}$', ...
       '$\Delta J$ [\%]','Boot','Work p50','Work p95','Nodi p50','Censura [\%]'};
fmt = {'%s','%d','%.4f','%.4f','%+.2f','%d','%.3f','%.3f','%d','%.1f'};
local_write_tex(fullfile(outdir, 'tab_mipgap.tex'), T, hdr, fmt);

%% ---- lambda -------------------------------------------------------
L = load(fullfile(root, 'sweep_lambda_index.mat'), 'R'); L = L.R;
H = load(fullfile(root, 'sweep_Hp_index_from0210.mat'), 'R'); H = H.R;
nom = H(strcmp({H.key}, 'Hp_20_TL60'));
pts = {L(1).sum, L(2).sum, nom.sum};
scales = [L(1).cfg.lambda_scale, L(2).cfg.lambda_scale, 1.0];
[scales, ord] = sort(scales); pts = pts(ord);

T2 = table();
for i = 1:numel(pts)
    S = pts{i}; m = S.mpc; g = S.greedy;
    T2 = [T2; table( ...
        scales(i), m.svc.demand_tot, m.svc.unmet_tot, ...
        m.ctrl.std_dod_vis, g.ctrl.std_dod_vis, ...
        100*(1 - m.ctrl.std_dod_vis/g.ctrl.std_dod_vis), ...
        m.ctrl.dod_max, m.ops.boot_count, m.ops.boot_count/m.svc.demand_tot, ...
        m.ops.underflow_Wh_tot, m.comp.work_p50, m.comp.work_p95, ...
        'VariableNames', {'lambda_scale','domanda_VMslot','unmet','std_DoD_vis_MPC', ...
                          'std_DoD_vis_Greedy','riduzione_pct','DoD_max','boot', ...
                          'boot_per_VM','underflow_Wh','work_p50','work_p95'})]; %#ok<AGROW>
end
disp(T2);
writetable(T2, fullfile(outdir, 'tab_lambda.csv'));

hdr2 = {'$\lambda/\lambda_{\mathrm{nom}}$','Domanda [VM$\cdot$slot]','Non servite', ...
        '$\sigma_{\mathrm{DoD}}^{\mathrm{vis}}$ MPC','$\sigma_{\mathrm{DoD}}^{\mathrm{vis}}$ Greedy', ...
        'Riduzione [\%]','DoD$_{\max}$','Boot','Boot/VM','$E<E_{\min}$ [Wh]','Work p50','Work p95'};
fmt2 = {'%.1f','%d','%d','%.4f','%.4f','%.1f','%.3f','%d','%.3f','%.0f','%.3f','%.3f'};
local_write_tex(fullfile(outdir, 'tab_lambda.tex'), T2, hdr2, fmt2);

fprintf('[make_tables] scritte in %s\n', outdir);
end


%% ==================================================================
function s = local_gap_str(g)
if g == 0, s = "0"; else, s = string(sprintf('10^{%d}', round(log10(g)))); end
end

function local_write_tex(fname, T, hdr, fmt)
fid = fopen(fname, 'w'); c = onCleanup(@() fclose(fid));
nc = width(T);
fprintf(fid, '\\begin{tabular}{%s}\n\\toprule\n', repmat('c', 1, nc));
fprintf(fid, '%s \\\\\n\\midrule\n', strjoin(hdr, ' & '));
for i = 1:height(T)
    cells = cell(1, nc);
    for j = 1:nc
        v = T{i, j};
        if isstring(v) || ischar(v)
            if startsWith(v, "10^"), v = "$" + v + "$"; end
            cells{j} = char(v);
        else
            cells{j} = sprintf(fmt{j}, v);
        end
    end
    fprintf(fid, '%s \\\\\n', strjoin(cells, ' & '));
end
fprintf(fid, '\\bottomrule\n\\end{tabular}\n');
end
