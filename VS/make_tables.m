function make_tables(sweepfile, outfile)
%% MAKE_TABLES -- T1 (riepilogo computazionale) e T2 (setup sperimentale)
if nargin < 1 || isempty(sweepfile), sweepfile = fullfile('results','sweep_incremental.mat'); end
if nargin < 2 || isempty(outfile), outfile = fullfile('results','tables_computational.txt'); end

d = load(sweepfile, 'R'); R = d.R;
out_dir = fileparts(outfile);
if ~isempty(out_dir) && ~isfolder(out_dir), mkdir(out_dir); end

fid = fopen(outfile, 'w');

fprintf(fid, '========== T1: RIEPILOGO COMPUTAZIONALE ==========\n');
fprintf(fid, '%-16s %6s %6s %7s %7s %8s %8s %6s %10s %10s\n', ...
    'punto', 'S_t', 'n_bin', 'n_con', 'st_p50', 'st_p95', 'st_max', 'cens%', 'nodes_p50', 'truncated');
for i = 1:numel(R)
    r = R(i);
    fprintf(fid, '%-16s %6.1f %6.0f %7.0f %7.3f %8.3f %8.3f %6.1f %10.0f %10s\n', ...
        r.key, r.kpi.S_t_mean, r.kpi.n_bin_p50, r.kpi.n_con_p50, ...
        r.kpi.solvertime_p50, r.kpi.solvertime_p95, r.kpi.solvertime_max, ...
        100*r.kpi.censor_rate, r.kpi.nodecount_p50, mat2str(r.kpi.truncated));
end

fprintf(fid, '\n========== T2: SETUP SPERIMENTALE ==========\n');
if ~isempty(R)
    m = R(1).meta; cfg0 = R(1).cfg;
    fprintf(fid, 'MATLAB release      : %s\n', m.matlab_release);
    fprintf(fid, 'Gurobi              : vedi gurobi_version() nel meta di ogni punto\n');
    fprintf(fid, 'Hostname            : %s\n', m.hostname);
    fprintf(fid, 'Core disponibili    : %d\n', m.numcores);
    fprintf(fid, 'Threads (pinnati)   : %d\n', m.Threads);
    fprintf(fid, 'TimeLimit operativo : %d s\n', 60);
    fprintf(fid, 'MIPGap nominale     : %g\n', cfg0.MIPGap);
    fprintf(fid, 'Presolve            : %d\n', cfg0.Presolve);
    fprintf(fid, 'Seed (rng/gurobi)   : %d / %d\n', cfg0.seed, cfg0.gurobi_seed);
    fprintf(fid, 'T_sim (sweep)       : %d slot\n', cfg0.T_sim);
    fprintf(fid, 'dt_step             : %d s\n', cfg0.dt_step);
    fprintf(fid, 'n punti sweep       : %d\n', numel(R));
end
fclose(fid);

fprintf('[make_tables] salvato %s (%d righe T1).\n', outfile, numel(R));
end
