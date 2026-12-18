function T = test_resume_fidelity(T_test, t_cut)
%% ================================================================
%  TEST_RESUME_FIDELITY -- il resume da checkpoint riproduce la run
%  monolitica? (Hp=30, modello ridotto per avere un test di minuti.)
%
%  1. run monolitica di T_test slot;
%  2. checkpoint sintetico a t_cut costruito dai suoi log, con gli slot
%     successivi cancellati (NaN), cosi' un resume che non li ricalcola
%     non puo' passare per caso;
%  3. resume da t_cut fino a T_test e confronto di n_log, r_log, E_log, J_log.
%  Atteso: identita' esatta (stesso stato -> stesso problema -> stessa
%  soluzione con Gurobi deterministico e Threads pinnati).
% ================================================================
if nargin < 1, T_test = 60; end
if nargin < 2, t_cut = 30; end

cfg = exp_config();
assert(cfg.Hp == 30, 'questa cartella deve restare a Hp=30');
cfg.T_sim = T_test; cfg.verbose = false; cfg.scenario_T_total = 1500;   % riusa la cache master
cfg.run_greedy = false; cfg.run_rr = false; cfg.run_rr_standby = false;
cfg.checkpoint_every = 0;
env = build_experiment(cfg);

ref = run_layer2(cfg, env);

logs = ref.mpc;
logs.n_log(:, t_cut+1:end) = NaN; logs.r_log(:, t_cut+1:end) = NaN;
logs.E_log(:, t_cut+2:end) = NaN; logs.J_log(t_cut+1:end) = NaN;
ck = struct('logs', logs, 't_done', t_cut, 'cfg', cfg, 'branch', 'mpc', 'saved_at', datestr(now)); %#ok<NASGU>
ckfile = [tempname '.mat'];
save(ckfile, 'ck', '-v7.3');

cfg_r = cfg; cfg_r.resume_ckpt = ckfile;
res = run_layer2(cfg_r, env);
delete(ckfile);

T = struct();
T.dn = max(abs(res.mpc.n_log(:) - ref.mpc.n_log(:)));
T.dr = max(abs(res.mpc.r_log(:) - ref.mpc.r_log(:)));
T.dE = max(abs(res.mpc.E_log(:) - ref.mpc.E_log(:)));
T.dJ = max(abs(res.mpc.J_log(:) - ref.mpc.J_log(:)));
T.pass = T.dn == 0 && T.dr == 0 && T.dE < 1e-9 && T.dJ < 1e-9;
fprintf('[test_resume_fidelity] T=%d cut=%d | max|dn|=%g max|dr|=%g max|dE|=%.3g max|dJ|=%.3g -> %s\n', ...
    T_test, t_cut, T.dn, T.dr, T.dE, T.dJ, string(T.pass));
end
