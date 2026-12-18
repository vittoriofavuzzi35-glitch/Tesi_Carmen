function launch_Hp20()
%% ================================================================
%  LAUNCH_HP20 -- campagna results_launched0410_Hp20 (Hp nominale = 20).
%
%  Da lanciare con cwd = questa cartella (code/), in un MATLAB dedicato:
%    matlab -batch "launch_Hp20" -logfile ../campaign_Hp20.log
%
%  1. Gate A3 (riformulazione, MPC Hp=20 + Greedy) e A2 (fixing binari,
%     Hp=20), a MIPGap=0 e stato condiviso, 120 slot: erano stati validati
%     solo a Hp=30. Se uno dei due fallisce la campagna NON parte.
%  2. Blocco C senza asse Hp: S_pool, lambda, MIPGap, poi D2.
%
%  Il run principale non si rilancia: e' Hp_20_TL60 dello sweep Hp della
%  campagna results_launched0210, copiato in ../raw/hp/.
% ================================================================

here = fileparts(mfilename('fullpath'));
if ~strcmpi(pwd, here) || ~strcmpi(fileparts(which('exp_config')), here)
    error('launch_Hp20:stalePath', 'cwd/exp_config fuori da %s (cwd=%s, exp_config=%s)', ...
        here, pwd, which('exp_config'));
end
c0 = exp_config();
if c0.Hp ~= 20, error('launch_Hp20:wrongHp', 'exp_config.Hp=%d, atteso 20', c0.Hp); end
fprintf('[launch_Hp20] avvio %s | codice %s | Hp=%d\n', datestr(now), here, c0.Hp);

%% ---- Gate (resume: un gate gia' superato non si ripete) -----------
fA3 = fullfile('..', 'gate_A3_solver_equiv_gap0.mat');
fA2 = fullfile('..', 'gate_A2_fixing_gap0.mat');
if ~isfile(fA3), gate_solver_equiv([20, 1], 120, fA3, 0); end
if ~isfile(fA2), gate_fixing_equiv(120, fA2, 0, 20); end
gA3 = load(fA3, 'G'); gA2 = load(fA2, 'G');
fprintf('[launch_Hp20] gate A3 pass=%d | gate A2 pass=%d\n', gA3.G.pass, gA2.G.pass);
if ~(gA3.G.pass && gA2.G.pass)
    error('launch_Hp20:gateFail', 'Gate non superati a Hp=20: campagna NON avviata.');
end

%% ---- Blocco C ------------------------------------------------------
run_campaign_C('..');
fprintf('[launch_Hp20] fine %s\n', datestr(now));
end
