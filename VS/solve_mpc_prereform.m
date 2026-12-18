function [n_val, r_val, J_DoD, J_boot, J_energy, J_unmet, J_waste, J_short, J_standby, errcode, diag] = ...
    solve_mpc_prereform(E_cur, n_prev, r_prev, n_hist, H_hor, V_hor, N_t, p)
%% ================================================================
%  SOLVE_MPC_EXACT_EMAX
%  Identico a solve_mpc_reduced_step_v3 TRANNE il trattamento di E_max.
% ------------------------------------------------------------------
%  COSA CAMBIA
%    v3:      E(k+1) == bal(k) - e_waste(k) + e_short(k)
%             con e_waste >= 0 LIBERA -> grado di liberta' spurio
%             (dump di energia per equalizzare il DoD), soppresso da
%             un peso w_waste che sotto soglia non basta e sopra
%             soglia distorce l'allocazione.
%
%    qui:     E(k+1) == min( E_max , bal(k) )
%             modellato esattamente con un binario per cella.
%             e_waste e w_waste SPARISCONO: non c'e' nulla da scegliere,
%             quindi nulla da calibrare e nessun abuso possibile.
%
%  COSA NON CAMBIA (volutamente)
%    - e_short resta nel bilancio esattamente come in v3
%    - il vincolo E >= E_min resta hard come in v3
%    - w_short resta p.w_short (1e3)
%    - DoD_max = 1 - E_min/E_max resta 0.5: J_DoD, J_energy, J_boot,
%      J_standby, J_unmet hanno la STESSA scala di v3, quindi
%      alpha/beta/gamma/w_standby conservano il loro significato e i
%      risultati sono confrontabili con quelli gia' ottenuti.
%
%  CONSEGUENZA UTILE
%    Allocare su un satellite saturo lascia E = E_max, quindi DoD
%    invariato, quindi costo nullo su J_DoD/J_energy: la preferenza per
%    i satelliti che stanno sprecando energia emerge dalla fisica, non
%    da un peso. Lo spreco resta REGISTRATO in J_waste, ma con peso
%    ZERO nell'obiettivo: e' una misura, non un obiettivo.
%
%  OUTPUT: stesse 10 posizioni di v3 (J_waste ora e' misura) + `diag`.
% ================================================================

S_t = size(H_hor, 1);
Hp  = p.Hp;
w   = p.w;

if isfield(p,'w_standby'), w_standby = p.w_standby; else, w_standby = 0.6; end

E_min_mat  = repmat(p.E_min,  1, Hp);
E_max_mat  = repmat(p.E_max,  1, Hp);
p_base_mat = repmat(p.p_base, 1, Hp);

yalmip('clear');

n       = intvar(S_t, Hp, 'full');
r       = intvar(S_t, Hp, 'full');
E       = sdpvar(S_t, Hp+1, 'full');
z       = binvar(S_t, Hp, 'full');   % z=1 <=> E(k+1) satura a E_max
dboot   = sdpvar(S_t, Hp, 'full');
deficit = sdpvar(1,   Hp, 'full');
e_short = sdpvar(S_t, Hp, 'full');   % INVARIATO rispetto a v3

con = [];
con = [con, E(:,1) == E_cur];
con = [con, e_short >= 0];

%% ---- PRE-PROCESSING NUMERICO (bound su E, per stringere i big-M) --
% Consumo massimo per slot: n=r=n_max_s -> p_vm*n_max + p_base
cons_max = p.p_vm*p.n_max_s + p.p_base;              % [S_t x 1]

% Limite SUPERIORE di E propagato con n=r=0 (ricarica massima)
E_ub = zeros(S_t, Hp+1);  E_ub(:,1) = E_cur;
for k = 1:Hp
    E_ub(:,k+1) = min(p.E_max, E_ub(:,k) + H_hor(:,k) - p.p_base);
end

% Limite INFERIORE di E propagato con consumo massimo (E >= E_min hard)
E_lb = zeros(S_t, Hp+1);  E_lb(:,1) = E_cur;
for k = 1:Hp
    E_lb(:,k+1) = max(p.E_min, min(p.E_max, E_lb(:,k) + H_hor(:,k) - cons_max));
end

% Massimo e_short che puo' servire in ogni cella. Dove il bilancio
% peggiore resta comunque sopra E_min, e_short si fissa a 0.
es_ub = max(0, E_min_mat - (E_lb(:,1:Hp) + H_hor - repmat(cons_max,1,Hp)));
con   = [con, e_short <= es_ub];      % taglia anche l'inflazione di e_short

%% ---------------- DINAMICA CON SATURAZIONE ESATTA -----------------
bal  = E(:,1:Hp) + H_hor - p.p_vm*n - p.p_standby*(r - n) - p_base_mat + e_short;
Efut = E(:,2:Hp+1);

% Big-M ASIMMETRICI.
%  M1: di quanto bal puo' superare E_max. Poiche' E(:,k) <= E_max e il
%      consumo e' >= p_base:  bal - E_max <= H - p_base + e_short_ub.
%      Vale pochi Wh, NON 550: e' questo che tiene il rilassamento LP
%      quasi esatto sul ramo che conta e limita il branching.
%  M2: di quanto E_max puo' superare bal nel ramo non saturo.
M1 = max(0, H_hor - p_base_mat) + es_ub + 1e-3;
M2 = repmat(p.E_max - p.E_min, 1, Hp) + 1e-3;

con = [con, Efut <= bal];                        % non si crea energia
con = [con, Efut <= E_max_mat];                  % tetto fisico
con = [con, Efut >= bal - M1.*z];                % z=0 -> E = bal
con = [con, Efut >= E_max_mat - M2.*(1-z)];      % z=1 -> E = E_max

% Vincolo di floor: INVARIATO rispetto a v3
con = [con, Efut >= E_min_mat];

%% ---------------- FIXING DEI BINARI NON NECESSARI -----------------
% Dove nemmeno la ricarica massima raggiunge E_max, la saturazione e'
% impossibile: z=0 forzato, due disuguaglianze e un binario in meno.
% In eclisse H=0 < p_base, quindi bal < E(k): gli slot in ombra escono
% quasi tutti automaticamente.
can_sat = (E_ub(:,1:Hp) + H_hor - p_base_mat + es_ub) >= (E_max_mat - 1e-9);
idx_fix = find(~can_sat);
if ~isempty(idx_fix)
    con = [con, z(idx_fix) == 0];
end

%% ---------------- RESTO: IDENTICO A v3 ---------------------------
con = [con, sum(n,1) + deficit == N_t*ones(1,Hp)];
con = [con, deficit >= 0];

con = [con, 0 <= n, n <= p.n_max_s .* V_hor];
con = [con, 0 <= r, r <= p.n_max_s];

n_ext = [n_hist, n];
for k = 1:Hp
    idx_k = (w-1) + k;
    for j = 0:(w-1)
        con = [con, r(:,k) >= n_ext(:, idx_k - j)];
    end
end

r_shifted = [r_prev, r(:,1:Hp-1)];
con = [con, dboot >= r - r_shifted, dboot >= 0];

DoD      = 1 - Efut ./ E_max_mat;
w_avg    = (1/S_t) * ones(1, S_t);
DoD_mean = ones(S_t,1) * (w_avg*DoD);
DoD_dev  = DoD - DoD_mean;

DoD_max = 1 - p.E_min(1)/p.E_max(1);     % 0.5
nrm     = S_t * Hp;

def_min      = max(0, N_t - p.n_max_s*sum(V_hor,1));   % [1 x Hp], costante
%Kd           = min(15, Hp);
Kd=Hp;
avoid_cap    = sum(N_t - def_min(1:Kd));                % range reale del numeratore
avoid_cap    = max(avoid_cap, 1);                        % guardia contro /0


J_DoD_expr     = sum(sum(DoD_dev.^2)) / (nrm * DoD_max^2 / 4);
J_boot_expr    = p.C_boot * sum(sum(dboot)) / (nrm * p.n_max_s/(p.w+1));
J_energy_expr  = sum(sum(DoD.^2)) / (nrm * DoD_max^2);
%J_unmet_expr   = deficit(1) / N_t;
%J_unmet_expr = sum(deficit(1:Kd) - def_min(1:Kd)) / (N_t*Kd); -->
%normalizzazione troppo larga
J_unmet_expr = sum(deficit(1:Kd) - def_min(1:Kd)) / avoid_cap;
J_short_expr   = sum(sum(e_short)) / (nrm * (p.E_max(1)-p.E_min(1)));
J_standby_expr = sum(sum(r - n)) / (nrm * p.n_max_s*(p.w-1)/p.w);

% MISURA a peso ZERO: lo spreco per saturazione non e' da evitare.
J_waste_expr   = sum(sum(bal - Efut)) / (nrm * (p.E_max(1)-p.E_min(1)));

obj = p.alpha*J_DoD_expr + p.beta*J_boot_expr + p.gamma*J_energy_expr ...
    + p.W_deficit*J_unmet_expr + p.w_short*J_short_expr + w_standby*J_standby_expr;
%  <-- nessun termine w_waste

%% ---------------- SOLVE + DIAGNOSTICA ----------------------------
sol     = optimize(con, obj, p.ops);
errcode = sol.problem;

n_val     = round(value(n(:,1)));
r_val     = round(value(r(:,1)));
J_DoD     = value(J_DoD_expr);
J_boot    = value(J_boot_expr);
J_energy  = value(J_energy_expr);
J_unmet   = value(J_unmet_expr);
J_waste   = value(J_waste_expr);
J_short   = value(J_short_expr);
J_standby = value(J_standby_expr);

diag = struct('n_bin_tot', S_t*Hp, 'n_bin_fixed', numel(idx_fix), ...
              'frac_fixed', numel(idx_fix)/(S_t*Hp));
if isfield(sol,'solvertime'), diag.solvertime = sol.solvertime; else, diag.solvertime = NaN; end

if ~any(isnan(n_val))
    Ev = value(E); nv = value(n); rv = value(r); esv = value(e_short);
    balv = Ev(:,1:Hp) + H_hor - p.p_vm*nv - p.p_standby*(rv-nv) - p_base_mat + esv;
    diag.sat_frac = mean(value(z(:)) > 0.5);
    diag.waste_Wh = sum(sum(balv - Ev(:,2:Hp+1)));
    diag.short_Wh = sum(sum(esv));
    % CONTROLLO DI CORRETTEZZA: E deve coincidere con min(E_max, bal).
    % Se non e' ~1e-9, big-M o fixing sono sbagliati -> non fidarsi.
    diag.proj_err = max(max(abs(Ev(:,2:Hp+1) - min(p.E_max, balv))));
else
    diag.sat_frac = NaN; diag.waste_Wh = NaN;
    diag.short_Wh = NaN; diag.proj_err = NaN;
end

if isfield(p,'debug') && p.debug
    fprintf('  [exact] fix %3.0f%% | sat %3.0f%% | waste %6.1f Wh | proj_err %.1e | %.2fs\n', ...
        100*diag.frac_fixed, 100*diag.sat_frac, diag.waste_Wh, diag.proj_err, diag.solvertime);
end
end