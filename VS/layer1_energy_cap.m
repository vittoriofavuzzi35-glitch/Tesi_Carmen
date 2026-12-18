function N_cap = layer1_energy_cap(Lambda, L1)
%% ================================================================
%  LAYER1_ENERGY_CAP - vincolo di energy-neutrality aggregato
% ------------------------------------------------------------------
%     S_pool*P_avg >= S_pool*P_base + N_VM*P_idle + Power_dynamic
%  =>  N_cap = floor( (S_pool*(P_avg - P_base) - P_dyn(Lambda)) / P_idle )
%
%  SCOPE: il budget e' scritto sull'INTERO POOL (S_pool), non sui soli
%  satelliti visibili. Ogni satellite raccoglie il 100% del tempo e
%  paga P_base il 100% del tempo, ma puo' ospitare VM solo nella
%  frazione di tempo in cui e' visibile: accumula in batteria mentre
%  e' invisibile e spende quando entra in visibilita'. Scrivere il
%  budget sui soli visibili conterebbe la raccolta di una frazione
%  della costellazione contro il consumo dell'intera -- numericamente
%  risulta infattibile ovunque, quindi sarebbe un artefatto e non un
%  bound conservativo.
%
%  Il cap sul NUMERO di VM resta invece sui visibili (L1.N_VM_cap =
%  n_max*S_vis_max): li' il limite e' fisico e istantaneo, una VM non puo'
%  girare su un satellite non visibile.
%
%  PUNTO DI VALUTAZIONE: il chiamante decide se passare Lambda medio
%  (lambda_bar, default del workflow -- l'energy-neutrality e' per
%  natura un'affermazione di lungo periodo) oppure Lambda istantaneo.
%  Vedi layer1_demand_series.m, campo cfg.l1_energy.
%% ================================================================

P_dyn = Lambda .* L1.tau_p .* L1.k_p .* (L1.f_core^3);
N_cap = floor( (L1.S_pool*(L1.P_avg - L1.P_base) - P_dyn) ./ L1.P_idle );

end
