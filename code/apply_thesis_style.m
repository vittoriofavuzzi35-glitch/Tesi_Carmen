function apply_thesis_style(fig)
%% ================================================================
%  APPLY_THESIS_STYLE
%  Helper condiviso di stile grafico, richiamato da ogni fig_*.m prima
%  di exportgraphics. Cambiare questa funzione e ri-lanciare gli script
%  fig_*.m (che caricano dati gia' salvati) NON richiede mai di
%  ri-eseguire gli esperimenti -- dati e figure sono disaccoppiati.
%
%  Default concordati con l'utente (nessuna specifica precisa
%  dall'ateneo/relatore, regolabili qui in un punto solo):
%    - Font Times New Roman ovunque (assi, etichette, titoli, legenda).
%    - Legenda fuori a destra ('eastoutside'), per non sovrapporsi ai dati.
%    - Griglia on, box on.
%  La risoluzione di export (300 DPI) resta nella chiamata a
%  exportgraphics di ciascun fig_*.m, non qui.
% ================================================================

if nargin < 1 || isempty(fig), fig = gcf; end

% Tutti gli oggetti con proprieta' FontName (assi, titoli, etichette,
% legenda, sgtitle, annotazioni testuali) in un colpo solo: piu' robusto
% che elencare i tipi uno per uno.
allObjs = findall(fig, '-property', 'FontName');
set(allObjs, 'FontName', 'Times New Roman');

axesList = findall(fig, 'Type', 'axes');
for k = 1:numel(axesList)
    set(axesList(k), 'FontSize', 11, 'Box', 'on');
    grid(axesList(k), 'on');
end

legList = findall(fig, 'Type', 'legend');
for k = 1:numel(legList)
    set(legList(k), 'FontSize', 10, 'Location', 'eastoutside', 'Box', 'on');
end

set(fig, 'Color', 'w');
end
