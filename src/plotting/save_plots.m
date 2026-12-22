function save_plots(figs,names,lattice,tp,T,U)
% < Description >
%
% save_plots (figs,names,lattice,tp,T,U)
%
% Saves figures as PDF to plots/ in the repository root, as
% plots/<lattice>_tp<tp>_U<U>_T<T>_<name>.pdf. Each parameter is written as
% its single value or as min-max over the plotted files.
%
% < Input >
% figs : [figure array] figures to save
% names : [cell array of char] name suffix per figure
% lattice : [cell array of char] lattice per file
% tp : [numeric] t'/t per file (NaN for Bethe)
% T, U : [numeric] T/t, U/t per file

tag = results_tag(lattice,tp,T,U);

pdir = fullfile(fileparts(fileparts(fileparts(mfilename('fullpath')))),'plots'); % repo root (this file: src/plotting/)
if ~isfolder(pdir), mkdir(pdir); end
ws = warning('off','MATLAB:print:ContentTypeImageSuggested'); % keep line plots vector
c = onCleanup(@() warning(ws));
for i = 1:numel(figs)
    exportgraphics(figs(i), fullfile(pdir,[tag,'_',names{i},'.pdf']), 'ContentType','vector');
end
end
