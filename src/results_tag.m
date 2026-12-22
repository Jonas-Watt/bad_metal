function tag = results_tag(lattice,tp,T,U)
% < Description >
%
% tag = results_tag (lattice,tp,T,U)
%
% File name tag <lattice>_tp<tp>_U<U>_T<T> for a set of bad_metal_dmft results
% (used by save_plots and resistivity). Each parameter is written as its single
% value or as min-max over the files; tp is left out for Bethe.
%
% < Input >
% lattice : [cell array of char] lattice per file
% tp : [numeric] t'/t per file (NaN for Bethe)
% T, U : [numeric] T/t, U/t per file

tag = strjoin(unique(lattice),'-');
if any(~isnan(tp)), tag = [tag,'_tp',rng(tp(~isnan(tp)))]; end
tag = [tag,'_U',rng(U),'_T',rng(T)];
end

function s = rng(x)
s = sprintf('%g',min(x));
if max(x) > min(x), s = sprintf('%s-%g',s,max(x)); end
end
