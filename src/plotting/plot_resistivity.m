function plot_resistivity(file,varargin)
% < Description >
%
% plot_resistivity (file [, options])
%
% Plots rho(T) saved by resistivity, e.g. plot_resistivity(resistivity(files)).
%
% < Input >
% file : [char] resistivity file (output of resistivity)
%
% < Option >
% 'save'   : save the plot as PDF to plots/ (see save_plots); default off
% 'noshow' : the plot is not shown (closed at the end)
% 'patches' : [array of float] draw vertical colored regions in the given ranges
% 'show_badness' : show T values, where rho maximally deviates from T^2
% 'show_params' : add lattice, t' and U to the title (default: 'DC resistivity' only)
% 'show_legend' : show the legend (default off)
% 'ax',..  : [axes] draw into these axes (e.g. a panel of plot_spec_funcs);
%            then 'save' and 'noshow' are ignored

save = false;
noshow = false;
patches = {};
show_badness = false;
show_params = false;
show_legend = false;
ax = [];

while ~isempty(varargin)
    switch varargin{1}
        case 'save'
            save = true;
            varargin(1) = [];
        case 'noshow'
            noshow = true;
            varargin(1) = [];
        case 'patches'
            patches = varargin{2};
            varargin(1:2) = [];
        case 'show_badness'
            show_badness = true;
            varargin(1) = [];
        case 'show_params'
            show_params = true;
            varargin(1) = [];
        case 'show_legend'
            show_legend = true;
            varargin(1) = [];
        case 'ax'
            ax = varargin{2};
            varargin(1:2) = [];
        otherwise
            if ischar(varargin{1}), error(['ERR: Unknown input ',varargin{1}]);
            else, disp2(varargin{1}); error('ERR: Unknown input'); end
    end
end

S = load(file); rho = S.rho; T = S.T; U = S.U; tps = S.tp; lat = S.lattice; % sorted by T
if isempty(ax), fig = figure('Visible',~noshow); else, axes(ax); save = false; noshow = false; end
hold on; box on; lab = {};
% patches
patch_colors = {[0.5 0.85 1], [1 0.95 0.5], [1 0.55 0.5]}; % jet at 0.3, 0.65, 0.85, halfway to white
labels = {'Fermi liquid', 'bad metal', 'incoh. semicond.'};
for i = 1:numel(patches)+1
    if i == 1
        box_x=[min(T) min(T) patches(i) patches(i)];
    elseif i == numel(patches)+1
        box_x=[patches(i-1) patches(i-1) max(T) max(T)];
    else
        box_x=[patches(i-1) patches(i-1) patches(i) patches(i)];
    end
    box_y=[min(rho(:,2))*0.8 max(rho(:,2))*1.2 max(rho(:,2))*1.2 min(rho(:,2))*0.8];
    patch(box_x,box_y,patch_colors{i},'FaceAlpha',0.8);
    lab{end+1} = labels{i};
end
%plot(T,rho(:,1),'o-'); hold on; lab = {'$\rho_{b}$'};
if any(rho(:,2) ~= rho(:,1)), plot(T,rho(:,2),'.-','Color','black','LineWidth',2,'MarkerSize',5); lab{end+1} = '$\rho_{c}$'; end
rT2 = rho(1,2)*(T/T(1)).^2;                       % T^2 through the lowest-T point of rho(:,2)
[qmax,iq] = max(rho(:,2)./rT2);                   % largest deviation from T^2
[~,imax] = max(rho(:,2));                         % T_max: maximum of rho
TFL = T(1)*[1, 1/sqrt(rho(1,2))];                % T^2 line from T(1) up to rho = rho_MIR
plot(TFL,rho(1,2)*(TFL/T(1)).^2,'--','Color',[0.917 0.200 0.969],'LineWidth',2); lab{end+1} = '$\rho_\mathrm{FL}\propto T^2$';
Tm = 0.016; % label at the middle of the line (log scale), to its upper left
text(Tm,rho(1,2)*(Tm/T(1))^2,'$T^2$','Color',[0.917 0.200 0.969],'Interpreter','latex', ...
     'HorizontalAlignment','right','VerticalAlignment','bottom');
if show_badness
    plot(T(iq)*[1 1],[rT2(iq) rho(iq,2)],'k:','LineWidth',1.5);          % max_T rho/rho_FL
    lab{end+1} = '$\max_T\,\rho/\rho_\mathrm{FL}$';
    plot(T(imax)*[1 1],[rT2(imax) rho(imax,2)],'k-.','LineWidth',1.5);    % rho/rho_FL at T_max
    lab{end+1} = '$\rho(T_\mathrm{max})/\rho_\mathrm{FL}(T_\mathrm{max})$';
end
if show_legend, legend(lab,'Interpreter','latex','Location','southeast'); end
xscale('log')
yscale('log')
xlim([0.008, 0.8])
ylim([0.001, 15])
xlabel('$T/t$','Interpreter','latex'); ylabel('$\rho/\rho_\mathrm{MIR}$','Interpreter','latex');
par = strjoin(unique(lat),', ');                  % lattice, t', U of the plotted files
if any(~isnan(tps)), par = [par, ' lattice', sprintf(', $t''=%s\\,t$', strjoin(compose('%g',unique(tps(~isnan(tps)))),', '))]; end
par = [par, sprintf(', $U=%s\\,t$', strjoin(compose('%g',unique(U)),', '))];
ttl = {'DC resistivity'};
if show_params, ttl{1} = ['DC resistivity parallel to c-axis: ',par]; end
if show_badness
    ttl{end+1} = sprintf('$\\log(\\max_T\\,\\rho/\\rho_\\mathrm{FL}) = %.3g$ at $T=%g\\,t$',log10(qmax),T(iq));
    ttl{end+1} = sprintf('$\\log(\\rho(T_\\mathrm{max})/\\rho_\\mathrm{FL}(T_\\mathrm{max})) = %.3g$ at $T_\\mathrm{max}=%g\\,t$',log10(rho(imax,2)/rT2(imax)),T(imax));
end
title(ttl,'Interpreter','latex');
if save, save_plots(fig,{'resistivity'},lat,tps,T,U); end
if noshow, close(fig); end
end
