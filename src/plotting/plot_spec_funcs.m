function plot_spec_funcs(results_path,rho_file,varargin)
% plot_spec_funcs (results_path [, rho_file, options of plot_resistivity])
% One panel of spectral functions per cell of results_path; with rho_file (output
% of resistivity) the resistivity (plot_resistivity) is the first panel.
% Option 'save' (among the options): save the figure as PDF to plots/ (see save_plots).

num_figs = numel(results_path);
if nargin < 2, rho_file = []; end
np = num_figs + ~isempty(rho_file); off = ~isempty(rho_file); % panels; offset of the spectral functions
fig = figure('Units','centimeters','Position',[12 21 16 5]);
% outer layout: resistivity | spectral functions; inner layout: spectral functions without gaps
tout = tiledlayout(fig,1,num_figs + 2*off,'TileSpacing','compact');
axr = gobjects(0);
if off, axr = nexttile(tout,1,[1 2]); plot_resistivity(rho_file,'ax',axr,varargin{:}); end % spans 2 tiles: twice as wide
tin = tiledlayout(tout,1,num_figs,'TileSpacing','none');
tin.Layout.Tile = 1 + 2*off; tin.Layout.TileSpan = [1 num_figs];
% one jet color per temperature, over all figures (as in Chen et al. 2026, Fig. 4(c-e))
Tall = [];
for i = 1:num_figs
    for k = 1:numel(results_path{i}), S = load(results_path{i}{k},'T'); Tall(end+1) = S.T; end
end
Tu = unique(Tall); cmap = jet(numel(Tu));
axs = gobjects(num_figs,1); % main axes of all figures (common ylim)
par = struct('lattice',{{}},'tp',[],'T',[],'U',[]); % parameters of all files (file name for 'save')

labels = {'Fermi liquid', 'bad metal', 'incoh. semicond.'};
legend_pos = {[0.15 0.55], [0.53 0.49], [0.79 0.55]};

for i = 1:num_figs
    nexttile(tin,i); hold on; box on
    nf = numel(results_path{i});
    R = cell(nf,1); lab = cell(nf,1);
    for k = 1:nf
        vars = {'ocont','A','SE','mu','mu0','mus','nds','Zs','mueffs','RhoV2_arr','RhoV2_iter','T','U','D','lattice','tp'};
        w = whos('-file',results_path{i}{k});
        R{k} = load(results_path{i}{k},vars{ismember(vars,{w.name})}); % only what is in the file
        if strcmp(R{k}.lattice,'Triangular')
            if isfield(R{k},'mu0'), m0 = R{k}.mu0; else, m0 = triangular_mu(1,R{k}.tp); end
            R{k}.rho0 = triangular_dos(m0,1,R{k}.tp);
        else
            R{k}.rho0 = 2/(pi*R{k}.D); R{k}.tp = NaN;
            lab{k} = 'Bethe, ';
        end
        lab{k} = [lab{k},sprintf('$%g$',R{k}.T)]; % T/t, named in the legend title
        par.lattice{end+1} = R{k}.lattice; par.tp(end+1) = R{k}.tp; par.T(end+1) = R{k}.T; par.U(end+1) = R{k}.U;
    end
    %wl = max(cellfun(@(r) r.D + r.U/2, R))*[-1 1]; % band plus Hubbard bands
    ltx = {'Interpreter','latex'};


    % 1. spectral function
    Tmin = min(cellfun(@(r) r.T, R));
    wvh = []; % positions of the dashed van Hove lines (for the inset)
    for k = 1:nf
        h = plot(R{k}.ocont,R{k}.A/R{k}.rho0,'LineWidth',1.5,'Color',cmap(Tu == R{k}.T,:));
        if strcmp(R{k}.lattice,'Triangular') && isfield(R{k},'Zs') && i == 1
            Z = R{k}.Zs(end);
            if R{k}.T == Tmin && isfield(R{k},'mueffs')     % renormalized vH peaks at Z[e_vH - mu + Re Sigma(0)], lowest T only
                evh = 2*R{k}.tp;
                if R{k}.tp > 1/2, evh(2) = 4 - 2*R{k}.tp; end % second vH inside the band only for t' > t/2
                wvh = Z*(evh - R{k}.mueffs(end)); vhcol = h.Color;
                %xline(wvh,'--','Color',vhcol,'HandleVisibility','off');
            end
            %lab{k} = [lab{k},sprintf(', $Z_T=%.3g$',Z)];  % shown in all legends below
        end
    end
    xlim([-12 12]); axs(i) = gca;
    xlabel('$\omega/t$',ltx{:});
    if i == 1, ylabel('$A_T(\omega)/\rho_0(\mu_0)$',ltx{:}); else, yticklabels({}); end % shared y axis
    title(labels{i},ltx{:}); lgd = legend(lab,ltx{:}); legend('boxoff'); title(lgd,'$T/t$',ltx{:});
    lgd.ItemTokenSize = [6 18]; % shorter line samples: narrower legend (default [30 18])
    lgd.Position(1:2) = legend_pos{i};
    %if i == 1, lgd.Location = 'northwest'; end

    % inset: zoom into the quasiparticle peak and the dashed van Hove lines
    if i == 1 && ~isempty(wvh)
        axin = axes(fig,'Position',[0.556 0.5 0.07 0.3]); hold(axin,'on'); box(axin,'on');
        xl = [-0.1 0.4]; yl = [Inf -Inf];
        for k = 1:nf
            y = R{k}.A/R{k}.rho0; in = R{k}.ocont >= xl(1) & R{k}.ocont <= xl(2);
            plot(axin,R{k}.ocont,y,'LineWidth',1.5,'Color',cmap(Tu == R{k}.T,:));
            yl = [min(yl(1),min(y(in))), max(yl(2),max(y(in)))];
        end
        xline(axin,wvh,'--','Color',vhcol);
        xlim(axin,xl); ylim(axin,yl + 0.05*diff(yl)*[-1 1]);
        %title('van Hove peaks',ltx{:})
        set(axin,'YTick',[1 2]);
        plot(axin,[axin.XLim(1) 0 0],[1 1 axin.YLim(1)],':','Color',[0.5 0.5 0.5],'LineWidth',1); % to (0,1): A(0)/rho0 = 1
    end

end

lims = vertcat(axs.YLim);
set(axs,'YLim',[min(lims(:,1)) max(lims(:,2))]); % same ylim in all figures (insets excluded)
linkaxes(axs,'y'); % shared y axis of the spectral functions (zooming one zooms all)
yl = axs(1).YLim; set(axs,'YTick',ceil(yl(1)/0.5)*0.5:0.5:yl(2)); % y ticks in steps of 0.5

% first panel: grey dotted lines from the axes to (0,1), the Fermi-liquid value A(0)/rho0 = 1
plot(axs(1),[axs(1).XLim(1) 0 0],[1 1 axs(1).YLim(1)],':','Color',[0.5 0.5 0.5],'LineWidth',1,'HandleVisibility','off');

%set(axs,'YLim',[min(lims(:,1)) 1]); % same ylim in all figures (insets excluded)

set(findall(fig,'Type','axes'),'TickLength',[0.02 0.035]); % longer tick marks (default [0.01 0.025])

% panel labels a), b), ... in the upper left corner of each panel
pan = [axr; axs];
letter_pos = {[0.03, 0.97] [0.01, 0.97] [0.14, 0.97] [0.03, 0.97]};
for j = 1:numel(pan)
    text(pan(j),letter_pos{j}(1),letter_pos{j}(2),[char('a'+j-1),')'],'Units','normalized','VerticalAlignment','top','FontWeight','bold');
end

if any(strcmp(varargin,'save')), save_plots(fig,{'spec_funcs'},par.lattice,par.tp,par.T,par.U); end
