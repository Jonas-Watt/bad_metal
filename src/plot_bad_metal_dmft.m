function plot_bad_metal_dmft(results_path,varargin)
% < Description >
%
% plot_bad_metal_dmft (results_path [, 'save'] [, 'noshow'])
%
% Plots results of bad_metal_dmft (energies in units of t); a cell array of
% files is overlaid.
%   1. A(w)/rho0(mu0): normalized by the non-interacting DoS at the Fermi level
%      (= 1 at w = 0 for a Fermi liquid at T = 0)
%   2. -Im Sigma(w) and Re Sigma(w) - mu + mu0 (= 0 at w = 0 for a Fermi liquid)
%   3. convergence of mu and n per DMFT iteration
%   4. hybridization RhoV2 for all DMFT iterations (one figure per file)
%
% < Input >
% results_path : [char or cell array of char] result .mat file(s)
%
% < Option >
% 'save'   : save all figures as PDF to plots/ (see save_plots); default off
% 'noshow' : figures are not shown (closed at the end)

if ~iscell(results_path), results_path = {results_path}; end
nf = numel(results_path);
R = cell(nf,1); lab = cell(nf,1);
for k = 1:nf
    vars = {'ocont','A','SE','mu','mu0','mus','nds','Zs','mueffs','RhoV2_arr','RhoV2_iter','T','U','D','lattice','tp'};
    w = whos('-file',results_path{k});
    R{k} = load(results_path{k},vars{ismember(vars,{w.name})}); % only what is in the file
    if strcmp(R{k}.lattice,'Triangular')
        if isfield(R{k},'mu0'), m0 = R{k}.mu0; else, m0 = triangular_mu(1,R{k}.tp); end
        R{k}.rho0 = triangular_dos(m0,1,R{k}.tp);
        lab{k} = sprintf('Triangular $t''=%g\\,t$, ',R{k}.tp);
    else
        R{k}.rho0 = 2/(pi*R{k}.D); R{k}.tp = NaN;
        lab{k} = 'Bethe, ';
    end
    lab{k} = [lab{k},sprintf('$U=%g\\,t$, $T=%g\\,t$',R{k}.U,R{k}.T)];
end
wl = max(cellfun(@(r) r.D + r.U/2, R))*[-1 1]; % band plus Hubbard bands
ltx = {'Interpreter','latex'};
noshow = any(strcmp(varargin,'noshow'));
vis = {'Visible',~noshow};

% 1. spectral function
Tmin = min(cellfun(@(r) r.T, R));
figs = figure(vis{:}); hold on;
for k = 1:nf
    h = plot(R{k}.ocont,R{k}.A/R{k}.rho0);
    if strcmp(R{k}.lattice,'Triangular') && isfield(R{k},'Zs')
        Z = R{k}.Zs(end);
        if R{k}.T == Tmin && isfield(R{k},'mueffs')     % renormalized vH peaks at Z[e_vH - mu + Re Sigma(0)], lowest T only
            evh = 2*R{k}.tp;
            if R{k}.tp > 1/2, evh(2) = 4 - 2*R{k}.tp; end % second vH inside the band only for t' > t/2
            xline(Z*(evh - R{k}.mueffs(end)),'--','Color',h.Color,'HandleVisibility','off');
        end
        lab{k} = [lab{k},sprintf(', $Z_T=%.3g$',Z)];  % shown in all legends below
    end
end
xlim(wl);
xlabel('$\omega/t$',ltx{:}); ylabel('$A(\omega)/\rho_0(\mu_0)$',ltx{:});
title({'Spectral function' 'dashed: van Hove peaks at $Z_{T_\mathrm{min}}\,[2t''-\mu+\mathrm{Re}\,\Sigma(0)]$ and $Z_{T_\mathrm{min}}\,[4t-2t''-\mu+\mathrm{Re}\,\Sigma(0)]$ for $t''>t/2$'},ltx{:}); legend(lab,ltx{:});

% 2. self-energy
figs(2) = figure(vis{:});
subplot(2,1,1); hold on;
for k = 1:nf, plot(R{k}.ocont,-imag(R{k}.SE)); end
xlim(wl); ylabel('$-\mathrm{Im}\,\Sigma(\omega)/t$',ltx{:});
title('Self-energy',ltx{:}); legend(lab,ltx{:});
subplot(2,1,2); hold on;
for k = 1:nf
    h = plot(R{k}.ocont,real(R{k}.SE));
    if isfield(R{k},'mu0'), yline(R{k}.mu-R{k}.mu0,'--','Color',h.Color); end % Luttinger: Re Sigma(0) = mu - mu0
end
xlim(wl);
xlabel('$\omega/t$',ltx{:}); ylabel('$\mathrm{Re}\,\Sigma(\omega)/t$',ltx{:});
title('dashed: $\mu-\mu_0$',ltx{:});

% 3. convergence
figs(3) = figure(vis{:});
subplot(3,1,1); hold on;
for k = 1:nf, plot(R{k}.mus,'o-'); end
ylabel('$\mu/t$',ltx{:}); title('DMFT convergence',ltx{:}); legend(lab,ltx{:});
subplot(3,1,2); hold on;
for k = 1:nf, plot(R{k}.nds,'o-'); end
xlabel('DMFT iteration',ltx{:}); ylabel('$n$',ltx{:});
subplot(3,1,3); hold on;
for k = 1:nf
    if strcmp(R{k}.lattice,'Triangular'), lo = -4-2*R{k}.tp; else, lo = -R{k}.D; end
    e = linspace(lo, lo+2*R{k}.D, 2001);
    if strcmp(R{k}.lattice,'Triangular'), rho = triangular_dos(e,1,R{k}.tp);
    else, rho = 2/(pi*R{k}.D^2)*sqrt(max(R{k}.D^2 - e.^2, 0)); end
    h = plot(e, rho);
    if isfield(R{k},'mu0'),    xline(R{k}.mu0, '--', 'Color', h.Color); end        % half filling, U = 0
    if isfield(R{k},'mueffs'), xline(R{k}.mueffs(end), ':', 'Color', h.Color); end % mu - Re Sigma(0) = mu0 (Luttinger)
end
xlabel('$\epsilon/t$',ltx{:}); ylabel('$\rho_0(\epsilon)\,t$',ltx{:});
title('Non-interacting DoS: $\mu_0$ (dashed), $\mu-\mathrm{Re}\,\Sigma(0)$ (dotted)',ltx{:});

% 4. hybridization for all iterations
names = {'spectral','selfenergy','convergence'};
for k = 1:nf
    figs(end+1) = figure(vis{:}); names{end+1} = sprintf('hyb_U%g_T%g',R{k}.U,R{k}.T);
    h = plot(R{k}.ocont,R{k}.RhoV2_arr);
    set(h,{'Color'},num2cell(sky(numel(h)),2)); % dark blue (first) -> yellow (last)
    xlim(wl);
    xlabel('$\omega/t$',ltx{:}); ylabel('$\rho V^2/t$',ltx{:});
    title(['Hybridization: ',lab{k}],ltx{:});
    it = 1:size(R{k}.RhoV2_arr,2);
    if isfield(R{k},'RhoV2_iter'), it = R{k}.RhoV2_iter; end % trimmed file (trim_results)
    legend(arrayfun(@(n) sprintf('iteration %d',n),it,'UniformOutput',false),ltx{:});
end

if any(strcmp(varargin,'save'))
    save_plots(figs,names,cellfun(@(r) r.lattice,R,'UniformOutput',false), ...
               cellfun(@(r) r.tp,R),cellfun(@(r) r.T,R),cellfun(@(r) r.U,R));
end
if noshow, close(figs); end
end
