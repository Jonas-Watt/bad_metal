function [rho,T] = resistivity(results_path,varargin)
% < Description >
%
% [rho,T] = resistivity (results_path [, 'save'] [, 'noshow'])
%
% DC resistivity from bad_metal_dmft results (Kubo formula, no vertex
% corrections, local self-energy):
%
%   1/rho = 2*pi int dw (-f'(w)) int de Phi(e) A(e,w)^2,
%   A(e,w) = -1/pi Im 1/(w + mu - e - Sigma(w))
%
% Phi(e) is the transport function. Bethe: Phi0*(1-e^2/D^2)^(3/2). Triangular:
% Phi_b along the t' bond and Phi_c perpendicular (triangular_transport.m).
% Energies in units of t. rho is returned in units of rho_MIR = D/Phibar(mu0),
% D = half-bandwidth (Bethe 2t, triangular 4t), Phibar = (Phi_b+Phi_c)/2
% (Bethe: 2t/Phi0 as in the paper), so rho_b/rho_c keeps the anisotropy.
% Without output arguments, rho(T) is plotted.
%
% < Input >
% results_path : [char or cell array of char] result .mat file(s), e.g. a T series
%
% < Option >
% 'save'   : save the plot as PDF to plots/ (see save_plots); default off
% 'noshow' : the plot is not shown (closed at the end)
%
% < Output >
% rho : [nfile x 2] rho/rho_MIR, columns b and c (equal for Bethe)
% T : [nfile x 1] temperatures (in units of t)

if ~iscell(results_path), results_path = {results_path}; end
nf = numel(results_path);
rho = zeros(nf,2); T = zeros(nf,1); U = T; tps = nan(nf,1); lat = cell(nf,1);

for k = 1:nf
    R = load(results_path{k},'ocont','SE','mu','mu0','T','U','D','lattice','tp');
    T(k) = R.T; U(k) = R.U; lat{k} = R.lattice;

    % transport functions Phi{1} (b), Phi{2} (c) and band edges
    if strcmp(R.lattice,'Triangular')
        tp = R.tp; tps(k) = tp;                        % t = 1, tp > 0
        if tp < 1/2, bnds = [-4-2*tp, 4-2*tp]; else, bnds = [-4-2*tp, 2*tp+1/tp]; end
        e = linspace(bnds(1),bnds(2),4001); e = e(2:end-1);
        vh = 2*tp; if tp > 1/2, vh(end+1) = 4-2*tp; end % van Hove energies
        e(any(abs(e(:) - vh) < 1e-4, 2)) = [];         % closed form inaccurate there
        [Pb,Pc] = triangular_transport(e,1,tp);
        e = [bnds(1), e, bnds(2)];                     % Phi = 0 at the band edges
        Phi = {@(x) interp1(e,[0 Pb 0],x,'pchip',0), @(x) interp1(e,[0 Pc 0],x,'pchip',0)};
    else
        bnds = R.D*[-1 1];
        Phi = {@(x) max(1 - (x/R.D).^2, 0).^1.5};
        Phi{2} = Phi{1};
    end

    % frequency window where -f' matters; Sigma interpolated onto it
    w  = linspace(-40*R.T, 40*R.T, 801);
    SE = interp1(R.ocont, R.SE, w, 'pchip');
    mf = 1./(4*R.T*cosh(w/(2*R.T)).^2);              % -f'(w)

    rhoMIR = 2*R.D/(Phi{1}(R.mu0) + Phi{2}(R.mu0));
    for d = 1:2
        I = zeros(size(w));
        for i = 1:numel(w)
            es = w(i) + R.mu - real(SE(i));            % peak position of A(e,w)
            g  = -imag(SE(i));                         % its width
            A  = @(x) (g/pi) ./ ((x - es).^2 + g^2);
            wp = es + g*[-10 0 10];
            wp = wp(wp > bnds(1) & wp < bnds(2));
            I(i) = integral(@(x) Phi{d}(x).*A(x).^2, bnds(1), bnds(2), ...
                            'Waypoints', wp, 'RelTol', 1e-8, 'AbsTol', 0);
        end
        sigma = 2*pi*trapz(w, mf.*I);
        rho(k,d) = 1/(sigma*rhoMIR);
    end
end

if nargout == 0
    [T,i] = sort(T); rho = rho(i,:);
    noshow = any(strcmp(varargin,'noshow'));
    fig = figure('Visible',~noshow); hold on; lab = {};
    %plot(T,rho(:,1),'o-'); hold on; lab = {'$\rho_{b}$'};
    if any(rho(:,2) ~= rho(:,1)), plot(T,rho(:,2),'s-'); lab{end+1} = '$\rho_{c}$'; end
    rT2 = rho(1,2)*(T/T(1)).^2;                       % T^2 through the lowest-T point of rho(:,2)
    [qmax,iq] = max(rho(:,2)./rT2);                   % largest deviation from T^2
    [~,imax] = max(rho(:,2));                         % T_max: maximum of rho
    plot(T,rT2,'k--'); lab{end+1} = '$\rho_\mathrm{FL}\propto T^2$';
    plot(T(iq)*[1 1],[rT2(iq) rho(iq,2)],'k:','LineWidth',1.5);          % max_T rho/rho_FL
    lab{end+1} = '$\max_T\,\rho/\rho_\mathrm{FL}$';
    plot(T(imax)*[1 1],[rT2(imax) rho(imax,2)],'k-.','LineWidth',1.5);    % rho/rho_FL at T_max
    lab{end+1} = '$\rho(T_\mathrm{max})/\rho_\mathrm{FL}(T_\mathrm{max})$';
    legend(lab,'Interpreter','latex');
    xscale('log')
    yscale('log')
    %xlim([4e-3, inf])
    xlabel('$T/t$','Interpreter','latex'); ylabel('$\rho/\rho_\mathrm{MIR}$','Interpreter','latex');
    par = strjoin(unique(lat),', ');                  % lattice, t', U of the plotted files
    if any(~isnan(tps)), par = [par, sprintf(', $t''=%s\\,t$', strjoin(compose('%g',unique(tps(~isnan(tps)))),', '))]; end
    par = [par, sprintf(', $U=%s\\,t$', strjoin(compose('%g',unique(U)),', '))];
    title({['DC resistivity: ',par], ...
           sprintf('$\\log(\\max_T\\,\\rho/\\rho_\\mathrm{FL}) = %.3g$ at $T=%g\\,t$',log10(qmax),T(iq)), ...
           sprintf('$\\log(\\rho(T_\\mathrm{max})/\\rho_\\mathrm{FL}(T_\\mathrm{max})) = %.3g$ at $T_\\mathrm{max}=%g\\,t$',log10(rho(imax,2)/rT2(imax)),T(imax))}, ...
          'Interpreter','latex');
    if any(strcmp(varargin,'save')), save_plots(fig,{'resistivity'},lat,tps,T,U); end
    if noshow, close(fig); end
end
end
