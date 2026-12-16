function bad_metal_dmft(T,U,Lambda,nz,Nkeep,lattice,varargin)
% < Description >
%
% bad_metal_dmft (T,U,Lambda,nz,Nkeep,lattice [,tp] [,option])
%
% DMFT+NRG for the half-filled Hubbard model on the Bethe lattice or the
% anisotropic triangular lattice. All energies in units of the hopping t:
% Bethe half-bandwidth D = 2t (W = 4t); triangular W = 8t for tp <= 1/2.
% mu is tuned by updateHyb to n = 1. One DMFT run per pair (T(i),U(j)).
%
% < Input >
% T : [float vector] temperatures (in units of t)
% U : [float vector] interaction strengths (in units of t)
% Lambda : [float] discretization parameter
% nz : [integer] number of z-shift averages
% Nkeep : [integer] number of states kept for iterative diagonalization
% lattice : [char] 'Bethe' or 'Triangular'
% tp : [float] t' > 0 of the triangular lattice (in units of t)
%
% < Option >
% 'init',.. : [cell array, numel(T) x numel(U); any vector if T or U is a scalar] result .mat files of previous
%       runs; init{i,j} is used for (T(i),U(j)), [] means start from the
%       non-interacting lattice. Its last input hybridization RhoV2in(:,end)
%       (interpolated onto the current grid) and its mu are the starting
%       values. A single file name (char or string) is used for all T and U.
%       (Default: all [])
%
% Fabian : Lambda = 1.7, nz = 6, Nkeep = 5000, alphaz = 1/3...1/6, g = min(T/5,D/10), convergence abssum < 1e-4

% U vergrößern -> bad metal steiler
% mott übergang auf triang lattice?
% sinnvolles t' finden

num_threads_SL(4); % set first; otherwise multithreading error

tp = []; init = [];
if ~isempty(varargin) && isnumeric(varargin{1})
    tp = varargin{1}; varargin(1) = [];
end
while ~isempty(varargin)
    switch varargin{1}
        case 'init'
            init = varargin{2};
            varargin(1:2) = [];
        otherwise
            if ischar(varargin{1}), error(['ERR: Unknown input ',varargin{1}]);
            else, disp2(varargin{1}); error('ERR: Unknown input'); end
    end
end
if strcmp(lattice,'Triangular') && ~(isscalar(tp) && tp > 0)
    error('ERR: Triangular lattice needs tp > 0.');
end
if isempty(init), init = cell(numel(T),numel(U));
elseif ischar(init) || isstring(init), init = repmat({char(init)},numel(T),numel(U)); end
if isvector(init) && numel(init) == numel(T)*numel(U) && (isscalar(T) || isscalar(U))
    init = reshape(init,numel(T),numel(U));   % row or column, if T or U is a scalar
end
if ~isequal(size(init),[numel(T),numel(U)])
    error('ERR: ''init'' must be a cell array of size numel(T) x numel(U).');
end

run_name = ['bad_metal_dmft_',char(datetime('now','Format','yyyy-MM-dd_HH-mm-ss'))];
sim_path = [fileparts(fileparts(mfilename('fullpath'))),'/data/',run_name,'/']; % results: data/ in the repository
nrg_path = [getenv('SCRATCH_DIR'),'/',run_name,'/'];                       % NRG data: scratch
mkdir(sim_path);
for i = 1:numel(T)
    for j = 1:numel(U)
        dmft_run(T(i),U(j),Lambda,nz,Nkeep,lattice,tp,init{i,j},sim_path,nrg_path);
    end
end
if isfolder(nrg_path), rmdir(nrg_path,'s'); end % NRG data of the last run (kept if a run fails)

end

% -------------------------------------------------------------------------
function dmft_run(T,U,Lambda,nz,Nkeep,lattice,tp,init,sim_path,nrg_path)
% one DMFT loop for given T and U (in units of t); saves its workspace

latstr = lattice;
if strcmp(lattice,'Triangular'), latstr = [lattice,'_tp',num2str(tp)]; end
resfile = [sim_path,'result_',latstr,'_T',num2str(T),'_U',num2str(U),'_Lambda',num2str(Lambda), ...
           '_nz',num2str(nz),'_Nkeep',num2str(Nkeep),'.mat'];
nrgdata = [nrg_path,'NRG/NRG']; % shared by all runs (overwritten run by run), removed at the end

%% Lattice: getLatt(ocont,Hloc,SE) -> [RhoV2,Delta,A,G]; mu0 = non-interacting half filling
switch lattice
    case 'Bethe'
        D = 2;                                           % half-bandwidth 2t
        getLatt = @(oc,Hloc,SE) Bethe(oc,Hloc,'D',D,'SE',SE);
        mu0 = 0; rho0 = 2/(pi*D);
    case 'Triangular'
        % t = 1, tp > 0
        if tp < 1/2, bnds = [-4-2*tp, 4-2*tp]; else, bnds = [-4-2*tp, 2*tp+1/tp]; end
        D = diff(bnds)/2;                                % half-bandwidth (4t for tp <= 1/2)
        wps = 2*tp;                                      % van Hove energies
        if tp > 1/2, wps = unique([wps, 4-2*tp]); end
        getLatt = @(oc,Hloc,SE) getRhoV2(oc,Hloc,'dos',@(e) triangular_dos(e,1,tp), ...
                                         'bounds',bnds,'Waypoints',wps,'SE',SE);
        mu0 = triangular_mu(1,tp); rho0 = triangular_dos(mu0,1,tp);
    otherwise
        error(['ERR: Unknown lattice ',lattice]);
end
mu = U/2 + mu0; % exact for Bethe, starting guess for triangular
Efac = max(U,D);
Nchain = ceil(-2*log(T/500)/log(Lambda)) + 5; % Wilson chain length

%% Initialization: starting hybridization and mu
ocont = getAcont(0,0,0,0);
if isempty(init)
    RhoV2in = getLatt(ocont,-mu0,[]); % non-interacting lattice at half filling
else
    S = load(init,'RhoV2in','ocont','mu');
    RhoV2in = interp1(S.ocont(:),S.RhoV2in(:,end),ocont(:),'linear',0);
    mu = S.mu;
    clear S % not saved with the results (RhoV2in(:,1) is the starting point)
    disptime(['Starting from ',init,' (mu = ',sprintf('%.6g',mu),')']);
end
RhoV2_arr = []; mus = []; nds = [];
Zs = []; mueffs = []; % quasiparticle weight and mu - Re Sigma(0) per iteration

% EK = int dE DoS(E)*E = 0, so epsd = -mu
[Hmu,HU,~,A0,FF,ZF] = SIAM('Acharge,SU2spin',U,mu,0,'-iso2HU');

%% DMFT cycle
for i = 1:64
    [ocont,SE,nrgdataz] = impSE(Hmu,HU,A0,FF,ZF,RhoV2in(:,end),T,Lambda,nz,Nkeep,nrgdata,'Nchain',Nchain);
    [RhoV2,~,A,G] = getLatt(ocont,-mu,SE);
    RhoV2_arr = cat(2,RhoV2_arr,RhoV2);

    mus(end+1) = mu;
    nds(end+1) = 2*trapz(ocont, A.*0.5.*(1 - tanh(ocont/(2*T)))); % n = 2 int A f
    Zs(end+1) = qp_weight(nrgdataz{1});                       % from NRG, first z-shift
    mueffs(end+1) = mu - interp1(ocont, real(SE), 0);         % -> mu0 (Luttinger)
    disptime(sprintf('T = %g, U = %g: mu = %.6g, n = %.6g, Z = %.4g, mu - Re Sigma(0) = %.6g (mu0 = %.6g)', ...
             T,U,mu,nds(end),Zs(end),mueffs(end),mu0));

    [iscvg,RhoV2in_new,mu_new] = updateHyb(RhoV2in,RhoV2_arr,2,mus,nds,1,'Efac',Efac,'Broyden',2,'-v');
    RhoV2in = cat(2,RhoV2in,RhoV2in_new);
    if ~iscvg && mu_new ~= mu
        mu = mu_new;
        [Hmu,HU,~,A0,FF,ZF] = SIAM('Acharge,SU2spin',U,mu,0,'-iso2HU');
    end

    save(resfile,'-v7.3');

    if iscvg
        break
    end
end

end

% -------------------------------------------------------------------------
function Z = qp_weight(nrgz)
% Fermi-liquid quasiparticle weight Z = V2/|ff(1)|^2 from the NRG renormalized
% parameters (getRenormPara) of the NRG run saved at nrgz. Odd iterations only
% (see getRenormPara); last valid value. NaN (with a warning) if it fails.
try
    Inrg = load([nrgz,'_info.mat']);
    [Es,Qs] = plotE(nrgz,'noshow');
    V2 = getRenormPara(Es,Qs,[1 1],[-1 1],Inrg); % 'Acharge,SU2spin': dQ_p = [1 1], dQ_h = [-1 1]
    Zn = V2(1:2:end,1)/abs(Inrg.ops.ff(1,1))^2;
    Z = Zn(find(~isnan(Zn),1,'last'));
    if isempty(Z), Z = NaN; end
catch e
    warning(['Z not available: ',e.message]); Z = NaN;
end
end
