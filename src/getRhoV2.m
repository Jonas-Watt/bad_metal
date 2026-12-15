function [RhoV2,Delta,A,G] = getRhoV2(ocont,Hloc,varargin)
% < Description >
%
%   getRhoV2(ocont,Hloc,'dos',dos,'bounds',[emin emax] [,option])
%
% computes the local Green's function, spectral function and hybridization
% for a lattice with an arbitrary density of states, by numerical integration
% (the analogue of Bethe.m for a general DoS):
%
%   xi = w - Hloc - SE(w)
%   G = int de dos(e) / (xi - e)
%   A = -imag(G)/pi
%   Delta = xi - 1/G           (DMFT self-consistency, G = 1/(xi - Delta))
%   RhoV2 = -imag(Delta)/pi
%
% The integral is done with the pole subtracted,
%   G = int de [dos(e) - dos(x)] / (xi - e) + dos(x) * log((xi - emin)/(xi - emax)),
% x = real(xi), so it stays accurate when imag(xi) -> 0.
%
% < Input >
% ocont : [vector] frequency grid
% Hloc : [numeric] Local energy levels, such as the chemical potential
%   (times -1).
%   * scalar : One flavor, or all flavors take the identical values.
%   * vector (1-dim.) : numel(Hloc) number of flavors, diagonal only.
%
% < Output >
% RhoV2 : [numeric] Spectral part of the hybridization.
% Delta : [numeric] hybridization with format equal to G.
% A : [numeric] Spectral function with format equal to G.
% G : [numeric] local Green's function, numel(ocont) x Nch.
%
% < Option >
% 'dos',.. : [function handle] density of states dos(e), vectorized in e,
%    normalized to 1, e.g. @(e) triangular_dos(e,t,tp). (Required)
% 'bounds',.. : [1x2 vector] band edges [emin emax]; dos vanishes outside.
%    (Required)
% 'Waypoints',.. : [vector] energies of singularities of the DoS inside the
%    band (van Hove points), passed to integral. (Default: [])
% 'SE',.. : [numeric] Local self-energy, same format as in Bethe.m:
%    * vector (1-dim.) : One flavor, numel(SE) == numel(ocont).
%    * matrix (2-dim.) : size(SE,2) flavors, diagonal only.
%
% Example (anisotropic triangular lattice, energies in units of D = 2t):
%   t = 0.5; tp = 0.4*t;
%   [RhoV2,Delta,A,G] = getRhoV2(ocont,-mu,'dos',@(e) triangular_dos(e,t,tp), ...
%       'bounds',[-4*t-2*tp, 4*t-2*tp],'Waypoints',2*tp,'SE',SE);

dos = [];
bounds = [];
wp = [];
SE = [];

while ~isempty(varargin)
   switch varargin{1}
      case 'dos'
         dos = varargin{2};
         varargin(1:2) = [];
      case 'bounds'
         bounds = varargin{2};
         varargin(1:2) = [];
      case 'Waypoints'
         wp = varargin{2};
         varargin(1:2) = [];
      case 'SE'
         SE = varargin{2};
         varargin(1:2) = [];
      otherwise
         if ischar(varargin{1})
            error(['ERR: Unknown input ',varargin{1}]);
         else
            disp2(varargin{1});
            error('ERR: Unknown input');
         end
   end
end

if isempty(dos) || isempty(bounds)
   error('ERR: ''dos'' and ''bounds'' are required.');
end
emin = bounds(1); emax = bounds(2);
wp = wp(wp > emin & wp < emax);

% number of flavors
ocont = ocont(:);
Nch  = max([size(SE,2);numel(Hloc)]);
if isempty(SE)
   SE = zeros(numel(ocont),Nch)-1i*1e-12;
end
if size(SE,2) == 1
   SE = repmat(SE(:),1,Nch);
end
Hloc = Hloc(:).' + zeros(1,Nch);

disptime(['General DoS, ',sprintf('%i',Nch),' flavor(s), diagonal only; numerical integration.']);

G = zeros(numel(ocont),Nch);
for ich = 1:Nch
   xi = ocont - Hloc(ich) - SE(:,ich);

   % dos at the pole position x = real(xi) (zero outside the band)
   x  = real(xi);
   rx = zeros(size(x));
   inb = (x > emin) & (x < emax);
   rx(inb) = dos(x(inb));
   bad = ~isfinite(rx);                % exactly on a van Hove point
   rx(bad) = dos(x(bad) + 1e-10*(emax - emin));

   integrand = @(e) (dos(e) - rx) ./ (xi - e);
   G(:,ich) = integral(integrand, emin, emax, 'ArrayValued', true, 'Waypoints', wp) ...
            + rx .* (log(xi - emin) - log(xi - emax));
end

A = (-1/pi)*imag(G);
Delta = (ocont - Hloc - SE) - 1./G;
RhoV2 = (-1/pi)*imag(Delta);

end
