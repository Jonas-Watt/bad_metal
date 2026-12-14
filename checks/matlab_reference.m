% Writes reference values of the MATLAB closed forms (triangular_dos.m,
% triangular_transport.m) to matlab_reference.csv in this folder, for
% compare_julia_matlab.jl. Run from MATLAB (needs ellipticPi, Symbolic Math Toolbox):
%   run('checks/matlab_reference.m')
%
% Columns: t, tp, w, rho, Phi_xx (along the t' bond i.e. b direction), Phi_yy (perpendicular i.e. c direction)
% Energies are inside the band, away from the band edges and from the van Hove
% energies, where the transport closed form loses precision.

here = fileparts(mfilename('fullpath'));
addpath(fileparts(here));                     % triangular_dos.m, triangular_transport.m

fid = fopen(fullfile(here,'matlab_reference.csv'),'w');
fprintf(fid,'t,tp,w,rho,Phi_xx,Phi_yy\n');
for t = [1, 0.25]
    for r = [0.2, 0.4, 0.75, 1.0, -0.4]       % tp/t
        tp = r*t; a = abs(tp);
        if a < t/2, bnds = [-4*t-2*a, 4*t-2*a]; else, bnds = [-4*t-2*a, 2*a+t^2/a]; end
        if tp < 0, bnds = -fliplr(bnds); end
        vh = 2*tp; if a > t/2, vh(end+1) = sign(tp)*4*t - 2*tp; end
        w = linspace(bnds(1),bnds(2),43); w = w(2:end-1);
        w(any(abs(w(:) - vh) < 1e-2*t, 2)) = [];
        rho = triangular_dos(w,t,tp);
        [Pxx,Pyy] = triangular_transport(w,t,tp);
        fprintf(fid,'%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n',[t+0*w; tp+0*w; w; rho; Pxx; Pyy]);
    end
end
fclose(fid);
disp(['wrote ',fullfile(here,'matlab_reference.csv')]);
