function slim_results(src_dir,dst_dir)
% < Description >
%
% slim_results ([src_dir, dst_dir])
%
% Writes a slim copy of every bad_metal_dmft result file in src_dir (searched
% recursively) to the same relative path in dst_dir, with only the essential
% information. The slim files need neither MuNRG nor QSpace, are saved as
% compressed -v7 (also readable with scipy.io.loadmat or MAT.jl) and work with
% plot_bad_metal_dmft, resistivity and as 'init' of bad_metal_dmft. Files
% whose slim copy is newer than the original are skipped.
%
% Kept: parameters (lattice, tp, T, U, D, mu0, rho0, Lambda, nz, Nkeep, Nchain,
% Efac), the result of the last iteration (ocont, A, SE, mu, iscvg), the history
% per iteration (mus, nds, Zs, mueffs), the last hybridization RhoV2_arr(:,end)
% (with its iteration number RhoV2_iter) and the last input hybridization
% RhoV2in(:,end) (the starting point for 'init'), and the path of the original
% (source).
%
% < Input >
% src_dir : [char] folder with the full result files (default: data/ in the repository)
% dst_dir : [char] folder for the slim copies (default: data_slim/ in the repository)

root = fileparts(fileparts(mfilename('fullpath')));
if nargin < 1 || isempty(src_dir), src_dir = fullfile(root,'data'); end
if nargin < 2 || isempty(dst_dir), dst_dir = fullfile(root,'data_slim'); end
s = dir(src_dir); src_dir = s(1).folder;  % absolute path, as in dir's output

keep = {'lattice','tp','T','U','D','mu0','rho0','Lambda','nz','Nkeep','Nchain','Efac', ...
        'ocont','A','SE','mu','iscvg','mus','nds','Zs','mueffs'};
files = dir(fullfile(src_dir,'**','*.mat'));
for k = 1:numel(files)
    f = fullfile(files(k).folder,files(k).name);
    g = fullfile(dst_dir,files(k).folder(numel(src_dir)+1:end),files(k).name); % same relative path
    d = dir(g);
    if ~isempty(d) && d.datenum > files(k).datenum, continue; end % slim copy up to date
    w = whos('-file',f); names = {w.name};
    if ~all(ismember({'ocont','SE','RhoV2_arr','RhoV2in'},names)), continue; end % not a result file

    S = load(f,keep{ismember(keep,names)}); % only these: no QSpace objects
    m = matfile(f);                         % last columns only (partial read for -v7.3)
    n = size(m,'RhoV2_arr',2);
    S.RhoV2_arr = m.RhoV2_arr(:,n);
    S.RhoV2_iter = n;
    if ismember('RhoV2_iter',names), it = m.RhoV2_iter; S.RhoV2_iter = it(end); end % trimmed (trim_results)
    S.RhoV2in = m.RhoV2in(:,size(m,'RhoV2in',2));
    S.source = f;

    if ~isfolder(fileparts(g)), mkdir(fileparts(g)); end
    save(g,'-struct','S','-v7');
    d = dir(g);
    fprintf('%s: %.1f MB -> %.2f MB\n', files(k).name, files(k).bytes/2^20, d.bytes/2^20);
end
end
